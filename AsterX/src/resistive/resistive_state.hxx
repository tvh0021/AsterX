#ifndef ASTERX_RESISTIVE_STATE_HXX
#define ASTERX_RESISTIVE_STATE_HXX

// The state of a cell as the recovery at fixed E and the implicit solve read it, and the one
// routine that writes the recovered fields.

#include <loop_device.hxx>

#include "aster_utils.hxx"
#include "resistive_c2p.hxx"
#include "resistive_grid.hxx"
#include "resistive_implicit.hxx"
#include "setup_eos.hxx"

namespace AsterX {
namespace Resistive {

using Loop::GF3D2;
using Loop::PointDesc;

struct cell_state {
  metric3 m;
  CCTK_REAL mask;
  bool excised;
  cons_vars cv;
  vec<CCTK_REAL, 3> Econs, E, B;
};

// Grid functions and parameters of the recovery, copyable into device kernels. U, dE and dB are
// the totals and fields it reads (the point values under use_ho_fv). Made by read_state.
struct state_fields {
  GF3D2<const CCTK_REAL> alp, mask_vc;
  vec<GF3D2<const CCTK_REAL>, 3> beta;
  smat<GF3D2<const CCTK_REAL>, 3> g;
  vec<GF3D2<const CCTK_REAL>, 7> U; // D S_i tau DYe DEnt
  vec<GF3D2<const CCTK_REAL>, 3> dE, dB;
  vec<GF3D2<CCTK_REAL>, 6> th;    // rho eps Ye press temperature entropy
  vec<GF3D2<CCTK_REAL>, 6> saved; // rho eps Ye and velocity of the last good recovery
  vec<GF3D2<CCTK_REAL>, 4> diag;  // w_lorentz B_norm b2small volform
  vec<GF3D2<CCTK_REAL>, 3> vel, Bvec, Evec, zvec, svec;
  GF3D2<CCTK_REAL> mask_cc, c2p_flag, outcome;
  const EOSX::eos_1p_polytropic *eos_1p;
  const EOSX::eos_3p_idealgas *eos_3p;
  CCTK_INT *counters;
  int metric_interp, max_iter;
  bool use_mask, excise, thermal_eos_atmo, use_press_atmo;
  CCTK_REAL alp_thresh, r_atmo, rho_abs_min, n_rho_atmo, p_atmo, n_press_atmo, t_atmo, n_temp_atmo;
  CCTK_REAL Ye_atmo, atmo_tol, rho_BH, eps_BH, vwlim_BH, drift_vw, vw_lim, c2p_tol;

  CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline cell_state load(const PointDesc &p) const {
    using AsterUtils::calc_avg_v2c;
    cell_state c;
    c.m = cell_metric(alp, beta, g, p, metric_interp);
    c.mask = use_mask && !(c.m.alp < alp_thresh) ? calc_avg_v2c(mask_vc, p) : 1.0;
    if (c.m.alp < alp_thresh)
      c.mask = 0.0;
    c.excised = excise && c.mask != 1.0;
    c.cv = cons_vars(U(0)(p.I), {U(1)(p.I), U(2)(p.I), U(3)(p.I)}, U(4)(p.I), U(5)(p.I),
                     U(6)(p.I), {dB(0)(p.I), dB(1)(p.I), dB(2)(p.I)});
    c.Econs = vec<CCTK_REAL, 3>{dE(0)(p.I), dE(1)(p.I), dE(2)(p.I)};
    c.E = c.Econs / c.m.sqrtg;
    c.B = c.cv.dBvec / c.m.sqrtg;
    return c;
  }

  // The primitives stored in the cell, the seed of the implicit solve.
  CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline prim_vars prims(const PointDesc &p) const {
    return prim_vars(th(0)(p.I), th(1)(p.I), th(2)(p.I), th(3)(p.I), th(4)(p.I), th(5)(p.I),
                     {vel(0)(p.I), vel(1)(p.I), vel(2)(p.I)}, diag(0)(p.I),
                     {Bvec(0)(p.I), Bvec(1)(p.I), Bvec(2)(p.I)});
  }

  CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline atmosphere
  atmosphere_at(const PointDesc &p) const {
    return graded_atmosphere(eos_1p, eos_3p, sqrt(p.x * p.x + p.y * p.y + p.z * p.z), r_atmo,
                             rho_abs_min, n_rho_atmo, thermal_eos_atmo, use_press_atmo, p_atmo,
                             n_press_atmo, t_atmo, n_temp_atmo, Ye_atmo, atmo_tol);
  }

  // The ideal solvers apply the temperature floor; floors are tests only here, so they see the
  // EOS minimum.
  CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline c2p_fixedE solver(atmosphere atmo) const {
    atmo.temp_atmo = eos_3p->rgtemp.min;
    return c2p_fixedE(c2p_tol, max_iter, atmo);
  }

  // Primitives of the totals c.cv at the field c.E; the totals are read only. `solved` is the
  // state an implicit solve found at c.E: it is taken where it reproduces the totals to the
  // tolerance of the recovery (closed), so that every other cell has the same outcome as without.
  // A failed cell keeps the saved_prims seed with p, T and entropy from the EOS. Below the
  // atmosphere cut the cell takes the graded atmosphere as adjusted; the end-of-step repair
  // resets its totals.
  template <bool fast = false>
  CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline prim_vars
  primitives(const PointDesc &p, const cell_state &c, c2p_fixedE_outcome &out,
             const prim_vars *const solved = nullptr, bool may_search = true, int iter = 0) const {
    const metric3 &m = c.m;
    const auto &eos = *eos_3p;
    const atmosphere atmo = atmosphere_at(p);
    out = c2p_fixedE_outcome::adjusted;
    if (c.excised)
      return bh_interior_state(eos, m, c.E, c.B, c.cv.mom, rho_BH, eps_BH, vwlim_BH, drift_vw,
                               Ye_atmo);
    if (c.cv.dens <= m.sqrtg * atmo.rho_cut)
      return prim_vars(atmo.rho_atmo, atmo.eps_atmo, atmo.ye_atmo, atmo.press_atmo,
                       atmo.temp_atmo, atmo.entropy_atmo, {0, 0, 0}, 1, c.B);
    const c2p_fixedE search = solver(atmo);
    prim_vars pv;
    if (solved) {
      pv = *solved;
      pv.Ye = fmin(fmax(eos.rgye.min, c.cv.DYe / c.cv.dens), eos.rgye.max);
      out = c2p_fixedE_outcome::closed;
      if (search.is_closed(eos, pv, c.cv, m, c.E))
        return pv;
    }
    if (!may_search) {
      out = c2p_fixedE_outcome::open;
      return pv;
    }
    pv = saved_state(p, c);
    cons_vars cv = c.cv;
    out = search.solve<fast>(eos, pv, cv, m, c.E, iter);
    return pv;
  }

  // The recovery of a cell: primitives(), written with everything that follows from them. A failed
  // cell is not in the flagged entry of RESISTIVE-COUNTERS, which counts implicit solves; the
  // end-of-step repair reports it. Without may_search (or with fast = true and iter) a cell
  // that still needs the full search stays open: it is not written, and the result is false.
  template <bool fast = false>
  CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline bool
  recover(const PointDesc &p, const cell_state &c, const prim_vars *const solved = nullptr,
          bool save = true, bool may_search = true, int iter = 0) const {
    c2p_fixedE_outcome out;
    const prim_vars pv = primitives<fast>(p, c, out, solved, may_search, iter);
    if (out == c2p_fixedE_outcome::open)
      return false;
    if (!c.excised && out == c2p_fixedE_outcome::adjusted)
      atomics::Add(counters + cnt_adjusted, CCTK_INT(1));
    mask_cc(p.I) = c.mask;
    outcome(p.I) = CCTK_REAL(int(out));
    // con2prim.cxx: C2P_FAIL, C2P_PRIME
    c2p_flag(p.I) = out == c2p_fixedE_outcome::failed ? 8 : 1;
    store(p, c.m, pv, c.E, save && out != c2p_fixedE_outcome::failed);
    return true;
  }

  // The stored primitives become the seed of the next recovery, except in a failed cell.
  CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline void save(const PointDesc &p) const {
    if (outcome(p.I) == CCTK_REAL(int(c2p_fixedE_outcome::failed)))
      return;
    for (int d = 0; d < 3; ++d) {
      saved(d)(p.I) = th(d)(p.I);
      saved(3 + d)(p.I) = vel(d)(p.I);
    }
  }

  // Seed as in the ideal recovery: saved velocity, capped at vw_lim if v >= 1.
  CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline prim_vars
  saved_state(const PointDesc &p, const cell_state &c) const {
    vec<CCTK_REAL, 3> v{saved(3)(p.I), saved(4)(p.I), saved(5)(p.I)};
    const CCTK_REAL vsq = dot3(c.m, v, v);
    const CCTK_REAL zsq = vsq < 1 ? vsq / (1 - vsq) : vw_lim * vw_lim;
    if (vsq >= 1)
      v *= vw_lim / sqrt(1 + zsq) / sqrt(vsq);
    CCTK_REAL r = saved(0)(p.I);
    CCTK_REAL e = saved(1)(p.I);
    CCTK_REAL y = saved(2)(p.I);
    return prim_vars(r, e, y, eos_3p->press_from_rho_eps_ye(r, e, y),
                     eos_3p->temp_from_rho_eps_ye(r, e, y), eos_3p->kappa_from_rho_eps_ye(r, e, y),
                     v, sqrt(1 + zsq), c.B);
  }

  CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
  store(const PointDesc &p, const metric3 &m, const prim_vars &pv, const vec<CCTK_REAL, 3> &E,
        const bool save) const {
    const CCTK_REAL W = pv.w_lor;
    const CCTK_REAL hW2 = (pv.rho * (1 + pv.eps) + pv.press) * W * W;
    const vec<CCTK_REAL, 6> thermo{pv.rho,   pv.eps,         pv.Ye,
                                   pv.press, pv.temperature, pv.entropy};
    for (int n = 0; n < 6; ++n)
      th(n)(p.I) = thermo(n);
    for (int d = 0; d < 3; ++d) {
      vel(d)(p.I) = pv.vel(d);
      Bvec(d)(p.I) = pv.Bvec(d);
      Evec(d)(p.I) = E(d);
      zvec(d)(p.I) = W * pv.vel(d);
      svec(d)(p.I) = hW2 * pv.vel(d);
    }
    if (save) {
      for (int d = 0; d < 3; ++d) {
        saved(d)(p.I) = thermo(d);
        saved(3 + d)(p.I) = pv.vel(d);
      }
    }
    diag(0)(p.I) = W;
    diag(1)(p.I) = sqrt(dot3(m, pv.Bvec, pv.Bvec));
    diag(2)(p.I) = comoving_b2(m, W, pv.vel, em_state{E, pv.Bvec});
    diag(3)(p.I) = m.sqrtg;
  }
};

// Host only.
state_fields read_state(CCTK_ARGUMENTS);

} // namespace Resistive
} // namespace AsterX

#endif // #ifndef ASTERX_RESISTIVE_STATE_HXX

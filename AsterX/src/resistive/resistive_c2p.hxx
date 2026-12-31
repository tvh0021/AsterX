#ifndef ASTERX_RESISTIVE_C2P_HXX
#define ASTERX_RESISTIVE_C2P_HXX

// Con2prim with fixed E: equation set (d1)-(d3). Floors and ceilings are off here;
// version 1 closes on IdealGas only (resistive-mode floors are tests only); the EOS stays a
// template parameter. Con2PrimFactory's solvers are called unchanged.

#include <algorithm>
#include <cmath>

#include "c2p_1DPalenzuela.hxx"
#include "c2p_1DRePrimAnd.hxx"
#include "resistive_types.hxx"

namespace AsterX {
namespace Resistive {

enum class c2p_fixedE_outcome : int { closed = 0, adjusted = 1, failed = 2, open = 3 };

// (d2) admissibility of the fluid part, undensitized: D > 0 and U_f > sqrt(D^2 + S_f^2)
// with S_f^2 = gamma^ij S_f,i S_f,j. The squared form is rejected.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline bool
fixedE_admissible(const metric3 &m, CCTK_REAL D, CCTK_REAL U_f,
                  const vec<CCTK_REAL, 3> &Sf_lo) {
  const vec<CCTK_REAL, 3> Sf_up = mat_vec3(m.gup, Sf_lo);
  const CCTK_REAL Sf2 = Sf_up(0) * Sf_lo(0) + Sf_up(1) * Sf_lo(1) + Sf_up(2) * Sf_lo(2);
  return D > 0 && U_f > std::sqrt(D * D + Sf2);
}

// One call of an existing ideal-MHD solver on the workspace (pv, cv), cv densitized.
// which = 0: Palenzuela, 1: RePrimAnd, the order used here (Noble, allowed for IdealGas
// only, is not used). Settings: no BH-interior treatment (alp_thresh = 0) and no
// speed or magnetic limit (vw_lim = B_lim = 1e100), because in resistive mode floors
// are tests only, never writes; sigma_max = inv_beta_max = 1e100 (ceilings
// off); soft root convergence off (solver success is never evidence).
template <bool pal_only = false, typename EOS>
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline bool
ideal_solver_call(int which, const EOS &eos, const atmosphere &atmo, int max_iter,
                  CCTK_REAL tol, const metric3 &m, prim_vars &pv, cons_vars &cv) {
  constexpr CCTK_REAL off = 1e100; // ceilings off
  Con2PrimFactory::c2p_report rep;
  if (pal_only || which == 0) {
    const Con2PrimFactory::c2p_1DPalenzuela solver(
        &eos, atmo, max_iter, tol, 0, off, off, off, off, off, off, off, false,
        false, false, false, false, 1);
    solver.solve(&eos, pv, cv, m.alp, m.betaup, m.glo, rep);
  } else if constexpr (!pal_only) {
    const Con2PrimFactory::c2p_1DRePrimAnd solver(
        &eos, atmo, max_iter, tol, 0, off, off, off, off, off, off, off, false,
        false, false, false, false, 1);
    solver.solve(&eos, pv, cv, m.alp, m.betaup, m.glo, rep);
  }
  return !rep.failed();
}

class c2p_fixedE {
public:
  CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline c2p_fixedE(
      CCTK_REAL c2p_tol_, int max_iter_, const atmosphere &atmo_)
      : c2p_tol(c2p_tol_), max_iter(max_iter_), atmo(atmo_) {}

  // Fixed-E recovery (d2), (d3) of the densitized totals cv at the physical E^i = Ephys
  // and B^i = pv.Bvec (the stored fields). pv carries the seed and, on failed, keeps it.
  // pv.E = Ephys and pv.Bvec are restored on every exit; cv is not written.
  // With fast = true, only Palenzuela runs with iter_limit iterations and no RePrimAnd
  // fallback; an unfinished admissible cell returns open without modifying pv.
  template <bool fast = false, typename EOS>
  CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline c2p_fixedE_outcome
  solve(const EOS &eos, prim_vars &pv, cons_vars &cv, const metric3 &m,
        const vec<CCTK_REAL, 3> &Ephys, const int iter_limit = 0) const {
    const CCTK_REAL s = m.sqrtg;
    const vec<CCTK_REAL, 3> B = pv.Bvec;
    // (d1) densitized: S_f = S - [ijk] calE^j calB^k (as in the atmosphere reset below),
    // tau_f = tau - s u_EM. (d3): B = 0 in the workspace only.
    const vec<CCTK_REAL, 3> Sf = cv.mom - levi_civita(s * Ephys, s * B);
    const CCTK_REAL uem = 0.5 * (dot3(m, Ephys, Ephys) + dot3(m, B, B));
    const cons_vars ws(cv.dens, Sf, cv.tau - s * uem, cv.DYe, cv.DEnt,
                       vec<CCTK_REAL, 3>{0, 0, 0});
    const CCTK_REAL D = cv.dens / s;
    const CCTK_REAL U_f = (ws.tau + ws.dens) / s;
    c2p_fixedE_outcome out = c2p_fixedE_outcome::failed;
    if (fixedE_admissible(m, D, U_f, Sf / s)) {
      // RePrimAnd runs only when Palenzuela gives no usable state, as the ideal path's
      // second solver (con2prim.cxx:333). Its eps-floored root rebuilds the totals within
      // eta with eps_tot ~ eps_min, so trying it after an adjusted result would turn
      // floored states into closed ones.
      // Fixed root tolerance. A W-scaled c2p_tol leaves dp/p ~ Gamma c2p_tol,
      // and at the production c2p_tol = 1e-8 it closes floored states.
      constexpr CCTK_REAL root_tol = 1e-14;
      for (int which = 0; which < (fast ? 1 : 2) && out == c2p_fixedE_outcome::failed; ++which) {
        prim_vars trial = pv;
        cons_vars work = ws;
        if (!ideal_solver_call<fast>(which, eos, atmo, fast ? iter_limit : max_iter, root_tol, m,
                                     trial, work))
          continue;
        out = classify(eos, m, D, U_f, Sf / s, trial);
        if (out != c2p_fixedE_outcome::failed)
          pv = trial;
      }
      if (fast && out == c2p_fixedE_outcome::failed)
        return c2p_fixedE_outcome::open;
    }
    pv.E = Ephys;
    pv.Bvec = B;
    return out;
  }

  // Whether pv, found by another solver at the same totals and field, passes the closed test.
  template <typename EOS>
  CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline bool
  is_closed(const EOS &eos, const prim_vars &pv, const cons_vars &cv, const metric3 &m,
            const vec<CCTK_REAL, 3> &Ephys) const {
    const CCTK_REAL s = m.sqrtg;
    const CCTK_REAL uem = 0.5 * (dot3(m, Ephys, Ephys) + dot3(m, pv.Bvec, pv.Bvec));
    const CCTK_REAL U_f = (cv.tau - s * uem + cv.dens) / s;
    const vec<CCTK_REAL, 3> Sf = cv.mom / s - cross_lo(m, Ephys, pv.Bvec);
    return classify(eos, m, cv.dens / s, U_f, Sf, pv) == c2p_fixedE_outcome::closed;
  }

private:
  // Closed test with eta = 4 W^2 c2p_tol, from the returned state alone.
  // Usable but not closed is adjusted; not usable is failed.
  template <typename EOS>
  CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline c2p_fixedE_outcome
  classify(const EOS &eos, const metric3 &m, CCTK_REAL D, CCTK_REAL U_f,
           const vec<CCTK_REAL, 3> &Sf, const prim_vars &pv) const {
    const CCTK_REAL W = pv.w_lor;
    const CCTK_REAL p = pv.press;
    const CCTK_REAL hW2 = (pv.rho * (1 + pv.eps) + p) * W * W;
    const vec<CCTK_REAL, 3> dS = hW2 * lower3(m, pv.vel) - Sf;
    const CCTK_REAL dS2 = dot3(m, mat_vec3(m.gup, dS), mat_vec3(m.gup, dS));
    const bool usable = std::isfinite(hW2) && std::isfinite(dS2) && pv.rho > 0 &&
                        p > 0 && W >= 1;
    if (!usable)
      return c2p_fixedE_outcome::failed;
    const CCTK_REAL eta = 4 * W * W * c2p_tol;
    const CCTK_REAL eps_tot = (U_f + p) / (W * D) - 1 - p * W / D;
    const auto rgeps = eos.range_eps_from_rho_ye(pv.rho, pv.Ye);
    const bool inside = pv.rho >= eos.rgrho.min && pv.rho <= eos.rgrho.max &&
                        eps_tot >= rgeps.min && eps_tot <= rgeps.max;
    CCTK_REAL eps_arg = eps_tot; // the EOS takes eps by reference
    const CCTK_REAL p_eos = eos.press_from_rho_eps_ye(pv.rho, eps_arg, pv.Ye);
    const bool closed = inside && std::fabs(pv.rho * W - D) <= eta * D &&
                        std::fabs(hW2 - p - U_f) <= eta * U_f &&
                        std::sqrt(dS2) <= eta * U_f &&
                        std::fabs(p - p_eos) <= eta * U_f &&
                        std::fabs(pv.eps - eps_tot) <= eta * (1 + eps_tot);
    return closed ? c2p_fixedE_outcome::closed : c2p_fixedE_outcome::adjusted;
  }

  CCTK_REAL c2p_tol;
  int max_iter;
  atmosphere atmo;
};

// Atmosphere reset of the densitized totals from pv at the atmosphere (v = 0,
// W = 1), with E and B kept: D = s rho_atm, tau = D eps_atm + s (B^2 + E^2)/2,
// S_i = [ijk] calE^j calB^k, B^i = pv.Bvec. pv.E is set to Ephys.
template <typename EOS>
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
atmosphere_reset_totals(const EOS &, const metric3 &m,
                        const vec<CCTK_REAL, 3> &Ephys, prim_vars &pv,
                        cons_vars &cv) {
  const CCTK_REAL s = m.sqrtg;
  const vec<CCTK_REAL, 3> &B = pv.Bvec;
  cv.dens = s * pv.rho;
  cv.tau = cv.dens * pv.eps + 0.5 * s * (dot3(m, B, B) + dot3(m, Ephys, Ephys));
  cv.mom = levi_civita(s * Ephys, s * B);
  pv.E = Ephys;
}

// The limit of W v in the excised cells that AsterX::resistive_excised_drift_vw asks for: -1 stands
// for vw_lim. Above 1e6 the Lorentz factor would lose its digits.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
excised_drift_limit(CCTK_REAL parameter, CCTK_REAL vw_lim) {
  return parameter < 0 ? std::fmin(vw_lim, CCTK_REAL(1e6)) : parameter;
}

// BH-interior primitive state for resistive mode (mirrors Con2PrimFactory::c2p::bh_interior
// with limiting = false, using the fluid momentum Sf = S - [ijk] calE^j calB^k and keeping
// E and B untouched). At vwlim_bh <= 0 the velocity is identically zero (W = 1). With
// drift_vw > 0 the velocity is E x B / B^2 instead, with W v at most drift_vw: Ohm's law then
// relaxes only E along B and the part across B above v_max |B|.
template <typename EOS>
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline prim_vars
bh_interior_state(const EOS &eos, const metric3 &m,
                  const vec<CCTK_REAL, 3> &Ephys, const vec<CCTK_REAL, 3> &B,
                  const vec<CCTK_REAL, 3> &cv_mom, CCTK_REAL rho_bh,
                  CCTK_REAL eps_bh, CCTK_REAL vwlim_bh, CCTK_REAL drift_vw,
                  CCTK_REAL ye_atmo) {
  CCTK_REAL rho_loc = rho_bh, eps_loc = eps_bh, ye_loc = ye_atmo;
  const CCTK_REAL press = eos.press_from_rho_eps_ye(rho_loc, eps_loc, ye_loc);
  const CCTK_REAL temp = eos.temp_from_rho_eps_ye(rho_loc, eps_loc, ye_loc);
  const CCTK_REAL ent = eos.kappa_from_rho_eps_ye(rho_loc, eps_loc, ye_loc);
  vec<CCTK_REAL, 3> v{0, 0, 0};
  CCTK_REAL W = 1;
  if (drift_vw > 0) {
    const vec<CCTK_REAL, 3> ExB = cross_up(m, Ephys, B);
    const CCTK_REAL S = std::sqrt(dot3(m, ExB, ExB));
    if (S > 0) {
      const CCTK_REAL speed =
          std::fmin(S / dot3(m, B, B), drift_vw / std::sqrt(1 + drift_vw * drift_vw));
      v = (speed / S) * ExB;
      W = 1 / std::sqrt(1 - speed * speed);
    }
  } else if (vwlim_bh > 0 && std::isfinite(vwlim_bh)) {
    const CCTK_REAL wlim = std::sqrt(CCTK_REAL(1) + vwlim_bh * vwlim_bh);
    const CCTK_REAL vlim = vwlim_bh / wlim;
    if (std::isfinite(wlim) && vlim * vlim < CCTK_REAL(1)) {
      const CCTK_REAL s = m.sqrtg;
      const vec<CCTK_REAL, 3> Sf_lo = cv_mom - levi_civita(s * Ephys, s * B);
      const vec<CCTK_REAL, 3> Sf_up = mat_vec3(m.gup, Sf_lo);
      const CCTK_REAL Sf2 =
          Sf_up(0) * Sf_lo(0) + Sf_up(1) * Sf_lo(1) + Sf_up(2) * Sf_lo(2);
      if (Sf2 > 0 && std::isfinite(Sf2)) {
        v = (vlim / std::sqrt(Sf2)) * Sf_up;
        W = wlim;
      }
    }
  }
  prim_vars pv(rho_loc, eps_loc, ye_loc, press, temp, ent, v, W, B);
  pv.E = Ephys;
  return pv;
}

// Magnetization cap of a recovered cell: sigma = b^2/rho <= sigma_max and
// b^2/(2 p) <= inv_beta_max, with the drift-frame update of the velocity along B. A
// transcription of the "Floors for jet/magnetized regions" block of
// Con2PrimFactory::c2p::prims_floors_and_ceilings, Con2PrimFactory/src/c2p.hxx lines 228-320
// at Con2PrimFactory commit d00e4a45 (the use_temp = false branch, as in ideal_solver_call),
// and nothing else of that function. rho_h_fluid_old is c2p.hxx:104, taken before any
// change; w_lim and v_lim are c2p_1DPalenzuela.hxx:83-84. Single pass, no iteration.
// b^2 is the ideal-MHD formula. pv.E and pv.Bvec are inputs only.
// Returns true if pv was changed.
template <typename EOS>
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline bool
magnetization_cap(const EOS &eos, const metric3 &m, CCTK_REAL sigma_max,
                  CCTK_REAL inv_beta_max, CCTK_REAL vw_lim, prim_vars &pv) {
  using AsterUtils::calc_contraction;
  const CCTK_REAL alp = m.alp;
  const vec<CCTK_REAL, 3> &beta = m.betaup;
  const smat<CCTK_REAL, 3> &glo = m.glo;
  const CCTK_REAL w_lim = std::sqrt(1.0 + vw_lim * vw_lim);
  const CCTK_REAL v_lim = vw_lim / w_lim;
  const CCTK_REAL rho_h_fluid_old = pv.rho + pv.rho * pv.eps + pv.press;

  vec<CCTK_REAL, 3> v_low = calc_contraction(glo, pv.vel);
  const vec<CCTK_REAL, 3> B_low = calc_contraction(glo, pv.Bvec);

  const CCTK_REAL Bdotv = calc_contraction(pv.Bvec, v_low);
  const CCTK_REAL alp_b0 = pv.w_lor * Bdotv;

  const CCTK_REAL B2 = calc_contraction(pv.Bvec, B_low);
  const CCTK_REAL bsq = (B2 + alp_b0 * alp_b0) / (pv.w_lor * pv.w_lor);

  bool mag_ceiling = false;
  if (bsq > sigma_max * pv.rho) {
    pv.rho = bsq / sigma_max;
    mag_ceiling = true;
  }
  if (bsq > 2.0 * inv_beta_max * pv.press) {
    pv.press = 0.5 * bsq / inv_beta_max;
    mag_ceiling = true;
  }
  if (!mag_ceiling)
    return false;

  pv.eps = eos.eps_from_rho_press_ye(pv.rho, pv.press, pv.Ye);
  pv.temperature = eos.temp_from_rho_eps_ye(pv.rho, pv.eps, pv.Ye);
  pv.entropy = eos.kappa_from_rho_eps_ye(pv.rho, pv.eps, pv.Ye);

  // Drift floors from https://arxiv.org/pdf/1611.09365 (c2p.hxx:271-319).
  const CCTK_REAL B = std::max(std::sqrt(B2), CCTK_REAL(1e-64));
  const CCTK_REAL ut = pv.w_lor / alp;
  const CCTK_REAL u1 = pv.w_lor * (pv.vel(0) - beta(0) / alp);
  const CCTK_REAL u2 = pv.w_lor * (pv.vel(1) - beta(1) / alp);
  const CCTK_REAL u3 = pv.w_lor * (pv.vel(2) - beta(2) / alp);
  const CCTK_REAL v_par_old = pv.w_lor * Bdotv / B / ut;
  const CCTK_REAL ut_perp = 1.0 / std::sqrt(1.0 / (ut * ut) + v_par_old * v_par_old);
  const CCTK_REAL u1_perp = ut_perp * (u1 / ut - v_par_old * pv.Bvec(0) / B);
  const CCTK_REAL u2_perp = ut_perp * (u2 / ut - v_par_old * pv.Bvec(1) / B);
  const CCTK_REAL u3_perp = ut_perp * (u3 / ut - v_par_old * pv.Bvec(2) / B);
  const CCTK_REAL BdotQ = pv.w_lor * rho_h_fluid_old * Bdotv * ut;
  const CCTK_REAL rho_h_fluid_new = pv.rho + pv.rho * pv.eps + pv.press;
  const CCTK_REAL xx = 2.0 * BdotQ / (B * rho_h_fluid_new * ut_perp);
  const CCTK_REAL v_par_new = xx / (1.0 + std::sqrt(1.0 + xx * xx)) / ut_perp;
  const CCTK_REAL v1_new = v_par_new * pv.Bvec(0) / B + u1_perp / ut_perp;
  const CCTK_REAL v2_new = v_par_new * pv.Bvec(1) / B + u2_perp / ut_perp;
  const CCTK_REAL v3_new = v_par_new * pv.Bvec(2) / B + u3_perp / ut_perp;

  pv.vel(0) = (v1_new + beta(0)) / alp;
  pv.vel(1) = (v2_new + beta(1)) / alp;
  pv.vel(2) = (v3_new + beta(2)) / alp;

  v_low = calc_contraction(glo, pv.vel);
  const CCTK_REAL vsq_Sol = calc_contraction(v_low, pv.vel);
  const CCTK_REAL sol_v = std::sqrt(vsq_Sol);
  if (sol_v > v_lim) {
    pv.vel *= v_lim / sol_v;
    pv.w_lor = w_lim;
  } else {
    pv.w_lor = 1. / std::sqrt(1. - vsq_Sol);
  }
  return true;
}

// Capped drift state of a reset cell above the cap (an exception to the atmosphere reset above,
// for these cells only). pv enters as the rest atmosphere with pv.Bvec = B and leaves
// with v = E x B / B^2 (speed limited to W |v| = vw_lim), rho = max(rho_atm, b^2/sigma_max),
// p = max(p_atm, b^2/(2 inv_beta_max)), Ye = Ye_atm and eps, T, entropy from the EOS.
// pv.E and pv.Bvec are not written. Called only when B^2 > 0. The caller builds the
// totals with cons_state at unchanged E and B.
template <typename EOS>
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
capped_reset_state(const EOS &eos, const metric3 &m, const vec<CCTK_REAL, 3> &Ephys,
                   CCTK_REAL sigma_max, CCTK_REAL inv_beta_max, CCTK_REAL vw_lim,
                   const atmosphere &atmo, prim_vars &pv) {
  const vec<CCTK_REAL, 3> B = pv.Bvec;
  const CCTK_REAL B2 = dot3(m, B, B);
  vec<CCTK_REAL, 3> v = cross_up(m, Ephys, B) / B2;
  const CCTK_REAL vsq = dot3(m, v, v);
  CCTK_REAL W;
  if (vsq >= 1 || vsq / (1 - vsq) > vw_lim * vw_lim) {
    // W from vw_lim, as in magnetization_cap: for a large vw_lim (1e8) the
    // limited speed rounds to 1 and 1 / sqrt(1 - v^2) is infinite
    W = std::sqrt(1 + vw_lim * vw_lim);
    v *= (vw_lim / W) / std::sqrt(vsq);
  } else {
    W = 1 / std::sqrt(1 - vsq);
  }
  const CCTK_REAL WBv = W * dot3(m, B, v);
  const CCTK_REAL bsq = (B2 + WBv * WBv) / (W * W);
  pv.rho = std::max(atmo.rho_atmo, bsq / sigma_max);
  pv.press = std::max(atmo.press_atmo, 0.5 * bsq / inv_beta_max);
  pv.Ye = atmo.ye_atmo;
  pv.eps = eos.eps_from_rho_press_ye(pv.rho, pv.press, pv.Ye);
  pv.temperature = eos.temp_from_rho_eps_ye(pv.rho, pv.eps, pv.Ye);
  pv.entropy = eos.kappa_from_rho_eps_ye(pv.rho, pv.eps, pv.Ye);
  pv.vel = v;
  pv.w_lor = W;
}

} // namespace Resistive
} // namespace AsterX

#endif // ASTERX_RESISTIVE_C2P_HXX

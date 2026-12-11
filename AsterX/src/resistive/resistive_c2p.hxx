#ifndef ASTERX_RESISTIVE_C2P_HXX
#define ASTERX_RESISTIVE_C2P_HXX

// Con2prim with fixed E: equation set (d1)-(d3). Floors and ceilings are off here;
// version 1 closes on IdealGas only (resistive-mode floors are tests only); the EOS stays a template
// parameter. Con2PrimFactory's solvers are called unchanged.
// This header is resistive_c2p.hxx (an earlier draft called it resistive_c2p_fixedE.hxx);
// the function and type names keep the c2p_fixedE form.

#include <cmath>

#include "c2p_1DPalenzuela.hxx"
#include "c2p_1DRePrimAnd.hxx"
#include "resistive_types.hxx"

namespace AsterX {
namespace Resistive {

enum class c2p_fixedE_outcome : int { closed = 0, adjusted = 1, failed = 2 };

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
template <typename EOS>
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline bool
ideal_solver_call(int which, const EOS &eos, const atmosphere &atmo, int max_iter,
                  CCTK_REAL tol, const metric3 &m, prim_vars &pv, cons_vars &cv) {
  constexpr CCTK_REAL off = 1e100; // ceilings off
  Con2PrimFactory::c2p_report rep;
  if (which == 0) {
    const Con2PrimFactory::c2p_1DPalenzuela solver(
        &eos, atmo, max_iter, tol, 0, off, off, off, off, off, off, off, false,
        false, false, false, false, 1);
    solver.solve(&eos, pv, cv, m.alp, m.betaup, m.glo, rep);
  } else {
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
  template <typename EOS>
  CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline c2p_fixedE_outcome
  solve(const EOS &eos, prim_vars &pv, cons_vars &cv, const metric3 &m,
        const vec<CCTK_REAL, 3> &Ephys) const {
    const CCTK_REAL s = m.sqrtg;
    const vec<CCTK_REAL, 3> B = pv.Bvec;
    // (d1) densitized: S_f = S - [ijk] calE^j calB^k (the expression of the atmosphere reset below),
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
      for (int which = 0; which < 2 && out == c2p_fixedE_outcome::failed; ++which) {
        prim_vars trial = pv;
        cons_vars work = ws;
        if (!ideal_solver_call(which, eos, atmo, max_iter, root_tol, m, trial, work))
          continue;
        out = classify(eos, m, D, U_f, Sf / s, trial);
        if (out != c2p_fixedE_outcome::failed)
          pv = trial;
      }
    }
    pv.E = Ephys;
    pv.Bvec = B;
    return out;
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

} // namespace Resistive
} // namespace AsterX

#endif // ASTERX_RESISTIVE_C2P_HXX

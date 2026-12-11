#ifndef ASTERX_RESISTIVE_PROJECTION_HXX
#define ASTERX_RESISTIVE_PROJECTION_HXX

// Output projection. The signatures and the result struct are
// frozen. The kernels call the implicit stage solve and c2p_fixedE.
//
// This header is separate so that the implicit-stage
// headers stay unmodified.

#include <cmath>

#include "resistive_c2p.hxx"
#include "resistive_implicit.hxx"
#include "resistive_types.hxx"

namespace AsterX {
namespace Resistive {

// Outcome of one cell of AsterX_Resistive_OutputProjection.
//   copied_z0 : direct copy of the stored values (step 2: z = 0, sigma = 0, ...); no Newton call
//   solved    : steps 4 to 7 succeeded; the payload is the projected state
//   bypassed  : step 5, the hard (d2) base-admissibility pre-check, failed; stored copy
//   failed    : step 6 or 7 failed; stored copy
enum class projection_outcome : int {
  copied_z0 = 0,
  solved = 1,
  bypassed = 2,
  failed = 3
};

struct projection_result {
  // Payload written to vel_proj, Evec_proj and prims_proj.
  vec<CCTK_REAL, 3> vel_proj;
  vec<CCTK_REAL, 3> Evec_proj;
  CCTK_REAL rho;
  CCTK_REAL eps;
  CCTK_REAL press;
  CCTK_REAL w_lorentz;
  // Intermediates kept for checking the kernel.
  Arith::mat<CCTK_REAL, 3> M_id;        // ideal-manifold matrix at the stored state
  vec<CCTK_REAL, 3> Estar_eff;          // shifted base E*_eff
  vec<CCTK_REAL, 3> w_newt;             // Newton's solution w^i, before c2p_fixedE
  CCTK_REAL newton_resid;               // Newton residual |F|_{gamma^-1} / U_tot
  int newton_calls;                     // calls of the stage kernel (0 on copy and bypass)
  int fallback_increment;               // 0 or 1, added to resistive_proj_nfail
  projection_outcome outcome;
};

// Step 4: the closed-form ideal-manifold matrix
// M_id (not symmetric) at the stored state, from the metric, D, the stored fluid energy
// U_f = U_tot - u_EM(E, B), w^i = W v^i and B^i, with E_id = -v x B.
//
template <typename EOS>
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline Arith::mat<CCTK_REAL, 3>
ideal_manifold_matrix(const metric3 &g, CCTK_REAL D, CCTK_REAL U_f,
                      const vec<CCTK_REAL, 3> &w_up,
                      const vec<CCTK_REAL, 3> &B_up, const EOS &eos) {
  const CCTK_REAL kg = (eos.gamma - 1) / eos.gamma;
  const CCTK_REAL w2 = dot3(g, w_up, w_up);
  const CCTK_REAL W = std::sqrt(1 + w2);
  const vec<CCTK_REAL, 3> v = w_up / W;
  const vec<CCTK_REAL, 3> wl = lower3(g, w_up);
  const vec<CCTK_REAL, 3> vl = wl / W;
  const vec<CCTK_REAL, 3> E_id = -cross_up(g, v, B_up);
  const vec<CCTK_REAL, 3> El = lower3(g, E_id);
  const CCTK_REAL Ev = dot3(g, E_id, v);
  const CCTK_REAL denom = W * W - kg;
  const CCTK_REAL A = (W * U_f - kg * D) / denom;
  const CCTK_REAL cw = (U_f / W - 2 * A) / denom;
  const CCTK_REAL sm_den = A + cw * w2;
  // Dw[a]^i = dE^i/dw-direction a on the ideal manifold.
  vec<CCTK_REAL, 3> Dw[3];
  for (int a = 0; a < 3; ++a) {
    const vec<CCTK_REAL, 3> ea = vec<CCTK_REAL, 3>::unit(a);
    Dw[a] = vl(a) * E_id - El(a) * v - Ev * (ea - vl(a) * v) + cross_up(g, ea, B_up);
  }
  Arith::mat<CCTK_REAL, 3> M;
  for (int j = 0; j < 3; ++j) {
    const vec<CCTK_REAL, 3> ej = vec<CCTK_REAL, 3>::unit(j);
    // Column j of G_kj = -(W/denom) w_k E_j + s [kjm] B^m, then dw/dE by Sherman-Morrison.
    const vec<CCTK_REAL, 3> G = (-(W / denom) * El(j)) * wl + g.sqrtg * levi_civita(ej, B_up);
    const CCTK_REAL wG = w_up(0) * G(0) + w_up(1) * G(1) + w_up(2) * G(2);
    const vec<CCTK_REAL, 3> dwdE = -(mat_vec3(g.gup, G) - (cw * wG / sm_den) * w_up) / A;
    const vec<CCTK_REAL, 3> col =
        W * (ej - vl(j) * v) + dwdE(0) * Dw[0] + dwdE(1) * Dw[1] + dwdE(2) * Dw[2];
    for (int i = 0; i < 3; ++i)
      M(i, j) = col(i);
  }
  return M;
}

// Steps 2 and 4 to 8: the pointwise algorithm of
// AsterX_Resistive_OutputProjection. D, U_tot (with D) and S_lo are undensitized;
// E_stored is the stored physical E^i, stored the stored primitives, Jbar_cond the
// accumulated conduction current, sigma the conductivity, dt the step. Every exit but
// solved returns the stored payload bit for bit.
template <typename EOS>
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline projection_result
project_output_point(const metric3 &g, CCTK_REAL D, CCTK_REAL U_tot,
                     const vec<CCTK_REAL, 3> &S_lo, const vec<CCTK_REAL, 3> &B_up,
                     const vec<CCTK_REAL, 3> &E_stored, const prim_vars &stored,
                     const vec<CCTK_REAL, 3> &Jbar_cond, CCTK_REAL sigma,
                     CCTK_REAL dt, const imp_params &ip, CCTK_REAL c2p_tol,
                     int c2p_max_iter, const atmosphere &atmo, const EOS &eos) {
  projection_result r;
  r.vel_proj = stored.vel;
  r.Evec_proj = E_stored;
  r.rho = stored.rho;
  r.eps = stored.eps;
  r.press = stored.press;
  r.w_lorentz = stored.w_lor;
  r.M_id = Arith::mat<CCTK_REAL, 3>::pure(nan_real());
  r.Estar_eff = nan_vec3();
  r.w_newt = nan_vec3();
  r.newton_resid = nan_real();
  r.newton_calls = 0;
  r.fallback_increment = 0;
  r.outcome = projection_outcome::copied_z0;
  if (sigma == 0) // step 2
    return r;
  // Step 4: E*_eff = E + alpha dt [Jbar - kappa(z M_id) Jbar], kappa(Z) = -Z (Z + z_c)^-1 / sqrt 2.
  const CCTK_REAL z = g.alp * sigma * dt;
  const CCTK_REAL z_c = 6 + 4 * std::sqrt(CCTK_REAL(2));
  const CCTK_REAL U_f = U_tot - 0.5 * (dot3(g, E_stored, E_stored) + dot3(g, B_up, B_up));
  r.M_id = ideal_manifold_matrix(g, D, U_f, stored.w_lor * stored.vel, B_up, eos);
  Arith::mat<CCTK_REAL, 3> Z;
  vec<CCTK_REAL, 3> ZJ;
  for (int i = 0; i < 3; ++i) {
    ZJ(i) = 0;
    for (int j = 0; j < 3; ++j) {
      Z(i, j) = z * r.M_id(i, j) + (i == j ? z_c : 0);
      ZJ(i) += z * r.M_id(i, j) * Jbar_cond(j);
    }
  }
  vec<CCTK_REAL, 3> u;
  const bool shift_ok = solve3_pivoted(Z, ZJ, u);
  r.Estar_eff = E_stored + (g.alp * dt) * (Jbar_cond + u / std::sqrt(CCTK_REAL(2)));
  r.fallback_increment = 1;
  // Step 5: the hard (d2) pre-check on E*_eff.
  const CCTK_REAL Uf_eff =
      U_tot - 0.5 * (dot3(g, r.Estar_eff, r.Estar_eff) + dot3(g, B_up, B_up));
  if (!shift_ok || !fixedE_admissible(g, D, Uf_eff, S_lo - cross_lo(g, r.Estar_eff, B_up))) {
    r.outcome = projection_outcome::bypassed;
    return r;
  }
  // Step 6: the stage kernel with h_eff = dt (K = z), seeded from stored w.
  const stage_problem pb{D, U_tot, S_lo, B_up, r.Estar_eff, z, (eos.gamma - 1) / eos.gamma};
  const stage_result sr = stage_solve(g, pb, ip, stored, eos);
  r.newton_calls = 1;
  r.newton_resid = sr.resid;
  r.outcome = projection_outcome::failed;
  if (sr.status == stage_status::failed)
    return r;
  // Step 7: c2p_fixedE at E_proj; only closed is accepted.
  const CCTK_REAL s = g.sqrtg;
  prim_vars pv = sr.pv;
  cons_vars cv(s * D, s * S_lo, s * (U_tot - D), s * D * pv.Ye, 0, s * B_up);
  const c2p_fixedE solver(c2p_tol, c2p_max_iter, atmo);
  if (solver.solve(eos, pv, cv, g, sr.E) != c2p_fixedE_outcome::closed)
    return r;
  r.vel_proj = pv.vel;
  r.Evec_proj = sr.E;
  r.rho = pv.rho;
  r.eps = pv.eps;
  r.press = pv.press;
  r.w_lorentz = pv.w_lor;
  r.w_newt = sr.pv.w_lor * sr.pv.vel;
  r.fallback_increment = 0;
  r.outcome = projection_outcome::solved;
  return r;
}

} // namespace Resistive
} // namespace AsterX

#endif // ASTERX_RESISTIVE_PROJECTION_HXX

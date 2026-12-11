#ifndef ASTERX_RESISTIVE_FLUX_HXX
#define ASTERX_RESISTIVE_FLUX_HXX

// Face fluxes of the fluid, B, E, Q and Psi_E and the light-cone speeds.
// These functions have no
// other home yet.

#include <array>

#include "resistive_em.hxx"
#include "resistive_types.hxx"

namespace AsterX {
namespace Resistive {

struct face_state {
  CCTK_REAL D, tau;
  vec<CCTK_REAL, 3> S_lo, Bcons, Econs;
  CCTK_REAL Q, psiE;
};

CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline face_state
nan_face_state() {
  return face_state{nan_real(), nan_real(), nan_vec3(), nan_vec3(),
                    nan_vec3(), nan_real(), nan_real()};
}

// Unrearranged F_E^{ki} including the diagonal and evolved-path GLM terms
// (+alpha gamma^{ki} PsiE in F_E^{ki} and alpha dE^k - beta^k PsiE in F_{PsiE}^k; a4, a16-e).
// q is undensitized Eulerian charge density; PsiE = s * psi_E is densitized.
// The other components follow (a8), (a5) and (a14-e), with V^k = alpha v^k - beta^k and
// dX = s X (densitized): F_D = dD V^k, F_S,i = alpha s M^k_i - beta^k dS_i,
// F_tau = alpha (s S^k - dD v^k) - beta^k dT, F_B^i = beta^i dB^k - beta^k dB^i + alpha [ikj] E_j,
// F_E^i = -beta^k dE^i - alpha [ikj] B_j + alpha gamma^{ki} PsiE, F_Q = s q V^k.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline face_state
physical_flux(int dir, const metric3 &m, const prim_vars &pv, const em_state &em,
              CCTK_REAL q, CCTK_REAL PsiE) {
  const CCTK_REAL s = m.sqrtg;
  const CCTK_REAL bk = m.betaup(dir);
  const CCTK_REAL Vk = m.alp * pv.vel(dir) - bk;
  const vec<CCTK_REAL, 3> ek = vec<CCTK_REAL, 3>::unit(dir);
  const em_split sp = total_stress_energy(m, pv, em);
  const vec<CCTK_REAL, 3> gk = mat_vec3(m.gup, ek);
  const vec<CCTK_REAL, 3> Su = mat_vec3(m.gup, sp.S_lo);
  const CCTK_REAL dD = s * pv.rho * pv.w_lor;
  const CCTK_REAL dT = s * sp.u - dD;
  face_state f;
  f.D = dD * Vk;
  f.tau = m.alp * (s * Su(dir) - dD * pv.vel(dir)) - bk * dT;
  f.S_lo = (m.alp * s) * mat_vec3(sp.M_lo, gk) - (bk * s) * sp.S_lo;
  f.Bcons = (s * em.B(dir)) * m.betaup - (bk * s) * em.B +
            m.alp * levi_civita(ek, lower3(m, em.E));
  f.Econs = m.alp * (PsiE * gk - levi_civita(ek, lower3(m, em.B))) -
            (bk * s) * em.E;
  f.Q = s * q * Vk;
  f.psiE = m.alp * s * em.E(dir) - bk * PsiE;
  return f;
}

// One component of the HLL flux (a11): [a+ F_L + a- F_R - a+ a- (U_R - U_L)] / (a+ + a-).
// A one-sided fan (a- = 0 or a+ = 0) returns the upwind flux itself, which is the exact
// value of the formula there. The spec states the formula only; the branch makes it bit-exact.
template <typename T>
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline T
hll_component(const T &FL, const T &FR, const T &UL, const T &UR, CCTK_REAL ap,
              CCTK_REAL am) {
  if (am == 0) {
    return FL;
  }
  if (ap == 0) {
    return FR;
  }
  return (ap * FL + am * FR - (ap * am) * (UR - UL)) / (ap + am);
}

// HLL flux with face states (FL, FR) and conserved states (UL, UR); lam_m, lam_p are the
// bounding speeds, a+ = max(0, lam_p), a- = max(0, -lam_m). Applies to every component
// (D, tau, S_i, B, E, Q, PsiE) alike (a11).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline face_state
hll_flux(const face_state &FL, const face_state &FR, const face_state &UL,
         const face_state &UR, CCTK_REAL lam_m, CCTK_REAL lam_p) {
  const CCTK_REAL ap = lam_p > 0 ? lam_p : CCTK_REAL(0);
  const CCTK_REAL am = lam_m < 0 ? -lam_m : CCTK_REAL(0);
  face_state f;
  f.D = hll_component(FL.D, FR.D, UL.D, UR.D, ap, am);
  f.tau = hll_component(FL.tau, FR.tau, UL.tau, UR.tau, ap, am);
  f.S_lo = hll_component(FL.S_lo, FR.S_lo, UL.S_lo, UR.S_lo, ap, am);
  f.Bcons = hll_component(FL.Bcons, FR.Bcons, UL.Bcons, UR.Bcons, ap, am);
  f.Econs = hll_component(FL.Econs, FR.Econs, UL.Econs, UR.Econs, ap, am);
  f.Q = hll_component(FL.Q, FR.Q, UL.Q, UR.Q, ap, am);
  f.psiE = hll_component(FL.psiE, FR.psiE, UL.psiE, UR.psiE, ap, am);
  return f;
}

// Light-cone speeds lambda_pm^(k) = -beta^k pm alpha sqrt(gamma^{kk}) (a11, no sum over k).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline std::array<CCTK_REAL, 2>
lightcone_speeds(int dir, const metric3 &m) {
  const CCTK_REAL c = m.alp * std::sqrt(m.gup(dir, dir));
  return std::array<CCTK_REAL, 2>{-m.betaup(dir) - c, -m.betaup(dir) + c};
}

} // namespace Resistive
} // namespace AsterX

#endif // ASTERX_RESISTIVE_FLUX_HXX

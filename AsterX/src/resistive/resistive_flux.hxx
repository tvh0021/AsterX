#ifndef ASTERX_RESISTIVE_FLUX_HXX
#define ASTERX_RESISTIVE_FLUX_HXX

// Face fluxes of the fluid, B, E, Q and Psi_E and the light-cone speeds.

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

// Physical flux F^k (k = dir) of the total fluid and field, and the densitized conserved state U
// of the same side. With V^k = alpha v^k - beta^k, dX = s X (densitized) and
// M^k_i = rho h W^2 v^k v_i + (p + u_em) delta^k_i - E^k E_i - B^k B_i:
//   F_D = dD V^k, F_S,i = alpha s M^k_i - beta^k dS_i, F_tau = alpha (s S^k - dD v^k) - beta^k dT,
//   F_B^i = beta^i dB^k - beta^k dB^i + alpha [ikj] E_j,
//   F_E^i = -beta^k dE^i - alpha [ikj] B_j + alpha gamma^{ki} PsiE,
//   F_Q = s q V^k, F_PsiE = alpha dE^k - beta^k PsiE  (a4, a5, a8, a14-e, a16-e).
// q is the undensitized charge density, PsiE = s psi_E is densitized.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline face_state
physical_flux(int dir, const metric3 &m, const prim_vars &pv, const em_state &em, CCTK_REAL q,
              CCTK_REAL PsiE, face_state &U) {
  const CCTK_REAL s = m.sqrtg;
  const CCTK_REAL bk = m.betaup(dir);
  const CCTK_REAL Vk = m.alp * pv.vel(dir) - bk;
  const vec<CCTK_REAL, 3> ek = vec<CCTK_REAL, 3>::unit(dir);
  const vec<CCTK_REAL, 3> gk{m.gup(dir, 0), m.gup(dir, 1), m.gup(dir, 2)};
  const vec<CCTK_REAL, 3> vl = lower3(m, pv.vel);
  const vec<CCTK_REAL, 3> El = lower3(m, em.E);
  const vec<CCTK_REAL, 3> Bl = lower3(m, em.B);
  const CCTK_REAL u_em = 0.5 * (em.E(0) * El(0) + em.E(1) * El(1) + em.E(2) * El(2) +
                                em.B(0) * Bl(0) + em.B(1) * Bl(1) + em.B(2) * Bl(2));
  const CCTK_REAL HW2 = (pv.rho * (1 + pv.eps) + pv.press) * pv.w_lor * pv.w_lor;
  const CCTK_REAL dD = s * pv.rho * pv.w_lor;
  U.D = dD;
  U.tau = s * (HW2 - pv.press + u_em) - dD;
  U.S_lo = s * (HW2 * vl + cross_lo(m, em.E, em.B));
  U.Bcons = s * em.B;
  U.Econs = s * em.E;
  U.Q = s * q;
  U.psiE = PsiE;
  face_state f;
  f.D = dD * Vk;
  f.tau = m.alp * (s * HW2 * pv.vel(dir) + levi_civita(El, Bl)(dir) - dD * pv.vel(dir)) -
          bk * U.tau;
  f.S_lo = (m.alp * s) * (HW2 * pv.vel(dir) * vl + (pv.press + u_em) * ek - em.E(dir) * El -
                          em.B(dir) * Bl) -
           bk * U.S_lo;
  f.Bcons = (s * em.B(dir)) * m.betaup - bk * U.Bcons + m.alp * levi_civita(ek, El);
  f.Econs = m.alp * (PsiE * gk - levi_civita(ek, Bl)) - bk * U.Econs;
  f.Q = U.Q * Vk;
  f.psiE = m.alp * U.Econs(dir) - bk * PsiE;
  return f;
}

CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline face_state
physical_flux(int dir, const metric3 &m, const prim_vars &pv, const em_state &em, CCTK_REAL q,
              CCTK_REAL PsiE) {
  face_state U;
  return physical_flux(dir, m, pv, em, q, PsiE, U);
}

// The HLL flux (a11): [a+ F_L + a- F_R - a+ a- (U_R - U_L)] / (a+ + a-). A one-sided fan
// (a- = 0 or a+ = 0) returns the upwind flux itself. It is selected, not computed: with
// -ffast-math x / x need not be 1.
struct hll_solver {
  CCTK_REAL a, b, d;
  CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline hll_solver(const CCTK_REAL ap,
                                                                       const CCTK_REAL am)
      : a(ap / (ap + am)), b(am / (ap + am)), d(-a * am) {}
  CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
  operator()(const CCTK_REAL FL, const CCTK_REAL FR, const CCTK_REAL UL,
             const CCTK_REAL UR) const {
    return d < 0 ? a * FL + b * FR + d * (UR - UL) : b > 0 ? FR : FL;
  }
  CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline vec<CCTK_REAL, 3>
  operator()(const vec<CCTK_REAL, 3> &FL, const vec<CCTK_REAL, 3> &FR,
             const vec<CCTK_REAL, 3> &UL, const vec<CCTK_REAL, 3> &UR) const {
    return {(*this)(FL(0), FR(0), UL(0), UR(0)), (*this)(FL(1), FR(1), UL(1), UR(1)),
            (*this)(FL(2), FR(2), UL(2), UR(2))};
  }
};

// One value or vector of that flux. The acceptance suite (row K7) tests the solver through it.
template <typename T>
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline T
hll_component(const T &FL, const T &FR, const T &UL, const T &UR, const CCTK_REAL ap,
              const CCTK_REAL am) {
  return hll_solver(ap, am)(FL, FR, UL, UR);
}

// lam_m, lam_p are the bounding speeds: a+ = max(0, lam_p), a- = max(0, -lam_m).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline face_state
hll_flux(const face_state &FL, const face_state &FR, const face_state &UL,
         const face_state &UR, CCTK_REAL lam_m, CCTK_REAL lam_p) {
  const hll_solver hll(std::fmax(lam_p, CCTK_REAL(0)), std::fmax(-lam_m, CCTK_REAL(0)));
  return {hll(FL.D, FR.D, UL.D, UR.D),
          hll(FL.tau, FR.tau, UL.tau, UR.tau),
          hll(FL.S_lo, FR.S_lo, UL.S_lo, UR.S_lo),
          hll(FL.Bcons, FR.Bcons, UL.Bcons, UR.Bcons),
          hll(FL.Econs, FR.Econs, UL.Econs, UR.Econs),
          hll(FL.Q, FR.Q, UL.Q, UR.Q),
          hll(FL.psiE, FR.psiE, UL.psiE, UR.psiE)};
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

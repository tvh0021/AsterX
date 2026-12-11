#ifndef ASTERX_RESISTIVE_SOURCES_HXX
#define ASTERX_RESISTIVE_SOURCES_HXX

// Curved-metric explicit sources and GLM well-balanced source / HLL split.
// Equation set (a3), (a4), (a16-e).

#include "resistive_flux.hxx"
#include "resistive_types.hxx"

namespace AsterX {
namespace Resistive {

// Linear HLL electric-flux split into Maxwell (carrying conserved jump) and GLM parts,
// using identical speeds so -Ediag_fluxdiv + Ediag_glm matches -D_k F_E + S_{E,glm}.
struct e_flux_split {
  vec<CCTK_REAL, 3> maxwell;
  vec<CCTK_REAL, 3> glm;
};

// Explicit non-GLM electric source (a3): S_{E,expl}^i = -alpha v^i Qcons - Econs^k d_k beta^i,
// where dbeta(k)(i) = d_k beta^i.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline vec<CCTK_REAL, 3>
explicit_source_E(const metric3 &m, const vec<CCTK_REAL, 3> &v,
                  const vec<CCTK_REAL, 3> &Econs, CCTK_REAL Qcons,
                  const vec<vec<CCTK_REAL, 3>, 3> &dbeta) {
  return (-m.alp * Qcons) * v - Econs(0) * dbeta(0) - Econs(1) * dbeta(1) -
         Econs(2) * dbeta(2);
}

// Explicit GLM scalar source (a16-e):
//   S_{Psi_E} = alpha Qcons + Econs^k d_k alpha - alpha (gamma^{ij} K_{ij} + kappa_E) PsiE.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
explicit_source_psiE(const metric3 &m, const vec<CCTK_REAL, 3> &Econs,
                     CCTK_REAL Qcons, CCTK_REAL PsiE,
                     const vec<CCTK_REAL, 3> &dalp,
                     const smat<CCTK_REAL, 3> &K_lo, CCTK_REAL kappa_E) {
  CCTK_REAL trK = 0;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      trK += m.gup(i, j) * K_lo(i, j);
    }
  }
  const CCTK_REAL Edalp =
      Econs(0) * dalp(0) + Econs(1) * dalp(1) + Econs(2) * dalp(2);
  return m.alp * Qcons + Edalp - m.alp * (trK + kappa_E) * PsiE;
}

// Raw GLM face metric row M_f^{dir, i} = alpha_f s_f gamma_f^{dir, i} (a4).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline vec<CCTK_REAL, 3>
glm_face_metric(int dir, const metric3 &m_face) {
  return (m_face.alp * m_face.sqrtg) *
         vec<CCTK_REAL, 3>{m_face.gup(dir, 0), m_face.gup(dir, 1),
                           m_face.gup(dir, 2)};
}

// Masked HOFV face metric row: Mtilde_f^{ki} = M_f^{ki} + (theta_f / 24) L_{perp k} M_f^{ki},
// with L_{perp k} M_c = (M_jm - 2 M_c + M_jp) + (M_km - 2 M_c + M_kp).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline vec<CCTK_REAL, 3>
glm_face_metric_ho(const vec<CCTK_REAL, 3> &M_c, const vec<CCTK_REAL, 3> &M_jm,
                   const vec<CCTK_REAL, 3> &M_jp, const vec<CCTK_REAL, 3> &M_km,
                   const vec<CCTK_REAL, 3> &M_kp, bool theta_f) {
  if (!theta_f) {
    return M_c;
  }
  const vec<CCTK_REAL, 3> Lperp = (M_jm - 2 * M_c + M_jp) + (M_km - 2 * M_c + M_kp);
  return M_c + (CCTK_REAL(1) / 24) * Lperp;
}

// Discrete curved-space GLM compensating source (a4):
//   S_{E,glm,I}^i = psi_{E,I} sum_k (Mtilde_p(k)(i) - Mtilde_m(k)(i)) / dx(k),
// using point psi_{E,I} = Psi_{E,I} / s_c and no further A_d.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline vec<CCTK_REAL, 3>
glm_geom_source_E(CCTK_REAL psi_E, const vec<vec<CCTK_REAL, 3>, 3> &Mtilde_m,
                  const vec<vec<CCTK_REAL, 3>, 3> &Mtilde_p,
                  const vec<CCTK_REAL, 3> &dx) {
  return psi_E * ((Mtilde_p(0) - Mtilde_m(0)) / dx(0) +
                  (Mtilde_p(1) - Mtilde_m(1)) / dx(1) +
                  (Mtilde_p(2) - Mtilde_m(2)) / dx(2));
}

// Linear HLL split of F_E^{dir, i} = F_{E,Max}^{dir, i} + alpha_f gamma_f^{dir, i} Psi_E.
// The Maxwell part keeps the conserved-state jump; the GLM part has none. Both use the
// speeds and the one-sided branch of hll_component (a11).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline e_flux_split
hll_flux_E_split(int dir, const metric3 &m_face,
                 const vec<CCTK_REAL, 3> &F_max_L,
                 const vec<CCTK_REAL, 3> &F_max_R,
                 const vec<CCTK_REAL, 3> &Econs_L,
                 const vec<CCTK_REAL, 3> &Econs_R, CCTK_REAL PsiE_L,
                 CCTK_REAL PsiE_R, CCTK_REAL lam_m, CCTK_REAL lam_p) {
  const CCTK_REAL ap = lam_p > 0 ? lam_p : CCTK_REAL(0);
  const CCTK_REAL am = lam_m < 0 ? -lam_m : CCTK_REAL(0);
  const vec<CCTK_REAL, 3> gk =
      m_face.alp * vec<CCTK_REAL, 3>{m_face.gup(dir, 0), m_face.gup(dir, 1),
                                     m_face.gup(dir, 2)};
  const vec<CCTK_REAL, 3> zero = vec<CCTK_REAL, 3>::pure(0);
  return e_flux_split{hll_component(F_max_L, F_max_R, Econs_L, Econs_R, ap, am),
                      hll_component(PsiE_L * gk, PsiE_R * gk, zero, zero, ap, am)};
}

} // namespace Resistive
} // namespace AsterX

#endif // ASTERX_RESISTIVE_SOURCES_HXX

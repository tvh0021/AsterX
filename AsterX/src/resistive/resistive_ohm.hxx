#ifndef ASTERX_RESISTIVE_OHM_HXX
#define ASTERX_RESISTIVE_OHM_HXX

// Ohm's law pieces (equation set (b1)-(b5)).

#include "resistive_types.hxx"

namespace AsterX {
namespace Resistive {

// r = E + v x B - (E.v) v, with the metric Levi-Civita tensor (b2).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline vec<CCTK_REAL, 3>
ohm_bracket(const metric3 &m, const vec<CCTK_REAL, 3> &v, const em_state &em) {
  return em.E + cross_up(m, v, em.B) - dot3(m, em.E, v) * v;
}

// W sigma r (b2).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline vec<CCTK_REAL, 3>
conduction_current(const metric3 &m, const vec<CCTK_REAL, 3> &v, CCTK_REAL W,
                   CCTK_REAL sigma, const em_state &em) {
  return W * sigma * ohm_bracket(m, v, em);
}

// e^2 = W^2 [(E + v x B)^2 - (E.v)^2] (b4).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
comoving_e2(const metric3 &m, const vec<CCTK_REAL, 3> &v, CCTK_REAL W,
            const em_state &em) {
  const vec<CCTK_REAL, 3> Ep = em.E + cross_up(m, v, em.B);
  const CCTK_REAL Ev = dot3(m, em.E, v);
  return W * W * (dot3(m, Ep, Ep) - Ev * Ev);
}

// b5: scalar conductivity in v1.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
conductivity(CCTK_REAL sigma_param) {
  return sigma_param;
}

} // namespace Resistive
} // namespace AsterX

#endif // ASTERX_RESISTIVE_OHM_HXX

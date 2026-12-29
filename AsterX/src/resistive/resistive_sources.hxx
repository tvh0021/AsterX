#ifndef ASTERX_RESISTIVE_SOURCES_HXX
#define ASTERX_RESISTIVE_SOURCES_HXX

// Curved-metric explicit source of the electric field, equation set (a3). The acceptance suite
// (row K7) compares it with a covariant divergence.

#include "resistive_types.hxx"

namespace AsterX {
namespace Resistive {

// Explicit electric source (a3): S_{E,expl}^i = -alpha v^i Qcons - Econs^k d_k beta^i,
// where dbeta(k)(i) = d_k beta^i.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline vec<CCTK_REAL, 3>
explicit_source_E(const metric3 &m, const vec<CCTK_REAL, 3> &v,
                  const vec<CCTK_REAL, 3> &Econs, CCTK_REAL Qcons,
                  const vec<vec<CCTK_REAL, 3>, 3> &dbeta) {
  return (-m.alp * Qcons) * v - Econs(0) * dbeta(0) - Econs(1) * dbeta(1) -
         Econs(2) * dbeta(2);
}

} // namespace Resistive
} // namespace AsterX

#endif // ASTERX_RESISTIVE_SOURCES_HXX

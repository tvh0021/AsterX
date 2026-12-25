#ifndef ASTERX_RESISTIVE_CHARGE_HXX
#define ASTERX_RESISTIVE_CHARGE_HXX

// Derived-charge face divergences and the E-jump sensor and trigger
// (charge bookkeeping, HOFV trigger; equation set (a14-d), (e11)).

#include <cmath>

#include "resistive_types.hxx"

namespace AsterX {
namespace Resistive {

// Face value of the divergence of a densitized vector, second order: (XI + XIp1)/2.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
dc_face_2nd(CCTK_REAL X0, CCTK_REAL X1) {
  return (X0 + X1) / 2;
}

// Fourth-order flux-form face value: (-XIm1 + 7 XI + 7 XIp1 - XIp2)/12.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
dc_face_4th(CCTK_REAL Xm1, CCTK_REAL X0, CCTK_REAL X1, CCTK_REAL X2) {
  return (-Xm1 + 7 * X0 + 7 * X1 - X2) / 12;
}

// Masked D^c face value: dc_face_2nd(Y0, Y1) if low_f else dc_face_4th(Ym1, Y0, Y1, Y2).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
dc_face_masked(CCTK_REAL Ym1, CCTK_REAL Y0, CCTK_REAL Y1, CCTK_REAL Y2,
               bool low_f) {
  return low_f ? dc_face_2nd(Y0, Y1) : dc_face_4th(Ym1, Y0, Y1, Y2);
}

} // namespace Resistive
} // namespace AsterX

#endif // ASTERX_RESISTIVE_CHARGE_HXX

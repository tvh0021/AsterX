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

// |z|_f = sqrt(gamma_{ij,f} z^i z^j), evaluated on z / max_i |z_i| so that the squares of
// vectors of size 1e+-200 neither overflow nor underflow (scale-safe norms).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
face_norm(const smat<CCTK_REAL, 3> &glo_face, const vec<CCTK_REAL, 3> &z) {
  const CCTK_REAL zmax =
      std::fmax(std::fabs(z(0)), std::fmax(std::fabs(z(1)), std::fabs(z(2))));
  if (zmax == 0) {
    return 0;
  }
  const vec<CCTK_REAL, 3> u = z / zmax;
  const vec<CCTK_REAL, 3> gu = mat_vec3(glo_face, u);
  return zmax * std::sqrt(u(0) * gu(0) + u(1) * gu(1) + u(2) * gu(2));
}

// E-jump sensor at face I+1/2 from four synced contravariant E point
// vectors X_r = dEvec_pv[I+r]/s[I+r] (r = -1, 0, 1, 2) and face covariant metric glo_face:
//   M_f = max_r |X_r|_f,
//   J_f = 0 if M_f == 0 else |X_2 - 3 X_1 + 3 X_0 - X_{-1}|_f / (4 M_f),
// evaluated with scale-safe norms |z|_f = sqrt(gamma_{ij,f} z^i z^j).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
ejump_sensor(const smat<CCTK_REAL, 3> &glo_face, const vec<CCTK_REAL, 3> &Xm1,
             const vec<CCTK_REAL, 3> &X0, const vec<CCTK_REAL, 3> &X1,
             const vec<CCTK_REAL, 3> &X2) {
  const CCTK_REAL M_f =
      std::fmax(std::fmax(face_norm(glo_face, Xm1), face_norm(glo_face, X0)),
                std::fmax(face_norm(glo_face, X1), face_norm(glo_face, X2)));
  if (M_f == 0) {
    return 0;
  }
  return face_norm(glo_face, X2 - 3 * X1 + 3 * X0 - Xm1) / (4 * M_f);
}

// Face low-order mask:
//   low_f = shock_face || (enable_trigger && ejump_sensor(...) > threshold),
// strict '>' comparison (default threshold = 0.25).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline bool
ejump_trigger(const smat<CCTK_REAL, 3> &glo_face, const vec<CCTK_REAL, 3> &Xm1,
              const vec<CCTK_REAL, 3> &X0, const vec<CCTK_REAL, 3> &X1,
              const vec<CCTK_REAL, 3> &X2, bool shock_face, bool enable_trigger,
              CCTK_REAL threshold) {
  return shock_face ||
         (enable_trigger && ejump_sensor(glo_face, Xm1, X0, X1, X2) > threshold);
}

} // namespace Resistive
} // namespace AsterX

#endif // ASTERX_RESISTIVE_CHARGE_HXX

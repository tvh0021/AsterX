#ifndef ASTERX_RESISTIVE_SPEED_SWITCH_HXX
#define ASTERX_RESISTIVE_SPEED_SWITCH_HXX

// Stiffness speed switch (equation set (a13)).
//

#include <cmath>

#include "resistive_types.hxx"

namespace AsterX {
namespace Resistive {

// D29, (a13): Pi_k = min(sigma_L, sigma_R) dx^k / [max(W_L, W_R) sqrt(gamma^{kk}_f)].
// The caller passes the min sigma, the max W and the face gamma^{kk}; no lapse, shift or dt.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
speed_switch_pi(CCTK_REAL sigma, CCTK_REAL dx, CCTK_REAL W, CCTK_REAL gupkk) {
  return sigma * dx / (W * std::sqrt(gupkk));
}

// (a13): theta = 1/(1 + (Pi/Pi0)^p).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
blend_theta(CCTK_REAL Pi, CCTK_REAL Pi0, CCTK_REAL p) {
  return 1 / (1 + std::pow(Pi / Pi0, p));
}

} // namespace Resistive
} // namespace AsterX

#endif // ASTERX_RESISTIVE_SPEED_SWITCH_HXX

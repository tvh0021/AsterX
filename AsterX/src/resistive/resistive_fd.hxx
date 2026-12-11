#ifndef ASTERX_RESISTIVE_FD_HXX
#define ASTERX_RESISTIVE_FD_HXX

// Finite-difference stencils for the resistive terms.

#include <loop_device.hxx>

#include <limits>
#include <type_traits>

#include "resistive_types.hxx"

namespace AsterX {
namespace Resistive {

// True 3D 4th-order vertex-to-cell-center derivative along dir (a4, a16-e):
//   (d_dir^(4) f)_I = (1 / (24 dx^dir)) sum_{a,b,c in {-1,0,1,2}}
//                       w4[a] w4[b] d4[c] f(I + a e_j + b e_k + c e_dir),
// with w4 = (-1/16, 9/16, 9/16, -1/16) and d4 = (+1, -27, +27, -1).
template <typename T>
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline std::remove_const_t<T>
calc_fd4_v2c_3d(const Loop::GF3D2<T> &gf, const Loop::PointDesc &p, int dir) {
  using R = std::remove_const_t<T>;
  const int j = (dir + 1) % 3;
  const int k = (dir + 2) % 3;
  const R w4[4] = {R(-1) / 16, R(9) / 16, R(9) / 16, R(-1) / 16};
  const R d4[4] = {R(1), R(-27), R(27), R(-1)};
  R sum = 0;
  for (int a = 0; a < 4; ++a) {
    for (int b = 0; b < 4; ++b) {
      for (int c = 0; c < 4; ++c) {
        const auto I = p.I + (a - 1) * p.DI[j] + (b - 1) * p.DI[k] +
                       (c - 1) * p.DI[dir];
        sum += w4[a] * w4[b] * d4[c] * gf(I);
      }
    }
  }
  return sum / (24 * p.DX[dir]);
}

} // namespace Resistive
} // namespace AsterX

#endif // ASTERX_RESISTIVE_FD_HXX

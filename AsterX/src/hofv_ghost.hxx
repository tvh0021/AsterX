#ifndef ASTERX_HOFV_GHOST_HXX
#define ASTERX_HOFV_GHOST_HXX

// gpu4 C2 (S2), fourth-order resistive runs only. The point value <-> cell
// average conversion uses the 1/24 Laplacian, whose centred stencil leaves the
// array in the outermost layer. v1 copies there (second order). At the
// physical outer ghosts, where a ghost sync cannot reach, this conversion uses in
// each direction that leaves the array the one-sided second difference
// 2 f0 - 5 f1 + 4 f2 - f3 = h^2 f'' - (11/12) h^4 f'''' + ..., so the
// conversion error stays O(h^4). Directions that stay inside the array use the
// centred second difference. Points outside every physical outer ghost zone
// that are outermost across an inter-process or periodic face are left to v1
// (copy, then the group sync overwrites them).

#include <loop_device.hxx>

#include <cctk.h>

#include "aster_utils.hxx"

namespace AsterX {
namespace HofvGhost {
using namespace Loop;

// Periodic directions as CarpetX sets them (driver.cxx: periodic &&
// periodic_<d>). CarpetX sets cctk_bbox, and so PointDesc::NI, on periodic
// faces too.
inline vect<bool, dim> periodic_dirs() {
  static const char *const names[dim] = {"periodic_x", "periodic_y",
                                         "periodic_z"};
  int type;
  const bool periodic = *static_cast<const CCTK_INT *>(
      CCTK_ParameterGet("periodic", "CarpetX", &type));
  vect<bool, dim> per;
  for (int d = 0; d < dim; ++d)
    per[d] = periodic && *static_cast<const CCTK_INT *>(
                             CCTK_ParameterGet(names[d], "CarpetX", &type));
  return per;
}

// Describes the stencil of a cell-centred point p in the outermost layer.
// side[d] = 0: centred in d. side[d] = +-1: p is outermost in d, and the
// interior lies in direction side[d]. Returns false if p is outermost in no
// direction, or lies in no physical outer ghost zone (the caller then keeps
// the v1 copy, which the group sync overwrites). A point in a physical outer
// ghost zone is never reached by a sync, not even where it is outermost across
// an inter-process or periodic face, so there every outermost direction is
// one-sided.
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline bool
outer_stencil(const PointDesc &p, const vect<int, dim> &lsh,
              const vect<bool, dim> &per, vect<int, dim> &side) {
  bool phys = false;
  for (int d = 0; d < dim; ++d)
    phys = phys || (p.NI[d] != 0 && !per[d]);
  if (!phys)
    return false;
  bool any = false;
  for (int d = 0; d < dim; ++d) {
    // Cell-centred in d: indices 0 .. lsh[d] - 2
    const bool at_edge = p.I[d] == 0 || p.I[d] == lsh[d] - 2;
    if (at_edge) {
      side[d] = p.I[d] == 0 ? 1 : -1;
      any = true;
    } else {
      side[d] = 0;
    }
  }
  return any;
}

// Sum over the three directions of the second difference at p (h^2 times the
// Laplacian), one-sided where side[d] != 0.
template <typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
outer_laplace(const GF3D2<T> &gf, const PointDesc &p,
              const vect<int, dim> &side) {
  CCTK_REAL lap = 0;
  for (int d = 0; d < dim; ++d) {
    if (side[d] == 0) {
      lap += gf(p.I - p.DI[d]) - 2 * gf(p.I) + gf(p.I + p.DI[d]);
    } else {
      const int s = side[d];
      const vect<int, dim> I1 = p.I + s * p.DI[d];
      const vect<int, dim> I2 = I1 + s * p.DI[d];
      const vect<int, dim> I3 = I2 + s * p.DI[d];
      lap += 2 * gf(p.I) - 5 * gf(I1) + 4 * gf(I2) - gf(I3);
    }
  }
  return lap;
}

// True if flag >= thr at p or at any point its outer_laplace reads.
template <typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline bool
outer_flagged(const GF3D2<T> &flag, const PointDesc &p,
              const vect<int, dim> &side, const CCTK_REAL thr) {
  if (flag(p.I) >= thr)
    return true;
  for (int d = 0; d < dim; ++d) {
    if (side[d] == 0) {
      if (flag(p.I - p.DI[d]) >= thr || flag(p.I + p.DI[d]) >= thr)
        return true;
    } else {
      const int s = side[d];
      const vect<int, dim> I1 = p.I + s * p.DI[d];
      const vect<int, dim> I2 = I1 + s * p.DI[d];
      const vect<int, dim> I3 = I2 + s * p.DI[d];
      if (flag(I1) >= thr || flag(I2) >= thr || flag(I3) >= thr)
        return true;
    }
  }
  return false;
}

} // namespace HofvGhost
} // namespace AsterX

#endif // #ifndef ASTERX_HOFV_GHOST_HXX

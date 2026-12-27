#ifndef ASTERX_RESISTIVE_COVERED_CELLS_HXX
#define ASTERX_RESISTIVE_COVERED_CELLS_HXX

// Which cells of a tile lie under a finer level. Their data come from that level at the next
// restriction, so the end-of-step repair does not count them among the evolved cells.

#include <loop_device.hxx>

#include <driver.hxx>

#include <AMReX_Gpu.H>

#include <vector>

namespace AsterX {
namespace Resistive {

// The interior cells of this tile that a finer level covers, as boxes of local cell indices. The
// boxes of the next finer level are those of the grid as it is now, so nothing has to be
// refreshed after a regrid or a recovery; every process knows all of them.
inline std::vector<amrex::Box> covered_boxes(const Loop::GridDescBase &grid) {
  using Arith::vect;
  constexpr int dim = Loop::dim;
  std::vector<amrex::Box> boxes;
  const auto &levels = CarpetX::ghext->patchdata.at(grid.patch).leveldata;
  if (grid.level + 1 >= int(levels.size()))
    return boxes;
  vect<int, dim> imin, imax;
  grid.box_int<1, 1, 1>(grid.nghostzones, imin, imax);
  const vect<int, dim> org = grid.lbnd - grid.nghostzones; // global index of local cell 0
  const amrex::IntVect off(org[0], org[1], org[2]);
  const amrex::Box tile(off + amrex::IntVect(imin[0], imin[1], imin[2]),
                        off + amrex::IntVect(imax[0] - 1, imax[1] - 1, imax[2] - 1));
  const amrex::IntVect ratio(2, 2, 2); // as in CarpetX
  for (const auto &isect :
       amrex::coarsen(levels.at(grid.level + 1).fab->boxArray(), ratio).intersections(tile))
    boxes.push_back(amrex::shift(isect.second, -off));
  return boxes;
}

// Whether local cell I lies in one of n boxes. For kernels: box points to device memory.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline bool
is_covered(const amrex::Box *const box, const int n, const Arith::vect<int, Loop::dim> &I) {
  for (int i = 0; i < n; ++i)
    if (box[i].contains(I[0], I[1], I[2]))
      return true;
  return false;
}

} // namespace Resistive
} // namespace AsterX

#endif // #ifndef ASTERX_RESISTIVE_COVERED_CELLS_HXX

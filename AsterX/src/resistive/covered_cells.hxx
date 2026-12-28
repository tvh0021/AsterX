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

using Arith::vect;
using Loop::dim;

// Global index of local cell 0.
inline amrex::IntVect local_origin(const Loop::GridDescBase &grid) {
  const vect<int, dim> org = grid.lbnd - grid.nghostzones;
  return amrex::IntVect(org[0], org[1], org[2]);
}

// Local cells imin <= I < imax as a box of global indices.
inline amrex::Box global_box(const amrex::IntVect &off, const vect<int, dim> &imin,
                             const vect<int, dim> &imax) {
  return amrex::Box(off + amrex::IntVect(imin[0], imin[1], imin[2]),
                    off + amrex::IntVect(imax[0] - 1, imax[1] - 1, imax[2] - 1));
}

// The interior cells of this tile that a finer level covers, as boxes of local cell indices. The
// boxes of the next finer level are those of the grid as it is now, so nothing has to be
// refreshed after a regrid or a recovery; every process knows all of them.
inline std::vector<amrex::Box> covered_boxes(const Loop::GridDescBase &grid) {
  std::vector<amrex::Box> boxes;
  const auto &levels = CarpetX::ghext->patchdata.at(grid.patch).leveldata;
  if (grid.level + 1 >= int(levels.size()))
    return boxes;
  const amrex::IntVect off = local_origin(grid);
  vect<int, dim> imin, imax;
  grid.box_int<1, 1, 1>(grid.nghostzones, imin, imax);
  const amrex::Box tile = global_box(off, imin, imax);
  const amrex::IntVect ratio(2, 2, 2); // as in CarpetX
  for (const auto &isect :
       amrex::coarsen(levels.at(grid.level + 1).fab->boxArray(), ratio).intersections(tile))
    boxes.push_back(amrex::shift(isect.second, -off));
  return boxes;
}

// The ghost cells of this tile inside the domain that no box of the same level covers, also not
// across a periodic face, as boxes of local cell indices. Prolongation fills them.
inline std::vector<amrex::Box> refinement_ghost_boxes(const Loop::GridDescBase &grid) {
  std::vector<amrex::Box> boxes;
  if (grid.level == 0)
    return boxes;
  const amrex::IntVect off = local_origin(grid);
  vect<int, dim> imin, imax;
  grid.box_all<1, 1, 1>(grid.nghostzones, imin, imax);
  const amrex::Box tile = global_box(off, imin, imax);
  const auto &patch = CarpetX::ghext->patchdata.at(grid.patch);
  const amrex::Geometry &geom = patch.amrcore->Geom(grid.level);
  amrex::Box domain = geom.Domain();
  for (int d = 0; d < dim; ++d)
    if (geom.isPeriodic(d))
      domain.grow(d, grid.nghostzones[d]);
  amrex::BoxList left(tile & domain);
  const amrex::BoxArray &level_boxes = patch.leveldata.at(grid.level).fab->boxArray();
  for (const amrex::IntVect &shift : geom.periodicity().shiftIntVect()) {
    amrex::BoxList next;
    for (const amrex::Box &box : left)
      for (const amrex::Box &rest : level_boxes.complementIn(amrex::shift(box, shift)))
        next.push_back(amrex::shift(rest, -shift));
    left = next;
  }
  for (const amrex::Box &box : left)
    boxes.push_back(amrex::shift(box, -off));
  return boxes;
}

// The cells of this tile from which prolongation of the given radius fills the ghosts of the next
// finer level, as boxes of local cell indices (some more where that level meets a periodic face).
inline std::vector<amrex::Box> prolongation_source_boxes(const Loop::GridDescBase &grid,
                                                         const int radius) {
  std::vector<amrex::Box> boxes;
  const auto &patch = CarpetX::ghext->patchdata.at(grid.patch);
  if (grid.level + 1 >= int(patch.leveldata.size()))
    return boxes;
  const amrex::IntVect off = local_origin(grid);
  vect<int, dim> imin, imax;
  grid.box_int<1, 1, 1>(grid.nghostzones, imin, imax);
  const amrex::Box tile = global_box(off, imin, imax);
  const vect<int, dim> &ng = grid.nghostzones;
  const amrex::IntVect ghosts((ng[0] + 1) / 2, (ng[1] + 1) / 2, (ng[2] + 1) / 2);
  const amrex::BoxArray fine =
      amrex::coarsen(patch.leveldata.at(grid.level + 1).fab->boxArray(), amrex::IntVect(2, 2, 2));
  for (const amrex::IntVect &shift :
       patch.amrcore->Geom(grid.level).periodicity().shiftIntVect()) {
    const amrex::Box here = amrex::shift(tile, shift);
    for (const auto &isect : fine.intersections(amrex::grow(here, ghosts + radius)))
      for (const amrex::Box &rest : fine.complementIn(amrex::grow(fine[isect.first], ghosts))) {
        const amrex::Box source = amrex::grow(rest, radius) & here;
        if (source.ok())
          boxes.push_back(amrex::shift(source, -shift - off));
      }
  }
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

// Up to cap boxes passed by value in kernel arguments, avoiding AsyncArray's GPU host callback.
struct small_boxes {
  static constexpr int cap = 12;
  int n = 0;
  amrex::Box box[cap];
  const amrex::Box *ptr = nullptr;
};

} // namespace Resistive
} // namespace AsterX

#endif // #ifndef ASTERX_RESISTIVE_COVERED_CELLS_HXX

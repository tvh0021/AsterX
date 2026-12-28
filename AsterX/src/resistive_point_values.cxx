// Conversion between averages and point values in fourth-order resistive runs.
//
// The average of a cell or face and the value at its centre obey avg = A pv with
// A = 1 + theta L / 24, where L is the sum of the second differences over the cell (three
// directions) or face (two), and theta = 0 in cells flagged for low order. The eigenvalues of A
// lie in [1/2, 1] for cells and [2/3, 1] for faces. The ideal runs invert A with n passes
// pv = avg - (A - 1) pv; here Chebyshev iteration on the same operator reaches the accuracy of
// 22 such passes with 13.
//
// Ghosts that no box of a level owns (beyond an outer face without a boundary condition, or
// beyond the edge of a refined level) are unknowns too where nothing else sets them. For them
// each box is extended into its ghosts, so that every point belongs to a box and an ordinary
// exchange gives all copies one value. The result does not depend on the box layout.

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include "CarpetX/CarpetX/src/fillpatch.hxx"
#include "CarpetX/CarpetX/src/schedule.hxx"
#include "sync.hxx"

#include <AMReX_MultiFab.H>
#include <AMReX_Orientation.H>
#include <AMReX_iMultiFab.H>

#include <array>
#include <cassert>
#include <cmath>
#include <map>
#include <tuple>
#include <vector>

namespace AsterX {
namespace {
using LevelData = CarpetX::GHExt::PatchData::LevelData;
using amrex::IntVect;
using amrex::MultiFab;

const amrex::Geometry &geometry(const LevelData &leveldata) {
  return CarpetX::ghext->patchdata.at(leveldata.patch).amrcore->Geom(leveldata.level);
}

std::vector<int> group_indices(const std::vector<const char *> &names) {
  std::vector<int> groups;
  for (const char *const name : names)
    groups.push_back(CCTK_GroupIndex(name));
  return groups;
}

struct ExtendedBoxes {
  amrex::BoxArray level;
  // On the extended boxes: 1 in the ghosts next to a box that no box holds. It also keeps
  // AMReX's cached communication patterns of these boxes alive.
  amrex::iMultiFab beyond;

  bool extended() const { return beyond.boxArray() != level; }
};

// Layers to add beyond each outer face, indexed by amrex::Orientation
using OuterLayers = std::array<int, 2 * AMREX_SPACEDIM>;

// The boxes of a level, extended by `outer` layers beyond the outer faces and by `edge` layers
// where the level ends inside the domain
const ExtendedBoxes &extended_boxes(const LevelData &leveldata, const MultiFab &mfab,
                                    const OuterLayers &outer, const int edge) {
  // Never destroyed: a static MultiFab would outlive the arenas of AMReX.
  using Key = std::tuple<int, amrex::IndexType, OuterLayers, int>;
  static auto *const cache = new std::map<Key, ExtendedBoxes>;
  ExtendedBoxes &ext = (*cache)[{leveldata.level, mfab.ixType(), outer, edge}];
  if (ext.level == mfab.boxArray() && ext.beyond.DistributionMap() == mfab.DistributionMap())
    return ext;
  const amrex::Geometry &geom = geometry(leveldata);
  const amrex::BoxArray cells = amrex::convert(mfab.boxArray(), IntVect::TheCellVector());
  amrex::BoxList boxes(mfab.ixType());
  for (int n = 0; n < cells.size(); ++n) {
    amrex::Box box = mfab.boxArray()[n];
    for (amrex::OrientationIter it; it; ++it) {
      const amrex::Orientation face = it();
      int layers = 0;
      if (!geom.isPeriodic(face.coordDir()) && cells[n][face] == geom.Domain()[face])
        layers = outer[face];
      else if (edge > 0 && !cells.contains(amrex::adjCell(cells[n], face, edge)))
        layers = edge;
      box.grow(face, layers);
    }
    boxes.push_back(box);
  }
  ext.level = mfab.boxArray();
  ext.beyond.clear();
  ext.beyond.define(amrex::BoxArray(std::move(boxes)), mfab.DistributionMap(), 1, 1);
  ext.beyond.BuildMask(geom.Domain(), geom.periodicity(), 0, 1, 1, 0);
  return ext;
}

OuterLayers open_faces(const LevelData &leveldata, const std::vector<int> &groups) {
  const auto &symmetries = CarpetX::ghext->patchdata.at(leveldata.patch).symmetries;
  OuterLayers layers{};
  for (const int gi : groups) {
    const auto &group = *leveldata.groupdata.at(gi);
    for (amrex::OrientationIter it; it; ++it) {
      const int side = it().isHigh();
      const int d = it().coordDir();
      if (symmetries[side][d] == CarpetX::symmetry_t::none &&
          group.boundaries[side][d] == CarpetX::boundary_t::none)
        layers[it()] = group.nghostzones[d];
    }
  }
  return layers;
}

// Copy `src` to the components of `dst` from `first` on, wherever a box of `dst` overlaps the array
// of the same box of the level.
void copy(MultiFab &dst, const int first, const MultiFab &src) {
  for (amrex::MFIter mfi(dst); mfi.isValid(); ++mfi) {
    const auto from = src.const_array(mfi.index());
    const auto to = dst.array(mfi.index(), first);
    amrex::ParallelFor(mfi.fabbox() & src[mfi.index()].box(), src.nComp(),
                       [=] AMREX_GPU_DEVICE(int i, int j, int k, int n) noexcept {
                         to(i, j, k, n) = from(i, j, k, n);
                       });
  }
}

// Give every ghost that lies in an extended box the value of that box.
void take_owner_values(const LevelData &leveldata, const std::vector<int> &groups,
                       const OuterLayers &outer, const int edge) {
  for (const int gi : groups) {
    MultiFab &mfab = *leveldata.groupdata.at(gi)->mfab.at(0);
    const ExtendedBoxes &ext = extended_boxes(leveldata, mfab, outer, edge);
    if (!ext.extended())
      continue;
    MultiFab owner(ext.beyond.boxArray(), mfab.DistributionMap(), mfab.nComp(), 0);
    copy(owner, 0, mfab);
    mfab.ParallelCopy(owner, 0, 0, mfab.nComp(), IntVect(0), mfab.nGrowVect(),
                      geometry(leveldata).periodicity());
  }
}

// How a conversion treats the ghosts beyond the edge of a refined level
enum class Edge {
  from_coarse,    // interpolated from the point values of the coarser level
  keep_outermost, // converted, but the outermost layer is a copy
  convert_all     // converted, with one-sided differences in the outermost layer
};

struct Pass {
  CCTK_REAL residual;
  CCTK_REAL momentum;
};

// Passes that leave at most the error of `old_passes` passes pv = avg - (A - 1) pv. Chebyshev
// iteration alone leaves the same relative error at all scales, which for smooth fields would be of
// order h^2. The two simple passes at the start make it of order h^6. The factor 50 covers the
// maximum norm. An upper bound above the eigenvalue 1 is needed because a one-sided difference
// makes A non-normal. Both numbers were measured with random data on small dense matrices.
std::vector<Pass> solver_passes(const int old_passes, const int ndirs) {
  const CCTK_REAL rate = ndirs / CCTK_REAL(6);
  const CCTK_REAL digits = std::log(CCTK_REAL(50)) - (old_passes - 2) * std::log(rate);
  const std::size_t npasses = 2 + std::ceil(digits / std::acosh((2 - rate) / rate));
  const CCTK_REAL upper = 1.03;
  const CCTK_REAL centre = (upper + 1 - rate) / 2;
  const CCTK_REAL radius = (upper - 1 + rate) / 2;
  std::vector<Pass> passes{{1, 0}, {1, 0}, {1 / centre, 0}};
  CCTK_REAL rho = radius / centre;
  while (passes.size() < npasses) {
    const CCTK_REAL next = 1 / (2 * centre / radius - rho);
    passes.push_back({2 * next / radius, next * rho});
    rho = next;
  }
  return passes;
}

// out = in + residual * (avg - A in) + momentum * (in - old). `out` may be `old`.
void apply_pass(const amrex::Box &box, const int ncomp, const int normal, const Pass pass,
                const amrex::Array4<const CCTK_REAL> &avg,
                const amrex::Array4<const CCTK_REAL> &in,
                const amrex::Array4<const CCTK_REAL> &old,
                const amrex::Array4<const CCTK_REAL> &flag, const amrex::Array4<CCTK_REAL> &out) {
  // A zero step removes the second difference along the normal of a face.
  const int di = normal != 0;
  const int dj = normal != 1;
  const int dk = normal != 2;
  const bool masked = bool(flag);
  amrex::ParallelFor(
      box, ncomp, [=] AMREX_GPU_DEVICE(int i, int j, int k, int n) noexcept {
        const CCTK_REAL u = in(i, j, k, n);
        const CCTK_REAL lap = (in(i - di, j, k, n) - 2 * u + in(i + di, j, k, n)) +
                              (in(i, j - dj, k, n) - 2 * u + in(i, j + dj, k, n)) +
                              (in(i, j, k - dk, n) - 2 * u + in(i, j, k + dk, n));
        const CCTK_REAL theta = masked && flag(i, j, k) != 0 ? 0 : 1;
        out(i, j, k, n) = u + pass.residual * (avg(i, j, k, n) - u - theta * lap / 24) +
                          pass.momentum * (u - old(i, j, k, n));
      });
}

// Where a box ends with the array of the grid function and no other box goes on, set the ghost
// so that the centred second difference equals the one-sided 2 f0 - 5 f1 + 4 f2 - f3.
void extrapolate(MultiFab &mfab, const ExtendedBoxes &ext, const IntVect &nghosts) {
  for (amrex::MFIter mfi(mfab); mfi.isValid(); ++mfi) {
    const amrex::Box array_box = amrex::grow(ext.level[mfi.index()], nghosts);
    for (amrex::OrientationIter it; it; ++it) {
      const amrex::Orientation face = it();
      const int d = face.coordDir();
      if (mfab.nGrow(d) == 0 || mfi.validbox()[face] != array_box[face])
        continue;
      const IntVect in = IntVect::TheDimensionVector(d) * (face.isLow() ? 1 : -1);
      const auto beyond = ext.beyond.const_array(mfi);
      const auto f = mfab.array(mfi);
      amrex::ParallelFor(amrex::adjCell(mfi.validbox(), face), mfab.nComp(),
                         [=] AMREX_GPU_DEVICE(int i, int j, int k, int n) noexcept {
                           const IntVect I(i, j, k);
                           if (beyond(I))
                             f(I, n) = 4 * f(I + in, n) - 6 * f(I + 2 * in, n) +
                                       4 * f(I + 3 * in, n) - f(I + 4 * in, n);
                         });
    }
  }
}

// Fill the ghosts beyond the edge of a refined level from the coarser one.
void interpolate_from_coarse(const LevelData &leveldata, const std::vector<int> &groups) {
  const auto &levels = CarpetX::ghext->patchdata.at(leveldata.patch).leveldata;
  const LevelData &coarse = levels.at(leveldata.level - 1);
  std::array<CarpetX::task_manager, 3> tasks;
  for (const int gi : groups) {
    const auto &group = *leveldata.groupdata.at(gi);
    const auto &coarse_group = *coarse.groupdata.at(gi);
    CarpetX::FillPatch_ProlongateOnly(tasks[0], tasks[1], tasks[2], group, coarse_group,
                                      *group.mfab.at(0), *coarse_group.mfab.at(0),
                                      geometry(leveldata), geometry(coarse), group.interpolator,
                                      group.bcrecs);
  }
  for (auto &task : tasks) {
    task.run_tasks_serially();
    CarpetX::synchronize();
  }
}

// Convert the groups `from` to `to`, which have one centring: averages to point values with the
// accuracy of `old_passes` passes, or point values to averages if old_passes = 0. `normal` is
// the normal of the faces, or -1 for cells.
void convert(const std::vector<int> &from, const std::vector<int> &to, const int normal,
             const int old_passes, const Edge edge) {
  DECLARE_CCTK_PARAMETERS;
  static const int flag_group = CCTK_GroupIndex("AsterX::LOflag");
  assert(CarpetX::ghext->num_patches() == 1);
  // A named level type, not auto: nvcc refuses a device lambda inside a generic lambda.
  CarpetX::active_levels->loop_coarse_to_fine([&](LevelData &leveldata) {
    const auto field = [&](const int gi) -> MultiFab & {
      return *leveldata.groupdata.at(gi)->mfab.at(0);
    };
    const bool refined = leveldata.level > 0;
    const IntVect nghosts = field(to[0]).nGrowVect();
    int layers = 0;
    if (refined && edge != Edge::from_coarse)
      layers = nghosts.min() - (edge == Edge::keep_outermost);
    const ExtendedBoxes &ext =
        extended_boxes(leveldata, field(to[0]), open_faces(leveldata, to), layers);
    const bool extended = ext.extended();

    std::vector<int> first{0};
    for (const int gi : to)
      first.push_back(first.back() + field(gi).nComp());
    IntVect stencil(1);
    if (normal >= 0)
      stencil[normal] = 0;
    // Two iterates that swap roles, for all groups together
    std::array<MultiFab, 2> iterate;
    for (MultiFab &x : iterate)
      x.define(ext.beyond.boxArray(), ext.beyond.DistributionMap(), first.back(), stencil);

    const auto fill_ghosts = [&](MultiFab &x) {
      x.FillBoundary(0, x.nComp(), stencil, geometry(leveldata).periodicity(), true);
      if (extended)
        extrapolate(x, ext, nghosts);
      for (std::size_t g = 0; g < to.size(); ++g) {
        MultiFab part(x, amrex::make_alias, first[g], first[g + 1] - first[g]);
        leveldata.groupdata.at(to[g])->apply_boundary_conditions(part);
      }
      CarpetX::synchronize();
    };

    // Elsewhere the first pass reads the averages, and the exchanges set all ghosts.
    const bool has_fixed_ghosts = refined || extended;
    if (has_fixed_ghosts) {
      for (std::size_t g = 0; g < to.size(); ++g)
        MultiFab::Copy(field(to[g]), field(from[g]), 0, 0, field(to[g]).nComp(), nghosts);
      if (refined && edge == Edge::from_coarse)
        interpolate_from_coarse(leveldata, to);
      for (MultiFab &x : iterate)
        for (std::size_t g = 0; g < to.size(); ++g)
          copy(x, first[g], field(to[g]));
      fill_ghosts(iterate[0]);
    }

    const std::vector<Pass> passes =
        old_passes > 0 ? solver_passes(old_passes, normal < 0 ? 3 : 2) : std::vector<Pass>{{-1, 0}};
    const int npasses = passes.size();
    for (int k = 0; k < npasses; ++k) {
      MultiFab &out = iterate[(k + 1) % 2];
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
      for (amrex::MFIter mfi(out, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi)
        for (std::size_t g = 0; g < to.size(); ++g) {
          const auto avg = field(from[g]).const_array(mfi.index());
          const auto in = k == 0 && !has_fixed_ghosts
                              ? avg
                              : iterate[k % 2].const_array(mfi.index(), first[g]);
          // The first passes have no momentum, and `out` holds no iterate yet.
          const auto old = k < 2 ? in : out.const_array(mfi.index(), first[g]);
          const auto flag = normal < 0 && shock_pv_fallback
                                ? field(flag_group).const_array(mfi.index())
                                : amrex::Array4<const CCTK_REAL>{};
          apply_pass(mfi.tilebox(), first[g + 1] - first[g], normal, passes[k], avg, in, old, flag,
                     out.array(mfi.index(), first[g]));
        }
      if (k + 1 < npasses)
        fill_ghosts(out);
    }

    for (std::size_t g = 0; g < to.size(); ++g) {
      field(to[g]).ParallelCopy(iterate[npasses % 2], first[g], 0, field(to[g]).nComp(), IntVect(0),
                                nghosts, geometry(leveldata).periodicity());
      leveldata.groupdata.at(to[g])->apply_boundary_conditions(field(to[g]));
    }
    CarpetX::synchronize();
  });
}
} // namespace

// Right after a restart the point values stay those of the checkpoint: the next implicit solve
// starts from what the last repair left, not from a new conversion of the averages. Behind an open
// outer face a scheduled routine sets the ghosts of the averages, and the driver recovers the
// primitives on every stage state, which needs the conversion.
extern "C" void AsterX_Resistive_CellPointValues(CCTK_ARGUMENTS) {
  // not the ARGUMENTSX form: that one needs a grid block, and this routine runs in global mode
  DECLARE_CCTK_ARGUMENTS_AsterX_Resistive_CellPointValues;
  DECLARE_CCTK_PARAMETERS;
  static const std::vector<int> averages = group_indices({"AsterX::cons_vector", "AsterX::dEvec"});
  static const std::vector<int> points =
      group_indices({"AsterX::cons_vector_pv", "AsterX::dEvec_pv"});
  if (*resistive_imex_stage < 0 && !has_open_faces(points))
    return;
  // Under subcycling the point values of the coarser level belong to another time.
  convert(averages, points, -1, n_conspv_iters,
          use_subcycling ? Edge::keep_outermost : Edge::from_coarse);
}

extern "C" void AsterX_Resistive_FacePointValues(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;
  static const std::vector<int> averages =
      group_indices({"AsterX::dBx_stag_fa", "AsterX::dBy_stag_fa", "AsterX::dBz_stag_fa"});
  static const std::vector<int> points =
      group_indices({"AsterX::dBx_stag", "AsterX::dBy_stag", "AsterX::dBz_stag"});
  for (int d = 0; d < 3; ++d)
    convert({averages[d]}, {points[d]}, d, n_dBstagpv_iters, Edge::convert_all);
}

extern "C" void AsterX_Resistive_SetCellAverage_Initial(CCTK_ARGUMENTS) {
  convert(group_indices({"AsterX::dEvec_pv"}), group_indices({"AsterX::dEvec"}), -1, 0,
          Edge::keep_outermost);
}

// Keep the point values before a repair changes them (AsterX_Resistive_RepairApplyHO).
extern "C" void AsterX_Resistive_KeepPointValues(CCTK_ARGUMENTS) {
  static const std::vector<int> groups =
      group_indices({"AsterX::rhs_vector", "AsterX::cons_vector_pv"});
  CarpetX::active_levels->loop_serially([&](LevelData &leveldata) {
    MultiFab &kept = *leveldata.groupdata.at(groups[0])->mfab.at(0);
    MultiFab::Copy(kept, *leveldata.groupdata.at(groups[1])->mfab.at(0), 0, 0, kept.nComp(),
                   kept.nGrowVect());
  });
}

// The interpolation of B from faces to centres is of second order in the outermost layer of a
// box, which beyond an open outer face can lie inside the range of the next box.
extern "C" void AsterX_SyncPhysicaldB(CCTK_ARGUMENTS) {
  static const std::vector<int> groups = group_indices({"AsterX::dB"});
  CarpetX::active_levels->loop_serially([&](LevelData &leveldata) {
    take_owner_values(leveldata, groups, open_faces(leveldata, groups), 0);
  });
}

void SyncRefinementGhosts(const std::vector<int> &groups) {
  CarpetX::active_levels->loop_serially([&](LevelData &leveldata) {
    const int nghosts = leveldata.groupdata.at(groups[0])->mfab.at(0)->nGrow();
    OuterLayers outer;
    outer.fill(nghosts);
    if (leveldata.level > 0)
      take_owner_values(leveldata, groups, outer, nghosts - 1);
  });
}

// An implicit solve changes E alone. The driver solves this way without subcycling only.
extern "C" void AsterX_Resistive_SolvedPointValues(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;
  convert(group_indices({"AsterX::dEvec"}), group_indices({"AsterX::dEvec_pv"}), -1,
          n_conspv_iters, Edge::from_coarse);
}

} // namespace AsterX

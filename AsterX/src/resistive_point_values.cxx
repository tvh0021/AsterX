// Conversion between averages and point values in fourth-order resistive runs.
//
// The average of a cell or face and the value at its centre obey avg = A pv with
// A = 1 + theta L / 24, where L is the sum of the second differences over the cell (three
// directions) or face (two), and theta = 0 in cells flagged for low order. The eigenvalues of A
// lie in [1/2, 1] for cells and [2/3, 1] for faces, except next to an open outer face, one without
// symmetry and boundary condition. The ideal runs invert A with n passes pv = avg - (A - 1) pv, and
// so do faces here, and cells on levels that touch an open face. For cells on other levels and
// n > 7, Chebyshev iteration takes fewer passes, 13 for n = 22 (see cell_passes).
// Ghosts that no box of a level owns (beyond an outer face without a boundary condition, or
// beyond the edge of a refined level) are unknowns too where nothing else sets them. For them
// each box is extended into its ghosts, so that every point belongs to a box and an ordinary
// exchange gives all copies one value. The result does not depend on the box layout.
// On GPUs an exchange costs more than a pass. So several passes follow one exchange, and each also
// computes ghosts that other boxes hold, one layer less than the pass before.

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include "CarpetX/CarpetX/src/fillpatch.hxx"
#include "CarpetX/CarpetX/src/schedule.hxx"
#include "sync.hxx"

#include <AMReX_MultiFab.H>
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

MultiFab &field(const LevelData &leveldata, const int gi) {
  return *leveldata.groupdata.at(gi)->mfab.at(0);
}

std::vector<int> group_indices(const std::vector<const char *> &names) {
  std::vector<int> groups;
  for (const char *const name : names)
    groups.push_back(CCTK_GroupIndex(name));
  return groups;
}

struct Parts {
  MultiFab buffer;        // for parts of the arrays of a level
  std::vector<int> owner; // for each part, the index of its box
  void define(const std::vector<amrex::BoxList> &parts, const MultiFab &mfab, const int ncomp) {
    amrex::BoxList list(mfab.ixType());
    amrex::Vector<int> processes;
    for (int n = 0; n < int(parts.size()); ++n)
      for (const amrex::Box &box : parts[n]) {
        list.push_back(box);
        processes.push_back(mfab.DistributionMap()[n]);
        owner.push_back(n);
      }
    buffer.define(amrex::BoxArray(list), amrex::DistributionMapping(processes), ncomp, 0);
  }
};

struct ExtendedBoxes {
  amrex::BoxArray level;
  int ncomp = 0;       // of all groups
  bool at_domain_edge; // some box is
  bool open = false;   // some box, of any process, touches an open outer face (or any, with `all`)
  bool cuboid;         // the level is one cuboid, so all boxes end at the same outer faces
  std::vector<amrex::iMultiFab> grown; // by 0, 1, ... layers into other boxes, without data
  // On the extended boxes: 1 in ghosts that no box holds. It also keeps AMReX's caches alive.
  amrex::iMultiFab beyond;
  Parts ghosts; // the ghosts outside the level, or all
  Parts owned;  // what they are copied from: such ghosts in an extended box, cells near its faces
  bool extended() const { return beyond.boxArray() != level; }
};

// The boxes of a level, extended by `edge` layers where the level ends inside the domain, and by
// all ghosts beyond outer faces: every one, or those without a boundary condition. Not extended if
// edge < 0. With `all`, every outer face counts, and the parts are those of a whole exchange.
ExtendedBoxes &extended_boxes(const LevelData &leveldata, const std::vector<int> &groups,
                              const int edge, const bool all) {
  // Never destroyed: a static MultiFab would outlive the arenas of AMReX.
  using Key = std::tuple<int, std::vector<int>, int, bool>;
  static auto *const cache = new std::map<Key, ExtendedBoxes>;
  ExtendedBoxes &ext = (*cache)[{leveldata.level, groups, edge, all}];
  const MultiFab &mfab = field(leveldata, groups[0]);
  if (ext.level == mfab.boxArray() && ext.beyond.DistributionMap() == mfab.DistributionMap())
    return ext;
  ext = ExtendedBoxes{};
  ext.level = mfab.boxArray();
  const amrex::Geometry &geom = geometry(leveldata);
  const IntVect nghosts = mfab.nGrowVect();
  const amrex::BoxArray cells = amrex::convert(ext.level, IntVect::TheCellVector());
  ext.at_domain_edge = !geom.Domain().contains(amrex::grow(cells.minimalBox(), 1));
  ext.cuboid = cells.numPts() == cells.minimalBox().numPts() &&
               (leveldata.level == 0 || !geom.isAnyPeriodic());
  for (const int gi : groups)
    ext.ncomp += field(leveldata, gi).nComp();

  const auto &symmetries = CarpetX::ghext->patchdata.at(leveldata.patch).symmetries;
  amrex::BoxList boxes(mfab.ixType());
  for (int n = 0; n < cells.size(); ++n) {
    amrex::Box box = ext.level[n];
    for (amrex::OrientationIter it; it && edge >= 0; ++it) {
      const amrex::Orientation face = it();
      const int side = face.isHigh();
      const int d = face.coordDir();
      if (!geom.isPeriodic(d) && cells[n][face] == geom.Domain()[face]) {
        bool open = all;
        for (const int gi : groups)
          open |= symmetries[side][d] == CarpetX::symmetry_t::none &&
                  leveldata.groupdata.at(gi)->boundaries[side][d] == CarpetX::boundary_t::none;
        box.grow(face, open ? nghosts[d] : 0);
        ext.open |= open;
      } else if (edge > 0 &&
                 !cells.complementIn(amrex::adjCell(cells[n], face, edge), geom.periodicity())
                      .isEmpty())
        box.grow(face, edge);
    }
    boxes.push_back(box);
  }
  const amrex::BoxArray extended(std::move(boxes));
  ext.beyond.define(extended, mfab.DistributionMap(), 1, nghosts);
  ext.beyond.BuildMask(geom.Domain(), geom.periodicity(), 0, 1, 1, 0);
  const IntVect in_plane = IntVect(1) - mfab.ixType().ixType();
  const amrex::Box reach = amrex::grow(extended.minimalBox(),
                                       amrex::min(nghosts, geom.periodicity().intVect()));
  for (int layers = 0; layers < (ext.cuboid ? nghosts.min() : 1); ++layers) {
    amrex::BoxList grown(mfab.ixType());
    for (int n = 0; n < extended.size(); ++n)
      grown.push_back(amrex::grow(extended[n], layers * in_plane) & reach);
    ext.grown.emplace_back(amrex::BoxArray(std::move(grown)), mfab.DistributionMap(), 1, 0,
                           amrex::MFInfo().SetAlloc(false));
  }
  if (all || ext.extended()) {
    std::vector<amrex::BoxList> ghosts, owned;
    for (int n = 0; n < extended.size(); ++n) {
      const amrex::Box box = ext.level[n], array = amrex::grow(box, nghosts);
      ghosts.push_back(all ? amrex::boxDiff(array, box)
                           : ext.level.complementIn(array, geom.periodicity()));
      owned.push_back(ext.level.complementIn(extended[n], geom.periodicity()));
      if (all)
        owned.back().join(amrex::boxDiff(box, amrex::grow(box, -nghosts)));
    }
    ext.ghosts.define(ghosts, mfab, ext.ncomp);
    ext.owned.define(owned, mfab, ext.ncomp);
  }
  return ext;
}

// Copy all components to `buffer`, or back. `owner` is that of Parts, or empty for equal boxes.
void copy(const LevelData &leveldata, const std::vector<int> &groups, MultiFab &buffer,
          const int first, const std::vector<int> &owner, const bool back) {
  // In one stream the kernels need no synchronization among themselves.
  const auto info = amrex::MFItInfo().UseDefaultStream().DisableDeviceSync();
  for (amrex::MFIter mfi(buffer, info); mfi.isValid(); ++mfi) {
    const int box = owner.empty() ? mfi.index() : owner[mfi.index()];
    amrex::GpuArray<amrex::Array4<CCTK_REAL>, 24> arrays;
    int ncomp = 0;
    for (const int gi : groups)
      for (int n = 0; n < field(leveldata, gi).nComp(); ++n) {
        assert(ncomp < int(arrays.size()));
        arrays[ncomp++] = field(leveldata, gi).array(box, n);
      }
    const auto values = buffer.array(mfi, first);
    amrex::ParallelFor(mfi.fabbox() & field(leveldata, groups[0])[box].box(), ncomp,
                       [=] AMREX_GPU_DEVICE(int i, int j, int k, int n) noexcept {
                         if (back)
                           arrays[n](i, j, k) = values(i, j, k, n);
                         else
                           values(i, j, k, n) = arrays[n](i, j, k);
                       });
  }
}

// Give every ghost outside a level that lies in an extended box the value of that box. The ghosts
// inside the level must have been exchanged, or are with `all`, and the outer boundary conditions
// follow. One message per level and process holds all groups; the levels are exchanged together.
void take_owner_values(const std::vector<int> &groups, const bool all) {
  const auto boxes = [&](const LevelData &leveldata) -> ExtendedBoxes & {
    const bool edges = leveldata.level > 0 && keep_local_edge_E();
    const int layers = edges ? field(leveldata, groups[0]).nGrow() - 1 : -1;
    return extended_boxes(leveldata, groups, all ? layers : 0, all);
  };
  CarpetX::active_levels->loop_serially([&](const LevelData &leveldata) {
    ExtendedBoxes &ext = boxes(leveldata);
    if (!all && !ext.extended())
      return;
    copy(leveldata, groups, ext.ghosts.buffer, 0, ext.ghosts.owner, false);
    copy(leveldata, groups, ext.owned.buffer, 0, ext.owned.owner, false);
    ext.ghosts.buffer.ParallelCopy_nowait(ext.owned.buffer, geometry(leveldata).periodicity());
  });
  CarpetX::active_levels->loop_serially([&](const LevelData &leveldata) {
    ExtendedBoxes &ext = boxes(leveldata);
    if (!all && !ext.extended())
      return;
    ext.ghosts.buffer.ParallelCopy_finish();
    copy(leveldata, groups, ext.ghosts.buffer, 0, ext.ghosts.owner, true);
  });
  CarpetX::synchronize();
  if (!all)
    return;
  CarpetX::active_levels->loop_serially([&](const LevelData &leveldata) {
    for (const int gi : groups)
      leveldata.groupdata.at(gi)->apply_boundary_conditions(field(leveldata, gi));
  });
  CarpetX::synchronize();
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

// Passes for cells whose error at any scale is at most the one that `old_passes` plain passes
// pv = avg - (A - 1) pv leave at their worst scale. Where they are not fewer, the plain ones stay,
// and always for faces, whose divergence shows any error of smooth waves. Chebyshev iteration alone
// leaves the same relative error at all scales, which for smooth fields would be of order h^2. The
// two simple passes at the start make it of order h^6. The factor 50 covers the maximum norm. An
// upper bound above the eigenvalue 1 is needed because a one-sided difference makes A non-normal.
// Both numbers were measured with random data on small dense matrices. Next to an open outer face
// limited cells give eigenvalues up to 1.25 and complex ones, so the plain passes stay there too.
std::vector<Pass> cell_passes(const int old_passes, const bool open) {
  const CCTK_REAL rate = 0.5;
  const CCTK_REAL digits = std::log(CCTK_REAL(50)) - (old_passes - 2) * std::log(rate);
  const std::size_t npasses = 2 + std::ceil(digits / std::acosh((2 - rate) / rate));
  if (open || old_passes <= int(npasses))
    return std::vector<Pass>(old_passes, Pass{1, 0});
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

// Copy `from` to `to`, but interpolate the ghosts beyond the level from the coarser level's `to`.
void interpolate_from_coarse(const LevelData &leveldata, const std::vector<int> &from,
                             const std::vector<int> &to) {
  const auto &levels = CarpetX::ghext->patchdata.at(leveldata.patch).leveldata;
  const LevelData &coarse = levels.at(leveldata.level - 1);
  std::array<CarpetX::task_manager, 3> tasks;
  for (std::size_t g = 0; g < to.size(); ++g) {
    const auto &group = *leveldata.groupdata.at(to[g]);
    const auto &coarse_group = *coarse.groupdata.at(to[g]);
    MultiFab &mfab = *group.mfab.at(0);
    MultiFab::Copy(mfab, field(leveldata, from[g]), 0, 0, mfab.nComp(), mfab.nGrowVect());
    CarpetX::FillPatch_ProlongateOnly(tasks[0], tasks[1], tasks[2], group, coarse_group, mfab,
                                      *coarse_group.mfab.at(0), geometry(leveldata),
                                      geometry(coarse), group.interpolator, group.bcrecs);
  }
  for (auto &task : tasks) {
    task.run_tasks_serially();
    CarpetX::synchronize();
  }
}

// The conversion of groups with the same centring on one level
struct Part {
  const LevelData &leveldata;
  const std::vector<int> &groups;
  const ExtendedBoxes &ext;
  MultiFab values; // the averages, then two iterates that swap roles
  int valid;       // the layers of ghosts in which the newest iterate is up to date
};

// Apply the boundary conditions. Where a box ends with its array and no other box goes on, set the
// ghosts so that the centred second difference is the one-sided 2 f0 - 5 f1 + 4 f2 - f3.
void fill_outer_ghosts(std::vector<Part> &parts, const int iterate) {
  // One kernel for all of them. A tag of AMReX holds just what it needs: the iterate, `beyond`, the
  // layer of ghosts and the direction into the box.
  using Tag = amrex::Array4CopyTag<CCTK_REAL, int>;
  amrex::Vector<Tag> tags;
  bool at_domain_edge = false;
  for (Part &part : parts) {
    at_domain_edge |= part.ext.at_domain_edge;
    const MultiFab &mfab = field(part.leveldata, part.groups[0]);
    for (const int box : part.values.IndexArray())
      for (amrex::OrientationIter it; it; ++it) {
        const int d = it().coordDir();
        if (mfab.ixType().nodeCentered(d) || part.values.box(box)[it()] != mfab[box].box()[it()])
          continue;
        const IntVect in = IntVect::TheDimensionVector(d) * (it().isLow() ? 1 : -1);
        tags.push_back({part.values[box].array(iterate * part.ext.ncomp, part.ext.ncomp), 0,
                        part.ext.beyond.const_array(box),
                        amrex::adjCell(part.ext.grown.back().box(box), it()), in.dim3()});
      }
  }
  // The kernel waits for its stream even without tags.
  if (tags.empty() && !at_domain_edge)
    return;
  amrex::ParallelFor(tags, [=] AMREX_GPU_DEVICE(int i, int j, int k, const Tag &tag) noexcept {
    const IntVect I(i, j, k), in(tag.offset.x, tag.offset.y, tag.offset.z);
    const auto &f = tag.dfab;
    for (int n = 0; tag.sfab(I) && n < f.nComp(); ++n)
      f(I, n) = 4 * f(I + in, n) - 6 * f(I + 2 * in, n) + 4 * f(I + 3 * in, n) - f(I + 4 * in, n);
  });
  for (Part &part : parts) {
    // On an unrefined level without open faces the averages have all ghosts.
    const bool filled = iterate == 0 && part.leveldata.level == 0 && !part.ext.extended();
    if (filled || !part.ext.at_domain_edge)
      continue;
    int next = iterate * part.ext.ncomp;
    for (const int gi : part.groups) {
      MultiFab alias(part.values, amrex::make_alias, next, field(part.leveldata, gi).nComp());
      part.leveldata.groupdata.at(gi)->apply_boundary_conditions(alias);
      next += alias.nComp();
    }
  }
  CarpetX::synchronize();
}

// out = in + residual * (avg - A in) + momentum * (in - old) in one layer of ghosts less than is
// valid. `out` may be `old`.
void apply_pass(Part &part, const Pass pass, const int in, const int old, const int out,
                const bool masked) {
  static const int flag_group = CCTK_GroupIndex("AsterX::LOflag");
  const amrex::iMultiFab &shape = part.ext.grown.at(--part.valid);
  const int ncomp = part.ext.ncomp;
  // A zero step removes the second difference along the normal of a face.
  const int di = shape.ixType().cellCentered(0);
  const int dj = shape.ixType().cellCentered(1);
  const int dk = shape.ixType().cellCentered(2);
  const auto arrays = part.values.arrays();
  const auto flags = field(part.leveldata, flag_group).const_arrays();
  amrex::ParallelFor(
      shape, IntVect(0), ncomp,
      [=] AMREX_GPU_DEVICE(int b, int i, int j, int k, int n) noexcept {
        const auto &f = arrays[b];
        const int m = in * ncomp + n;
        const CCTK_REAL u = f(i, j, k, m);
        const CCTK_REAL lap = (f(i - di, j, k, m) - 2 * u + f(i + di, j, k, m)) +
                              (f(i, j - dj, k, m) - 2 * u + f(i, j + dj, k, m)) +
                              (f(i, j, k - dk, m) - 2 * u + f(i, j, k + dk, m));
        const CCTK_REAL theta = masked && flags[b](i, j, k) != 0 ? 0 : 1;
        f(i, j, k, out * ncomp + n) =
            u + pass.residual * (f(i, j, k, n) - u - theta * lap / 24) +
            pass.momentum * (u - f(i, j, k, old * ncomp + n));
      });
}

// Convert averages to point values in place of `old_passes` plain passes, or point values to
// averages if old_passes = 0. The groups in one entry of `from` and `to` have the same centring.
void convert(const std::vector<std::vector<int>> &from, const std::vector<std::vector<int>> &to,
             const int old_passes, const Edge edge) {
  DECLARE_CCTK_PARAMETERS;
  assert(CarpetX::ghext->num_patches() == 1);
  const bool faces = edge == Edge::convert_all;
  const auto boxes = [&](const LevelData &leveldata, const std::size_t s) -> auto & {
    const bool converted = leveldata.level > 0 && edge != Edge::from_coarse;
    const int layers = field(leveldata, to[s][0]).nGrow() - (edge == Edge::keep_outermost);
    return extended_boxes(leveldata, to[s], converted ? layers : 0, false);
  };
  const auto level_passes = [&](const LevelData &leveldata) {
    return old_passes == 0 ? std::vector<Pass>{{-1, 0}}
           : faces         ? std::vector<Pass>(old_passes, Pass{1, 0})
                           : cell_passes(old_passes, boxes(leveldata, 0).open);
  };
  // All levels share each round of messages, unless they need the result on the coarser level or
  // take another number of passes.
  std::vector<std::vector<const LevelData *>> rounds;
  CarpetX::active_levels->loop_coarse_to_fine([&](const LevelData &leveldata) {
    if (rounds.empty() || edge == Edge::from_coarse ||
        level_passes(leveldata).size() != level_passes(*rounds.back()[0]).size())
      rounds.emplace_back();
    rounds.back().push_back(&leveldata);
  });
  for (const auto &levels : rounds) {
    const std::vector<Pass> passes = level_passes(*levels[0]);
    std::vector<Part> parts;
    for (const LevelData *const level : levels) {
      const bool refined = level->level > 0;
      const bool interpolated = refined && edge == Edge::from_coarse;
      const int nghosts = field(*level, to[0][0]).nGrow();
      for (std::size_t s = 0; s < to.size(); ++s) {
        const ExtendedBoxes &ext = boxes(*level, s);
        if (interpolated)
          interpolate_from_coarse(*level, from[s], to[s]);
        // The averages were exchanged. Outside the level, though, boxes may differ, except in face
        // averages beyond an edge, which are the curl of an interpolated potential.
        const bool valid = ext.cuboid && (!ext.extended() || (faces && !ext.at_domain_edge));
        parts.push_back({*level, to[s], ext, {}, valid ? nghosts : 0});
        MultiFab &values = parts.back().values;
        values.define(ext.beyond.boxArray(), ext.beyond.DistributionMap(), 3 * ext.ncomp, nghosts);
        // On a refined level some ghosts of the iterates keep the values that they get here.
        for (int n = 0; n < (refined ? 3 : 1); ++n)
          copy(*level, interpolated ? to[s] : from[s], values, n * ext.ncomp, {}, false);
      }
    }
    int in = 0; // the newest iterate
    for (std::size_t k = 0;; ++k) {
      const bool finished = k == passes.size();
      // A ghost face on a periodic boundary has both copies of that face as sources, and they can
      // differ by rounding. The second fill, not across that boundary, sets it to its own side's.
      for (int fill = 0; fill < (faces && geometry(*levels[0]).isAnyPeriodic() ? 2 : 1); ++fill) {
        for (Part &part : parts) {
          const IntVect period = geometry(part.leveldata).periodicity().intVect();
          const IntVect normal = period * part.values.ixType().ixType();
          const bool twice = part.leveldata.level == 0 && normal != 0;
          // FillPatch_Sync below fills all these ghosts again.
          if (finished && faces && part.leveldata.level == 0 && period != 0 && !part.ext.extended())
            continue;
          if ((part.valid != 0 && !finished) || (fill == 1 && !twice))
            continue;
          // Passes with momentum also use the iterate before, whose one valid layer allows two.
          const int halo = part.ext.cuboid && edge != Edge::keep_outermost ? (faces ? 3 : 2) : 1;
          const int layers = finished ? part.values.nGrow() : halo;
          part.values.FillBoundary_nowait(in * part.ext.ncomp, part.ext.ncomp, IntVect(layers),
                                          amrex::Periodicity(period - fill * normal), layers == 1);
          part.valid = fill == int(twice) ? layers : 0; // 0: the second fill is still to come
        }
        for (Part &part : parts)
          part.values.FillBoundary_finish();
      }
      if (finished)
        break;
      fill_outer_ghosts(parts, in);
      const int out = 1 + k % 2;
      // Without momentum `out` may hold no iterate or one with invalid ghosts.
      const int old = passes[k].momentum == 0 ? in : out;
      for (Part &part : parts)
        apply_pass(part, passes[k], in, old, out, !faces && shock_pv_fallback);
      in = out;
    }
    for (Part &part : parts)
      copy(part.leveldata, part.groups, part.values, in * part.ext.ncomp, {}, true);
    CarpetX::synchronize();
    CarpetX::task_manager tasks;
    for (const Part &part : parts)
      for (const int gi : part.groups) {
        const auto &group = *part.leveldata.groupdata.at(gi);
        const amrex::Geometry &geom = geometry(part.leveldata);
        // Boxes share faces, which only on a cuboid get the same value from all of them, and in a
        // periodic domain a ghost can take either copy of a face on its boundary.
        if (faces && (!part.ext.cuboid || geom.isAnyPeriodic()))
          CarpetX::FillPatch_Sync(tasks, group, field(part.leveldata, gi), geom);
        else
          group.apply_boundary_conditions(field(part.leveldata, gi));
      }
    tasks.run_tasks_serially();
    CarpetX::synchronize();
  }
}
} // namespace

extern "C" void AsterX_Resistive_CellPointValues(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;
  // Under subcycling the point values of the coarser level belong to another time.
  convert({group_indices({"AsterX::cons_vector", "AsterX::dEvec"})},
          {group_indices({"AsterX::cons_vector_pv", "AsterX::dEvec_pv"})}, n_conspv_iters,
          use_subcycling ? Edge::keep_outermost : Edge::from_coarse);
}

extern "C" void AsterX_Resistive_FacePointValues(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;
  convert({group_indices({"AsterX::dBx_stag_fa"}), group_indices({"AsterX::dBy_stag_fa"}),
           group_indices({"AsterX::dBz_stag_fa"})},
          {group_indices({"AsterX::dBx_stag"}), group_indices({"AsterX::dBy_stag"}),
           group_indices({"AsterX::dBz_stag"})},
          n_dBstagpv_iters, Edge::convert_all);
}

extern "C" void AsterX_Resistive_SetCellAverage_Initial(CCTK_ARGUMENTS) {
  convert({group_indices({"AsterX::dEvec_pv"})}, {group_indices({"AsterX::dEvec"})}, 0,
          Edge::keep_outermost);
}

// Keep the point values before a repair changes them (AsterX_Resistive_RepairApplyHO).
extern "C" void AsterX_Resistive_KeepPointValues(CCTK_ARGUMENTS) {
  CarpetX::active_levels->loop_serially([&](LevelData &leveldata) {
    copy(leveldata, group_indices({"AsterX::cons_vector_pv"}),
         field(leveldata, CCTK_GroupIndex("AsterX::rhs_vector")), 0, {}, false);
  });
  CarpetX::synchronize();
}

// The interpolation of B from faces to centres is of second order in the outermost layer of a
// box, which beyond an open outer face can lie inside the range of the next box.
extern "C" void AsterX_SyncPhysicaldB(CCTK_ARGUMENTS) {
  take_owner_values(group_indices({"AsterX::dB"}), false);
}

void SyncAllGhosts(const std::vector<int> &groups) { take_owner_values(groups, true); }

// An implicit solve changes E alone. The driver solves this way without subcycling only.
extern "C" void AsterX_Resistive_SolvedPointValues(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;
  convert({group_indices({"AsterX::dEvec"})}, {group_indices({"AsterX::dEvec_pv"})},
          n_conspv_iters, Edge::from_coarse);
}

} // namespace AsterX

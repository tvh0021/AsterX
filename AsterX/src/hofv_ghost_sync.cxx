// gpu4 S-ghost: physical outer ghost ownership for S1/S2. See hofv_ghost_sync.hxx.

#include "hofv_ghost_sync.hxx"

#include <cctk.h>

#include "../../../CarpetX/CarpetX/src/driver.hxx"
#include "../../../CarpetX/CarpetX/src/schedule.hxx"

#include <AMReX_BoxArray.H>
#include <AMReX_BoxList.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <cassert>
#include <limits>
#include <map>
#include <memory>
#include <vector>

namespace AsterX {
namespace HofvGhost {

namespace {

// Staging MultiFab for one group: the group's boxes, each extended by the
// ghost width on every non-periodic domain face it touches, with the group's
// distribution, components and ghost width.
struct Staging {
  amrex::BoxArray source_boxes;
  amrex::DistributionMapping dmap;
  std::unique_ptr<amrex::MultiFab> mfab;
};

amrex::MultiFab &staging_for(const int gi, const amrex::MultiFab &mfab,
                             const amrex::Geometry &geom) {
  // Allocated once per group and reused for every solve pass. The map is
  // never destroyed: a static MultiFab destructor would run after
  // amrex::Finalize has released the arenas.
  static auto *const cache = new std::map<int, Staging>;
  Staging &s = (*cache)[gi];
  if (s.mfab && s.source_boxes == mfab.boxArray() &&
      s.dmap == mfab.DistributionMap() && s.mfab->nComp() == mfab.nComp() &&
      s.mfab->nGrowVect() == mfab.nGrowVect())
    return *s.mfab;

  const amrex::Box domain = amrex::convert(geom.Domain(), mfab.ixType());
  const amrex::IntVect ng = mfab.nGrowVect();
  amrex::BoxList boxes(mfab.ixType());
  for (int idx = 0; idx < mfab.boxArray().size(); ++idx) {
    amrex::Box box = mfab.boxArray()[idx];
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
      if (geom.isPeriodic(d))
        continue;
      if (box.smallEnd(d) == domain.smallEnd(d))
        box.growLo(d, ng[d]);
      if (box.bigEnd(d) == domain.bigEnd(d))
        box.growHi(d, ng[d]);
    }
    boxes.push_back(box);
  }
  s.source_boxes = mfab.boxArray();
  s.dmap = mfab.DistributionMap();
  s.mfab = std::make_unique<amrex::MultiFab>(amrex::BoxArray(std::move(boxes)),
                                             s.dmap, mfab.nComp(), ng);
  // Every point copied back is covered by an extended box (or its periodic
  // image), so these NaNs never reach the grid function; they would expose a
  // coverage error at once.
  s.mfab->setVal(std::numeric_limits<amrex::Real>::quiet_NaN());
  return *s.mfab;
}

} // namespace

bool has_boundary_strip() {
  const auto &gh = *CarpetX::ghext;
  return gh.num_patches() == 1 && gh.num_levels(0) == 1 &&
         !gh.patchdata.at(0).amrcore->Geom(0).isAllPeriodic();
}

void exchange_boundary_strip(const std::vector<int> &groups) {
  assert(CarpetX::active_levels);
  assert(has_boundary_strip());
  const amrex::Geometry &geom = CarpetX::ghext->patchdata.at(0).amrcore->Geom(0);
  const amrex::Periodicity period = geom.periodicity();

  // A named level type, not auto: nvcc refuses a device lambda inside a
  // generic lambda.
  using LevelData = CarpetX::GHExt::PatchData::LevelData;
  for (const int gi : groups) {
    assert(gi >= 0);
    CarpetX::active_levels->loop_serially([&](LevelData &leveldata) {
      assert(leveldata.patch == 0 && leveldata.level == 0);
      auto &restrict groupdata = *leveldata.groupdata.at(gi);
      assert(!groupdata.mfab.empty());
      amrex::MultiFab &mfab = *groupdata.mfab.at(0);
      amrex::MultiFab &staged = staging_for(gi, mfab, geom);
      const int ncomp = mfab.nComp();
      const amrex::IntVect ng = mfab.nGrowVect();

      // Stage the valid region and, on boundary boxes, the physical ghosts.
      for (amrex::MFIter mfi(staged); mfi.isValid(); ++mfi) {
        const auto src = mfab.const_array(mfi.index());
        const auto dst = staged.array(mfi);
        amrex::ParallelFor(mfi.validbox(), ncomp,
                           [=] AMREX_GPU_DEVICE(int i, int j, int k, int n) {
                             dst(i, j, k, n) = src(i, j, k, n);
                           });
      }
      CarpetX::synchronize();

      // Shared nodes take the owner's value, then every ghost of a staged
      // box takes the value of the staged box (or periodic image) that
      // contains it.
      if (!staged.ixType().cellCentered())
        staged.OverrideSync(period);
      staged.FillBoundary(period);

      // Copy back the points outside the domain in a non-periodic direction.
      amrex::Box physical_domain = amrex::convert(geom.Domain(), mfab.ixType());
      for (int d = 0; d < AMREX_SPACEDIM; ++d)
        if (geom.isPeriodic(d))
          physical_domain.grow(d, ng[d]);
      for (amrex::MFIter mfi(mfab); mfi.isValid(); ++mfi) {
        const auto src = staged.const_array(mfi.index());
        const auto dst = mfab.array(mfi);
        amrex::ParallelFor(
            mfi.fabbox(), ncomp,
            [=] AMREX_GPU_DEVICE(int i, int j, int k, int n) {
              if (!physical_domain.contains(amrex::IntVect(i, j, k)))
                dst(i, j, k, n) = src(i, j, k, n);
            });
      }
      CarpetX::synchronize();
    });
  }
}

} // namespace HofvGhost
} // namespace AsterX

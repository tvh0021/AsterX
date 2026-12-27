#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>
#include <cctk_Schedule.h>

#include "../../../CarpetX/CarpetX/src/fillpatch.hxx"
#include "../../../CarpetX/CarpetX/src/schedule.hxx"
#include "../../../CarpetX/CarpetX/src/task_manager.hxx"

#include "hofv_ghost_sync.hxx"
#include "hofv_options.hxx"
#include "sync.hxx"

#include <cassert>
#include <vector>

namespace AsterX {
using namespace CarpetX;

////////////////////////////////////////////////////////////////////////////////
// Level-window helpers (declared in sync.hxx, except has_aligned_child)

// `level` has a child that is in the active window, i.e. is time-aligned
// with it.
static bool has_aligned_child(const int level) {
  assert(active_levels);
  return level + 1 < active_levels->max_level;
}

bool full_cascade() {
  assert(active_levels);
  return active_levels->min_level == 0;
}

void RestrictFromAlignedChildren(const cGH *const cctkGH,
                                 const std::vector<int> &groups) {
  assert(active_levels);
  // The window form restricts every level pair (L, L + 1) with both levels in
  // the active window [min_level, max_level), i.e. every level whose child is
  // time-aligned with it (has_aligned_child), finest pair first. Under
  // subcycling a coarse-only batch has no active child, so nothing is
  // restricted; without subcycling every level is active, so this is the same
  // as restricting from every level but the finest. It restricts exactly
  // `groups`, whatever their restrict tags.
  RestrictNoPoison(cctkGH, active_levels->min_level, active_levels->max_level,
                   groups);
}

void SyncGhostsOnly(const cGH *const cctkGH, const std::vector<int> &groups) {
  SyncGroupsByDirIGhostOnly(cctkGH, groups.size(), groups.data(), nullptr);
}

////////////////////////////////////////////////////////////////////////////////

// Under resistive HOFV, reconciles the duplicated nodal copies of the vector
// potential, Psi and IG before this entry's SYNC fills the ghosts: AMReX
// OverrideSync gives every shared node of Avec_x/y/z, Psi and IG one value. It
// acts only on the nodal groups that this invocation lists in its SYNC: any
// scheduled entry whose SYNC list names these groups triggers the reconcile
// (the ODESolvers_PostStep and postregrid entries, and an alias such as the
// suite's recovery sync). Aliases that sync other groups after PerA_Add leave
// the seam jump alone. Otherwise a no-op.
// CarpetX's SYNC and prolongation also give shared nodal points one value,
// with the same owner rule, so the SYNC that follows repeats this reconcile and
// leaves its result unchanged.
// Across a periodic boundary the owner of a shared point is the copy at the
// lower end of the domain. A user whose vector potential is not periodic (for
// example a linear part) must therefore wrap every SYNC, prolongation and
// regrid of Avec_x/y/z, not only this routine, as the suite does with PerA_Sub
// (BEFORE) and PerA_Add (AFTER): subtract the jump before and add it back
// after, or the sync erases the jump across the seam. Restriction from a
// finer level that ends on a periodic boundary also gives the copy on the
// other side the restricted value, which removes the jump there.
extern "C" void AsterX_Sync(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;
  if (!(use_resistive && use_ho_fv))
    return;

  static const std::vector<int> candidates = {
      CCTK_GroupIndex("AsterX::Avec_x"), CCTK_GroupIndex("AsterX::Avec_y"),
      CCTK_GroupIndex("AsterX::Avec_z"), CCTK_GroupIndex("AsterX::Psi"),
      CCTK_GroupIndex("AsterX::IG")};

  const cFunctionData *const fd = CCTK_ScheduleQueryCurrentFunction(cctkGH);
  if (!fd)
    return;
  std::vector<int> selected;
  for (const int gi : candidates)
    for (int i = 0; i < fd->n_SyncGroups; ++i)
      if (fd->SyncGroups[i] == gi) {
        selected.push_back(gi);
        break;
      }
  if (selected.empty())
    return;

  assert(active_levels);
  active_levels->loop_serially([&](auto &leveldata) {
    const auto &geom =
        ghext->patchdata.at(leveldata.patch).amrcore->Geom(leveldata.level);
    for (const int gi : selected) {
      auto &gd = *leveldata.groupdata.at(gi);
      gd.mfab.at(0)->OverrideSync(geom.periodicity());
      for (auto &valid : gd.valid.at(0))
        valid.set_ghosts(false, []() {
          return "AsterX_Sync: nodal copies reconciled, request ghost exchange";
        });
    }
  });
  synchronize();
}

void ApplyOuterBC(CCTK_ARGUMENTS, const std::vector<int> &groups) {
  task_manager tasks1;
  task_manager tasks2;

  for (const int gi : groups) {
    active_levels->loop_serially([&](auto &restrict leveldata) {
      auto &restrict groupdata = *leveldata.groupdata.at(gi);

      const int ntls = groupdata.mfab.size();
      const int sync_tl = ntls > 1 ? ntls - 1 : ntls;

      // Copy from adjacent boxes on same level and apply boundary conditions
      // Even though this introduces additional communication, it makes the code
      // compatible with symmetries.
      for (int tl = 0; tl < sync_tl; ++tl) {
        tasks1.submit_serially([&tasks2, &leveldata, &groupdata, tl]() {
          FillPatch_Sync(tasks2, groupdata, *groupdata.mfab.at(tl),
                         ghext->patchdata.at(leveldata.patch)
                             .amrcore->Geom(leveldata.level));
        });
      } // for tl
    });
  } // for gi

  tasks1.run_tasks_serially();
  synchronize();
  tasks2.run_tasks_serially();
  synchronize();

  assert(ghext->num_patches() == 1);
}

extern "C" void AsterX_ApplyOuterBCOnPrim(CCTK_ARGUMENTS) {
  static const std::vector<int> groups = {
      CCTK_GroupIndex("HydroBaseX::rho"),
      CCTK_GroupIndex("HydroBaseX::vel"),
      CCTK_GroupIndex("HydroBaseX::eps"),
      CCTK_GroupIndex("HydroBaseX::press"),
      CCTK_GroupIndex("HydroBaseX::Bvec"),
      CCTK_GroupIndex("HydroBaseX::temperature"),
      CCTK_GroupIndex("HydroBaseX::entropy"),
      CCTK_GroupIndex("HydroBaseX::Ye"),
      CCTK_GroupIndex("AsterX::zvec"),
      CCTK_GroupIndex("AsterX::svec"),
      CCTK_GroupIndex("AsterX::dBx_stag"),
      CCTK_GroupIndex("AsterX::dBy_stag"),
      CCTK_GroupIndex("AsterX::dBz_stag")};

  ApplyOuterBC(CCTK_PASS_CTOC, groups);
  DECLARE_CCTK_PARAMETERS;
  if (use_resistive) { // AsterX_Resistive_ApplyOuterBC
    static const std::vector<int> resistive_groups = {CCTK_GroupIndex("AsterX::Evec")};
    ApplyOuterBC(CCTK_PASS_CTOC, resistive_groups);
  }
  if (keep_local_edge_E()) {
    // The recovered fields that the edge electric field reads in the ghosts
    // beyond a refinement boundary.
    static const std::vector<int> recovered = {
        CCTK_GroupIndex("HydroBaseX::rho"),
        CCTK_GroupIndex("HydroBaseX::vel"),
        CCTK_GroupIndex("HydroBaseX::eps"),
        CCTK_GroupIndex("HydroBaseX::press"),
        CCTK_GroupIndex("HydroBaseX::Bvec"),
        CCTK_GroupIndex("HydroBaseX::temperature"),
        CCTK_GroupIndex("HydroBaseX::entropy"),
        CCTK_GroupIndex("HydroBaseX::Ye"),
        CCTK_GroupIndex("AsterX::zvec"),
        CCTK_GroupIndex("AsterX::svec"),
        CCTK_GroupIndex("AsterX::Evec")};
    HofvGhost::exchange_refinement_ghosts(recovered);
  }
}

// Same-level ghost exchange of `groups` on every active level that has an
// aligned child, i.e. on the levels RestrictFromAlignedChildren has just
// rewritten; the other levels were not restricted, so their ghost copies still
// match the neighbouring interiors. Like CarpetX's SYNC, the exchange also
// gives each face or vertex shared by two boxes one value, so both boxes use
// the same restricted flux there.
// No outer boundary conditions are applied: ghost points that lie outside the
// domain or beyond a refinement boundary keep their locally computed values,
// only the ghost points covered by a neighbouring box are refreshed from its
// interior. In particular the ghost points beyond a reflection symmetry plane
// are not refreshed (that needs the parities of `groups`, which the flux and G
// groups do not declare), so they keep the unrestricted values even where
// their mirror image was restricted.
// Single patch only: ghost points on an inter-patch boundary would need
// MultiPatch_Interpolate.
static void FillGhostsFromNeighbours(const cGH *const cctkGH,
                                     const std::vector<int> &groups) {
  assert(active_levels);
  assert(ghext->num_patches() == 1);
  for (const int gi : groups) {
    active_levels->loop_serially([&](auto &restrict leveldata) {
      if (!has_aligned_child(leveldata.level))
        return;
      auto &restrict groupdata = *leveldata.groupdata.at(gi);
      const int ntls = groupdata.mfab.size();
      const int sync_tl = ntls > 1 ? ntls - 1 : ntls;
      const auto &geom =
          ghext->patchdata.at(leveldata.patch).amrcore->Geom(leveldata.level);
      for (int tl = 0; tl < sync_tl; ++tl) {
        auto &mfab = *groupdata.mfab.at(tl);
        mfab.FillBoundaryAndSync(0, mfab.nComp(), mfab.nGrowVect(),
                                 geom.periodicity());
      }
    });
  }
  synchronize();
}

bool fluxes_are_face_averages() {
  DECLARE_CCTK_PARAMETERS;
  return hofv_refinement() && restrict_fluxes && !use_subcycling &&
         ghext->num_levels() > 1;
}

// Point fluxes F at face centres to face averages F + theta lap_perp(F)/24, with
// the face theta of calc_FV_flux (0 where a cell next to the face is flagged).
// Done on every level before the restriction: the mean of the four fine face
// averages is the coarse face average, while the mean of four fine point values
// misses the coarse point value by H^2/32 lap_perp(F), and a transverse
// correction added after the restriction differs between the levels. Averages
// of face-averaged fluxes: McCorquodale & Colella 2011.
// The first `ncomp` components of each group are converted (all if ncomp < 0).
// `groups` come in triples x, y, z.
static void FluxesToFaceAverages(const std::vector<int> &groups,
                                 const int ncomp) {
  const int gi_flag = CCTK_GroupIndex("AsterX::LOflag");
  for (int g = 0; g < int(groups.size()); ++g) {
    const int d = g % 3;
    // A named level type, not auto: nvcc refuses a device lambda inside a
    // generic lambda.
    using LevelData = GHExt::PatchData::LevelData;
    active_levels->loop_serially([&](LevelData &leveldata) {
      auto &mfab = *leveldata.groupdata.at(groups[g])->mfab.at(0);
      const auto &flag = *leveldata.groupdata.at(gi_flag)->mfab.at(0);
      const int nc = ncomp < 0 ? mfab.nComp() : ncomp;
      amrex::MultiFab old(mfab.boxArray(), mfab.DistributionMap(), nc,
                          mfab.nGrowVect());
      amrex::MultiFab::Copy(old, mfab, 0, 0, nc, mfab.nGrowVect());
      const auto e = amrex::IntVect::TheDimensionVector(d);
      const auto a = amrex::IntVect::TheDimensionVector((d + 1) % 3);
      const auto b = amrex::IntVect::TheDimensionVector((d + 2) % 3);
      for (amrex::MFIter mfi(mfab); mfi.isValid(); ++mfi) {
        const auto F = mfab.array(mfi);
        const auto P = old.const_array(mfi);
        const auto L = flag.const_array(mfi);
        amrex::ParallelFor(
            mfi.validbox(), nc,
            [=] AMREX_GPU_DEVICE(int i, int j, int k, int n) noexcept {
              const amrex::IntVect I(i, j, k);
              if (L(I) == 0 && L(I - e) == 0)
                F(I, n) += (P(I + a, n) + P(I - a, n) + P(I + b, n) +
                            P(I - b, n) - 4 * P(I, n)) /
                           24;
            });
      }
      synchronize(); // before `old` goes out of scope
    });
  }
}

bool keep_local_edge_E() {
  return hofv_refinement() && ghext->num_levels() > 1;
}

extern "C" void AsterX_RestrictFluxes(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;

  static const std::vector<int> restrict_groups = {
      CCTK_GroupIndex("AsterX::flux_x"), CCTK_GroupIndex("AsterX::flux_y"),
      CCTK_GroupIndex("AsterX::flux_z")};

  // The first seven components (D, S_i, tau, DYe, DEnt) enter AsterX_RHS. The B
  // fluxes after them are read by flux-CT only and are left as they are.
  if (fluxes_are_face_averages())
    FluxesToFaceAverages(restrict_groups, 7);
  RestrictFromAlignedChildren(cctkGH, restrict_groups);
  // The restriction only rewrites the coarse valid regions. At
  // hydro_correction_order > 2 or with use_ho_fv (calc_FV_flux reads
  // laplace_perp), the flux-difference stencil in AsterX_RHS reads one face
  // beyond each box's interior, so refresh the same-level ghost copies from
  // the (now restricted) neighbouring interiors; otherwise a cell next to an
  // interprocess boundary sees a restricted flux on one side and the stale
  // unrestricted coarse flux on the other. At 2nd order no ghost face is read.
  if (use_ho_fv || hydro_correction_order > 2)
    FillGhostsFromNeighbours(cctkGH, restrict_groups);
  if (use_resistive) { // AsterX_Resistive_RestrictFluxes
    static const std::vector<int> resistive_groups = {
        CCTK_GroupIndex("AsterX::Eflux_x"), CCTK_GroupIndex("AsterX::Eflux_y"),
        CCTK_GroupIndex("AsterX::Eflux_z")};
    if (fluxes_are_face_averages())
      FluxesToFaceAverages(resistive_groups, -1);
    RestrictFromAlignedChildren(cctkGH, resistive_groups);
    if (use_ho_fv || hydro_correction_order > 2)
      FillGhostsFromNeighbours(cctkGH, resistive_groups);
    // Evolved charge (a14-e): the Q and GLM fluxes, and Jflux, which carries the
    // GLM face value psi_E-hat to the Ediag split here.
    if (CCTK_EQUALS(resistive_charge_mode, "evolved")) {
      const std::vector<int> evolved_groups = {
          CCTK_GroupIndex("AsterX::Qflux_x"),    CCTK_GroupIndex("AsterX::Qflux_y"),
          CCTK_GroupIndex("AsterX::Qflux_z"),    CCTK_GroupIndex("AsterX::PsiEflux_x"),
          CCTK_GroupIndex("AsterX::PsiEflux_y"), CCTK_GroupIndex("AsterX::PsiEflux_z"),
          CCTK_GroupIndex("AsterX::Jflux_x"),    CCTK_GroupIndex("AsterX::Jflux_y"),
          CCTK_GroupIndex("AsterX::Jflux_z")};
      // Not Jflux: built from cell averages (Q) or holding psi_E-hat.
      if (fluxes_are_face_averages())
        FluxesToFaceAverages(
            {evolved_groups.begin(), evolved_groups.begin() + 6}, -1);
      RestrictFromAlignedChildren(cctkGH, evolved_groups);
      if (use_ho_fv || hydro_correction_order > 2)
        FillGhostsFromNeighbours(cctkGH, evolved_groups);
    }
  }
}

extern "C" void AsterX_CheckHOFVParams(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;
  if (CCTK_MyProc(nullptr) != 0)
    return;
  // Resistive runs choose the edge EMF without use_uct (resistive_params.cxx).
  if (!use_resistive && !use_uct) {
    CCTK_VWARN(CCTK_WARN_ALERT,
               "AsterX::use_ho_fv = yes with AsterX::use_uct = no: default "
               "Flux-CT uses a 2nd-order midpoint average of face fluxes and "
               "degrades MHD convergence to 2nd order. Set "
               "AsterX::use_uct = \"yes\" (Upwind-CT) for 4th-order MHD.");
    if (use_subcycling) {
      CCTK_VWARN(CCTK_WARN_ALERT,
                 "AsterX::use_ho_fv = yes with AsterX::use_uct = no and "
                 "subcycling enabled: Flux-CT does not populate longitudinal "
                 "refinement ghosts of E; set AsterX::use_uct = \"yes\".");
    }
  }
  if (use_pplim) {
    CCTK_VWARN(CCTK_WARN_ALERT,
               "AsterX::use_ho_fv = yes with AsterX::use_pplim = yes: the "
               "positivity-preserving limiter acts on point fluxes before "
               "HOFV adds the transverse Laplacian correction, so positivity "
               "is not guaranteed.");
  }
}

// Scheduled only with restrict_fluxes, without subcycling and without
// freeze_evolution; warns if CarpetX::do_reflux is enabled (which defaults to
// yes in CarpetX). Without subcycling, AsterX_RestrictFluxes restricts fluxes
// fine-to-coarse at every stage, and CarpetX::Reflux reads fluxes that
// ODESolvers already invalidated as dependents= of cons_vector, aborting on
// iteration 1 unless CarpetX::do_reflux = no is set explicitly.
extern "C" void AsterX_CheckRedundantReflux(CCTK_ARGUMENTS) {
  // CarpetX::do_reflux and CarpetX::max_num_levels are private to the
  // driver; read them by name
  int do_reflux_type;
  const void *const do_reflux_p =
      CCTK_ParameterGet("do_reflux", "CarpetX", &do_reflux_type);
  assert(do_reflux_p);
  assert(do_reflux_type == PARAMETER_BOOLEAN);
  const CCTK_INT do_reflux = *static_cast<const CCTK_INT *>(do_reflux_p);

  int max_num_levels_type;
  const void *const max_num_levels_p =
      CCTK_ParameterGet("max_num_levels", "CarpetX", &max_num_levels_type);
  assert(max_num_levels_p);
  assert(max_num_levels_type == PARAMETER_INT);
  const CCTK_INT max_num_levels =
      *static_cast<const CCTK_INT *>(max_num_levels_p);

  if (!do_reflux || max_num_levels <= 1)
    return;
  // Every process reaches the same verdict; warn once per run
  if (CCTK_MyProc(nullptr) != 0)
    return;
  CCTK_VWARN(CCTK_WARN_ALERT,
             "AsterX::restrict_fluxes = yes and CarpetX::do_reflux = yes "
             "without subcycling: AsterX restricts fluxes fine-to-coarse at "
             "every stage, and CarpetX::Reflux reads cons_vector fluxes "
             "invalidated by ODESolvers and aborts on iteration 1. Set "
             "CarpetX::do_reflux = no explicitly in the parameter file.");
}

extern "C" void AsterX_RestrictAuxTermsForAvecPsiRHS(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;

  // Only G is restricted. The edge electric field E is not: CalcRHSofAvec_impl
  // reads it pointwise, so a restricted E would only change the Avec RHS on
  // the fine-covered coarse edges themselves, and the driver's restriction of
  // Avec overwrites those edges from the fine level anyway (in the AsterX_Sync
  // of every RK stage with CarpetX::restrict_during_sync = yes). The D_i G
  // stencil instead reaches from uncovered coarse edges next to a refinement
  // boundary onto fine-covered vertices, so restricting G does change the
  // evolved coarse state.
  static const std::vector<int> restrict_groups = {
      CCTK_GroupIndex("AsterX::G")};

  RestrictFromAlignedChildren(cctkGH, restrict_groups);
  // Same as in AsterX_RestrictFluxes: at mag_correction_order > 2, the D_i G
  // stencil in CalcRHSofAvec_impl reads one ghost vertex of G, so its ghost
  // copies must match the restricted interiors of the neighbouring boxes.
  // (Under HOFV, D_i G uses the exact 2-point edge difference.)
  if (mag_correction_order > 2 &&
      CCTK_EQUALS(vector_potential_gauge, "generalized Lorenz"))
    FillGhostsFromNeighbours(cctkGH, restrict_groups);
}

extern "C" void AsterX_SyncE(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;
  static const std::vector<int> groups = {CCTK_GroupIndex("AsterX::Ex"),
                                          CCTK_GroupIndex("AsterX::Ey"),
                                          CCTK_GroupIndex("AsterX::Ez")};

  bool uncovered = false;
  if (use_resistive) {
    assert(active_levels);
    active_levels->loop_serially([&](const auto &leveldata) {
      for (const int gi : groups) {
        const auto &gd = *leveldata.groupdata.at(gi);
        if (!gd.mfab.empty() && !gd.all_faces_have_symmetries_or_boundaries())
          uncovered = true;
      }
    });
  }

  // Under subcycling, exchange same-level and physical-boundary ghosts only so
  // UCT's stage-local longitudinal refinement ghosts are not overwritten by
  // stale/invalidated parent electric fields. Under resistive HOFV
  // when any outer face has boundary = "none", do the same so SyncGroupsByDirI
  // neither poisons periodic faces nor leaves valid_outer false over the
  // longitudinal edge ghosts already computed by CalcEdgeEMF.
  // With refinement the full sync would replace the fourth-order edge field that
  // the EMF routine computed in coarse-fine ghosts by a first-order fill from
  // the coarse level, which the line-average conversion in AsterX_RHS reads.
  // Keep the local values, as under subcycling: each level computes its own
  // edge field from its own fourth-order ghosts.
  if (use_subcycling || uncovered || keep_local_edge_E()) {
    SyncGroupsByDirIGhostOnly(cctkGH, groups.size(), groups.data(), nullptr);
    assert(active_levels);
    for (const int gi : groups) {
      active_levels->loop_serially([&](auto &restrict leveldata) {
        auto &restrict groupdata = *leveldata.groupdata.at(gi);
        assert(!groupdata.mfab.empty());
        for (int vi = 0; vi < groupdata.numvars; ++vi) {
          groupdata.valid.at(0).at(vi).set_ghosts(true, []() {
            return "AsterX_SyncE: Mark ghost zones as valid";
          });
          if (groupdata.all_faces_have_symmetries_or_boundaries() || uncovered)
            groupdata.valid.at(0).at(vi).set_outer(true, []() {
              return "AsterX_SyncE: Mark outer boundaries as valid";
            });
        }
      });
    }
  } else {
    // The local EMF writes all locations. Force the full driver sync even in presync-only mode.
    if (use_resistive)
      active_levels->loop_serially([&](auto &leveldata) {
        for (const int gi : groups)
          for (auto &valid : leveldata.groupdata.at(gi)->valid.at(0))
            valid.set_ghosts(false, []() { return "AsterX_SyncE: Request driver ghost exchange"; });
      });
    SyncGroupsByDirI(cctkGH, groups.size(), groups.data(), nullptr);
  }
}

extern "C" void AsterX_ProlongatedBstag(CCTK_ARGUMENTS) {
  static const std::vector<int> groups = {CCTK_GroupIndex("AsterX::dBx_stag"),
                                          CCTK_GroupIndex("AsterX::dBy_stag"),
                                          CCTK_GroupIndex("AsterX::dBz_stag")};

  SyncGroupsByDirIProlongateOnly(cctkGH, groups.size(), groups.data(), nullptr);
}

extern "C" void AsterX_CommdBstag(CCTK_ARGUMENTS) {
  static const std::vector<int> groups = {CCTK_GroupIndex("AsterX::dBx_stag"),
                                          CCTK_GroupIndex("AsterX::dBy_stag"),
                                          CCTK_GroupIndex("AsterX::dBz_stag")};

  SyncGroupsByDirIGhostOnly(cctkGH, groups.size(), groups.data(), nullptr);
}

extern "C" void AsterX_CommdB(CCTK_ARGUMENTS) {
  static const std::vector<int> groups = {CCTK_GroupIndex("AsterX::dB")};

  SyncGroupsByDirIGhostOnly(cctkGH, groups.size(), groups.data(), nullptr);
}

extern "C" void AsterX_CommConsCA(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;
  if (!use_ho_fv)
    return;
  static const std::vector<int> groups = {CCTK_GroupIndex("AsterX::cons_vector")};

  SyncGroupsByDirIGhostOnly(cctkGH, groups.size(), groups.data(), nullptr);
}

} // namespace AsterX

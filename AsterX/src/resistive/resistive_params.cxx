// Resistive parameter checks, mesh bounds and the CFL report.
// Every refusal stops with CCTK_VERROR and its exact tag;
// floating-point fields print with %.17g.

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>
#include <cctk_Schedule.h>

#include <AMReX_MultiFab.H>
#include <AMReX_Reduce.H>
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cassert>
#include <cstring>

#include <driver.hxx>
#include <schedule.hxx>

// Compile check: every resistive header must build in a host translation unit.
#include "resistive_c2p.hxx"
#include "resistive_charge.hxx"
#include "resistive_edge_emf.hxx"
#include "resistive_em.hxx"
#include "resistive_fd.hxx"
#include "resistive_flux.hxx"
#include "resistive_implicit.hxx"
#include "resistive_ohm.hxx"
#include "resistive_recon1d.hxx"
#include "resistive_rhs.hxx"
#include "resistive_sources.hxx"
#include "resistive_types.hxx"

namespace AsterX {
using Resistive::smat;

namespace {

const void *ext_par_ptr(const char *name, const char *thorn) {
  int type;
  const void *ptr = CCTK_ParameterGet(name, thorn, &type);
  if (!ptr)
    CCTK_VERROR("cannot read parameter %s::%s", thorn, name);
  return ptr;
}
CCTK_INT ext_int(const char *name, const char *thorn) {
  return *static_cast<const CCTK_INT *>(ext_par_ptr(name, thorn));
}
bool ext_bool(const char *name, const char *thorn) {
  int type;
  const void *ptr = CCTK_ParameterGet(name, thorn, &type);
  if (!ptr || type != PARAMETER_BOOLEAN)
    CCTK_VERROR("cannot read boolean parameter %s::%s", thorn, name);
  return *static_cast<const CCTK_INT *>(ptr) != 0;
}
const char *ext_keyword(const char *name, const char *thorn) {
  return *static_cast<const char *const *>(ext_par_ptr(name, thorn));
}

// Second-order runs take the upwind-CT edge EMF with these reconstructions (schedule.ccl).
bool upwind_ct_2nd() {
  DECLARE_CCTK_PARAMETERS;
  return !use_ho_fv && (CCTK_EQUALS(reconstruction_method, "Godunov") ||
                        CCTK_EQUALS(reconstruction_method, "minmod") ||
                        CCTK_EQUALS(reconstruction_method, "monocentral"));
}

// Startup value of use_deriv_shock_detector, for RESISTIVE-REFUSE-STEER-SHOCK.
int startup_shock_detector = -1;

// upwind_edges() at startup, when the schedule took or left out AsterX_Resistive_CalcEdgeEMF.
// A run that started with flux-CT keeps it, and its magnetic fluxes, if reconstruction_method
// is steered.
bool startup_upwind_edges = false;

// Refusals on parameters. Startup and runtime (steerable parameters) share them.
void check_refusals(const bool startup) {
  DECLARE_CCTK_PARAMETERS;

  const CCTK_INT max_levels = ext_int("max_num_levels", "CarpetX");
  if (use_subcycling && max_levels > 1)
    CCTK_VERROR("RESISTIVE-REFUSE-SUBCYCLE-AMR: use_resistive with "
                "Driver::use_subcycling and CarpetX::max_num_levels = %d > 1 "
                "(IMEX-SUBCYC-DENSE-001)",
                int(max_levels));
  if (!use_subcycling && max_levels > 1 && ext_bool("do_reflux", "CarpetX"))
    CCTK_VERROR("RESISTIVE-REFUSE-AMR-REFLUX: CarpetX::do_reflux = yes with "
                "CarpetX::max_num_levels = %d > 1 and Driver::use_subcycling = no "
                "aborts in CarpetX::Reflux on invalidated cons_vector fluxes; "
                "set CarpetX::do_reflux = no explicitly (AsterX::restrict_fluxes = yes "
                "provides conservative coarse-fine coupling)",
                int(max_levels));
  if (max_levels > 1 && !restrict_fluxes)
    CCTK_VERROR("RESISTIVE-REFUSE-AMR-NO-RESTRICT-FLUXES: AsterX::restrict_fluxes = no "
                "with CarpetX::max_num_levels = %d > 1 breaks coarse-fine conservation "
                "(dEvec has no flux registers); set "
                "AsterX::restrict_fluxes = yes",
                int(max_levels));
  if (startup && max_levels > 1 && !ext_bool("restrict_during_sync", "CarpetX") &&
      CCTK_MyProc(nullptr) == 0)
    CCTK_VWARN(CCTK_WARN_ALERT,
               "RESISTIVE-WARN-AMR-NO-RESTRICT-SYNC: CarpetX::restrict_during_sync = no "
               "with CarpetX::max_num_levels = %d > 1 skips inter-stage restriction of "
               "Avec and degrades magnetic and charge residuals across coarse-fine faces; "
               "set CarpetX::restrict_during_sync = yes for production AMR runs",
               int(max_levels));
  const char *method = ext_keyword("method", "ODESolvers");
  if (!CCTK_EQUALS(method, "IMEX32L") && !CCTK_EQUALS(method, "IMEX42L") &&
      !CCTK_EQUALS(method, "ARK436L2SA"))
    CCTK_VERROR("RESISTIVE-REFUSE-INTEGRATOR: ODESolvers::method = \"%s\"; "
                "use_resistive needs IMEX32L, IMEX42L or ARK436L2SA",
                method);
  // "light" replaces ODESolvers_PostStep on the stage base by a group that syncs the
  // AsterX state only; the state of an evolved spacetime would stay invalid.
  if (CCTK_EQUALS(ext_keyword("imex_stage_base_poststep", "ODESolvers"), "light") &&
      CCTK_IsThornActive("Z4cow"))
    CCTK_VERROR("RESISTIVE-REFUSE-LIGHT-Z4COW: ODESolvers::imex_stage_base_poststep = "
                "\"light\" with an evolved spacetime (Z4cow): nothing syncs the "
                "Z4cow variables on the stage base; use \"full\"");
  // Stage count, weights and the explicit-first-stage fact come from ODESolvers (gpu4 K003).
  if (!CCTK_IsFunctionAliased("ODESolvers_IMEXNumStages") ||
      !CCTK_IsFunctionAliased("ODESolvers_IMEXFirstStageExplicit") ||
      !CCTK_IsFunctionAliased("ODESolvers_IMEXImplicitWeight") ||
      !CCTK_IsFunctionAliased("ODESolvers_IMEXImplicitDiagonal"))
    CCTK_VERROR("RESISTIVE-REFUSE-INTEGRATOR: the ODESolvers tableau-fact functions "
                "(ODESolvers_IMEX*) are not provided");
  if (!std::isfinite(conductivity_sigma))
    CCTK_VERROR("RESISTIVE-REFUSE-SIGMA-NONFINITE: conductivity_sigma = %.17g",
                double(conductivity_sigma));
  if (startup && conductivity_sigma > 1e8)
    CCTK_VWARN(CCTK_WARN_ALERT,
               "RESISTIVE-WARN-SIGMA-LARGE: conductivity_sigma = %.17g > 1e8",
               double(conductivity_sigma));
  if (CCTK_EQUALS(evolution_eos, "IdealGas") && !(gl_gamma > 1 && gl_gamma <= 2))
    CCTK_VERROR("RESISTIVE-REFUSE-GAMMA: IdealGas gl_gamma = %.17g outside (1, 2]",
                double(gl_gamma));
  if (interpolate_failed_c2p)
    CCTK_VERROR("RESISTIVE-REFUSE-INTERP-FAILED-C2P: interpolate_failed_c2p = yes");
  if (CCTK_EQUALS(c2p_prime, "Entropy") || CCTK_EQUALS(c2p_second, "Entropy") ||
      use_entropy_fix)
    CCTK_VERROR("RESISTIVE-REFUSE-ENTROPY: c2p_prime = \"%s\", c2p_second = "
                "\"%s\", use_entropy_fix = %d",
                c2p_prime, c2p_second, int(use_entropy_fix));
  if (loworder_flux)
    CCTK_VERROR("RESISTIVE-REFUSE-LOWORDER-FLUX: loworder_flux = yes");
  // The second-order edge EMF reconstructs on a 4x4 cell block (reconstruct_1d_2nd).
  if (upwind_ct_2nd()) {
    const CCTK_INT gs = ext_int("ghost_size", "CarpetX");
    const CCTK_INT g =
        gs >= 0 ? gs
                : std::min({ext_int("ghost_size_x", "CarpetX"),
                            ext_int("ghost_size_y", "CarpetX"),
                            ext_int("ghost_size_z", "CarpetX")});
    if (g < 2)
      CCTK_VERROR("RESISTIVE-REFUSE-UPWIND-CT-2ND-GHOSTS: %d ghost zones; the upwind-CT "
                  "edge EMF of second-order resistive runs needs at least 2",
                  int(g));
  }
  if (use_ho_fv && CCTK_EQUALS(reconstruction_method, "eppm"))
    CCTK_VERROR("RESISTIVE-REFUSE-RECON-EPPM-HOFV: reconstruction_method = "
                "\"eppm\" with use_ho_fv");
  if (use_ho_fv) {
    const CCTK_INT gs = ext_int("ghost_size", "CarpetX");
    const CCTK_INT g =
        gs >= 0 ? gs
                : std::min({ext_int("ghost_size_x", "CarpetX"),
                            ext_int("ghost_size_y", "CarpetX"),
                            ext_int("ghost_size_z", "CarpetX")});
    if (g < 3)
      CCTK_VERROR("RESISTIVE-REFUSE-GHOSTS: %d ghost zones; use_ho_fv needs 3",
                  int(g));
  }
  if (excise) {
    const CCTK_REAL wlim_bh = std::sqrt(CCTK_REAL(1) + vwlim_BH * vwlim_BH);
    const CCTK_REAL vlim_bh = vwlim_BH > 0 ? vwlim_BH / wlim_bh : CCTK_REAL(0);
    if (!std::isfinite(rho_BH) || !std::isfinite(eps_BH) || !std::isfinite(vwlim_BH) ||
        rho_BH <= 0 || eps_BH < 0 || vwlim_BH < 0 || rho_BH >= 1e90 || eps_BH >= 1e90 ||
        vwlim_BH > 1e6 || !std::isfinite(wlim_bh) || !(vlim_bh * vlim_bh < CCTK_REAL(1)))
      CCTK_VERROR("RESISTIVE-REFUSE-EXCISE-PARAMS: AsterX::excise = yes requires "
                  "Con2PrimFactory::rho_BH in (0, 1e90), eps_BH in [0, 1e90), and "
                  "vwlim_BH in [0, 1e6] (got rho_BH=%.17g, eps_BH=%.17g, vwlim_BH=%.17g)",
                  double(rho_BH), double(eps_BH), double(vwlim_BH));
  }
  if (startup && use_resistive && (sigma_max < 1e100 || inv_beta_max < 1e100))
    CCTK_VWARN(CCTK_WARN_ALERT,
               "RESISTIVE-WARN-C2P-CEILINGS: Con2PrimFactory::sigma_max = %.17g, "
               "Con2PrimFactory::inv_beta_max = %.17g do nothing in the resistive path "
               "(the fixed-E recovery runs with the ceilings off); use "
               "AsterX::resistive_sigma_max and AsterX::resistive_inv_beta_max",
               double(sigma_max), double(inv_beta_max));
}

} // namespace

bool Resistive::upwind_edges() { return startup_upwind_edges; }

// RESISTIVE-REFUSE-EOS, at CCTK_WRAGH before EOSX_Setup_EOSID opens a table.
extern "C" void AsterX_CheckResistiveEOS(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;
  if (!CCTK_EQUALS(evolution_eos, "IdealGas"))
    CCTK_VERROR("RESISTIVE-REFUSE-EOS: evolution_eos = \"%s\"; version 1 closes "
                "on IdealGas (C20)",
                evolution_eos);
}

// RESISTIVE-REFUSE-EMPTY-RANK, at CCTK_BASEGRID. Counts the boxes of all levels that exist, not
// only the active ones. In a new run that is the coarsest level alone.
extern "C" void AsterX_CheckResistiveRankBoxes(CCTK_ARGUMENTS) {
  long long mine = 0, all = 0;
  for (const auto &patchdata : CarpetX::ghext->patchdata)
    for (const auto &leveldata : patchdata.leveldata) {
      mine += leveldata.fab->local_size();
      all += leveldata.fab->size();
    }
  if (mine == 0)
    CCTK_VERROR("RESISTIVE-REFUSE-EMPTY-RANK: no grid box is allocated to MPI process %d "
                "(processes: %d, grid boxes: %lld); use at most as many processes as there are boxes",
                CCTK_MyProc(cctkGH), CCTK_nProcs(cctkGH), all);
}

extern "C" void AsterX_CheckResistiveParams(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;

  if (!use_resistive)
    return;
  if (!CCTK_EQUALS(evolution_eos, "IdealGas"))
    CCTK_VERROR("RESISTIVE-REFUSE-EOS: evolution_eos = \"%s\"", evolution_eos);
  check_refusals(true);
  startup_shock_detector = use_deriv_shock_detector;
  startup_upwind_edges = use_ho_fv || upwind_ct_2nd();

  if (CCTK_EQUALS(flux_type, "LxF"))
    CCTK_INFO("flux_type = \"LxF\" is ignored: resistive fluxes use the "
              "light-cone HLLE solver (a11)");
  if (use_ho_fv)
    CCTK_INFO("RESISTIVE-HOFV active: every interior edge takes the upwind-CT EMF (Cheong eq. "
              "85) because use_ho_fv = yes; point values and one-sided conversions in the "
              "physical ghosts, pointwise source quadrature, fourth-order metric "
              "interpolation. The metric stays at 2nd order in the Lorenz gauge (CalcFstag) and in "
              "AsterX_CheckPrims, and where the 4-point 3-metric is not positive definite, "
              "as next to a puncture");
  if (use_ho_fv && local_spatial_order != 4)
    CCTK_VINFO("use_ho_fv with local_spatial_order = %d: resistive HOFV uses "
               "fourth-order shift derivatives",
               int(local_spatial_order));
  if (upwind_ct_2nd())
    CCTK_VINFO("RESISTIVE-UPWIND-CT-2ND active recon=%s: every interior edge takes the "
               "upwind-CT EMF (Cheong eq. 85, second-order quarter states) in place of "
               "flux-CT",
               reconstruction_method);
  else if (!use_ho_fv)
    CCTK_VINFO("RESISTIVE-FLUX-CT recon=%s: every edge keeps the flux-CT EMF; the upwind-CT "
               "EMF at second order needs Godunov, minmod or monocentral (AsterX::use_uct has "
               "no effect in resistive runs)",
               reconstruction_method);
  if (!(resistive_sigma_max < 1e100) && !(resistive_inv_beta_max < 1e100))
    CCTK_INFO("RESISTIVE-NOTE-CAPS-OFF: resistive_sigma_max and resistive_inv_beta_max are off. A "
              "run with a nearly empty, strongly magnetized region (black-hole accretion, jet, "
              "magnetosphere) needs AsterX::resistive_sigma_max = 100 and "
              "AsterX::resistive_inv_beta_max = 1000: see section \"Caps\" of "
              "README-resistive.md");
}

// Re-asserts the steerable refusals and refuses a mid-run flip of
// use_deriv_shock_detector.
extern "C" void AsterX_CheckResistiveRuntimeParams(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;
  check_refusals(false);
  if (startup_shock_detector < 0)
    startup_shock_detector = use_deriv_shock_detector;
  if (use_ho_fv && shock_pv_fallback &&
      int(use_deriv_shock_detector) != startup_shock_detector)
    CCTK_VERROR("RESISTIVE-REFUSE-STEER-SHOCK: use_deriv_shock_detector steered "
                "from %d to %d at iteration %d",
                startup_shock_detector, int(use_deriv_shock_detector),
                int(cctkGH->cctk_iteration));
}

// dt sum_k (|beta^k| + alpha sqrt(gamma^kk)) / dx^k per level, MPI_MAX, reported and never
// refused: once at CCTK_POSTSTEP (end of Initialise) and at every later CCTK_POSTREGRID.
extern "C" void AsterX_Resistive_CheckMeshBounds(CCTK_ARGUMENTS) {
  static bool did_startup_check = false;
  const cFunctionData *const fd = CCTK_ScheduleQueryCurrentFunction(cctkGH);
  const bool regrid = fd && fd->where && std::strstr(fd->where, "POSTREGRID");
  if (regrid != did_startup_check)
    return;
  did_startup_check = true;

  const CCTK_REAL dt = cctkGH->cctk_delta_time / cctkGH->cctk_timefac;
  const int gi_alp = CCTK_GroupIndex("ADMBaseX::lapse");
  const int gi_beta = CCTK_GroupIndex("ADMBaseX::shift");
  const int gi_g = CCTK_GroupIndex("ADMBaseX::metric");
  assert(CarpetX::active_levels);
  // A named level type, not auto: nvcc refuses a device lambda inside a generic lambda.
  using LevelData = CarpetX::GHExt::PatchData::LevelData;
  CarpetX::active_levels->loop_serially([&](LevelData &leveldata) {
    const amrex::MultiFab &mf_alp = *leveldata.groupdata.at(gi_alp)->mfab.at(0);
    const amrex::MultiFab &mf_beta = *leveldata.groupdata.at(gi_beta)->mfab.at(0);
    const amrex::MultiFab &mf_g = *leveldata.groupdata.at(gi_g)->mfab.at(0);
    const auto dx = CarpetX::ghext->patchdata.at(leveldata.patch)
                        .amrcore->Geom(leveldata.level)
                        .CellSizeArray();
    amrex::ReduceOps<amrex::ReduceOpMax> op;
    amrex::ReduceData<CCTK_REAL> data(op);
    using Tuple = typename decltype(data)::Type;
    for (amrex::MFIter mfi(mf_alp); mfi.isValid(); ++mfi) {
      const auto a = mf_alp.const_array(mfi);
      const auto b = mf_beta.const_array(mfi);
      const auto g = mf_g.const_array(mfi);
      op.eval(mfi.validbox(), data,
              [=] AMREX_GPU_DEVICE(int i, int j, int k) -> Tuple {
                const smat<CCTK_REAL, 3> glo{g(i, j, k, 0), g(i, j, k, 1), g(i, j, k, 2),
                                             g(i, j, k, 3), g(i, j, k, 4), g(i, j, k, 5)};
                const smat<CCTK_REAL, 3> gup = Arith::calc_inv(glo, Arith::calc_det(glo));
                CCTK_REAL c = 0;
                for (int d = 0; d < 3; ++d)
                  c += (std::fabs(b(i, j, k, d)) + a(i, j, k, 0) * std::sqrt(gup(d, d))) / dx[d];
                return {dt * c};
              });
    }
    CCTK_REAL cfl = amrex::get<0>(data.value(op));
    MPI_Allreduce(MPI_IN_PLACE, &cfl, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    CCTK_VINFO("RESISTIVE-CFL max=%.17g level=%d", double(cfl), int(leveldata.level));
  });
}

} // namespace AsterX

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
#include <limits>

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
#include "resistive_projection.hxx"
#include "resistive_recon1d.hxx"
#include "resistive_sources.hxx"
#include "resistive_speed_switch.hxx"
#include "resistive_types.hxx"

namespace AsterX {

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

// Startup value of use_deriv_shock_detector, for RESISTIVE-REFUSE-STEER-SHOCK.
int startup_shock_detector = -1;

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
                "(dEvec, Qcons, and psi_E have no flux registers); set "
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
  // Evolved charge with ARK436L2SA: its GLM bound is in the table of
  // AsterX_Resistive_CheckMeshBounds (gpu4 phase D2), so it is no longer refused here.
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
  if (!use_ho_fv && use_uct)
    CCTK_VERROR("RESISTIVE-REFUSE-UCT-2ND: use_uct = yes without use_ho_fv");
  if (use_ho_fv && !use_uct)
    CCTK_VERROR("RESISTIVE-REFUSE-HOFV-NO-UCT: use_ho_fv = yes needs use_uct = yes");
  if (loworder_flux)
    CCTK_VERROR("RESISTIVE-REFUSE-LOWORDER-FLUX: loworder_flux = yes");
  // The second-order edge EMF reconstructs on a 4x4 cell block (reconstruct_1d_2nd).
  if (!use_ho_fv && resistive_upwind_ct_2nd) {
    if (!CCTK_EQUALS(reconstruction_method, "Godunov") &&
        !CCTK_EQUALS(reconstruction_method, "minmod") &&
        !CCTK_EQUALS(reconstruction_method, "monocentral"))
      CCTK_VERROR("RESISTIVE-REFUSE-UPWIND-CT-2ND-RECON: resistive_upwind_ct_2nd = yes with "
                  "reconstruction_method = \"%s\"; it needs Godunov, minmod or monocentral",
                  reconstruction_method);
    const CCTK_INT gs = ext_int("ghost_size", "CarpetX");
    const CCTK_INT g =
        gs >= 0 ? gs
                : std::min({ext_int("ghost_size_x", "CarpetX"),
                            ext_int("ghost_size_y", "CarpetX"),
                            ext_int("ghost_size_z", "CarpetX")});
    if (g < 2)
      CCTK_VERROR("RESISTIVE-REFUSE-UPWIND-CT-2ND-GHOSTS: %d ghost zones; "
                  "resistive_upwind_ct_2nd needs at least 2",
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
  if (resistive_speed_switch_p <= 0)
    CCTK_VERROR("RESISTIVE-REFUSE-SPEEDSWITCH p: resistive_speed_switch_p = "
                "%.17g must be > 0",
                double(resistive_speed_switch_p));
  if (resistive_speed_switch_pi0 <= 0)
    CCTK_VERROR("RESISTIVE-REFUSE-SPEEDSWITCH pi0: resistive_speed_switch_pi0 = "
                "%.17g must be > 0",
                double(resistive_speed_switch_pi0));
  // The magnetization cap of the end-of-step repair.
  const bool cap_on = resistive_sigma_max < 1e100 || resistive_inv_beta_max < 1e100;
  if (cap_on) {
    if (use_ho_fv)
      CCTK_VERROR("RESISTIVE-REFUSE-CAP-HOFV: resistive_sigma_max = %.17g, "
                  "resistive_inv_beta_max = %.17g with use_ho_fv = yes (the HOFV carry "
                  "of the repair is untested with the cap)",
                  double(resistive_sigma_max), double(resistive_inv_beta_max));
    // Both keywords schedule the repair kernel at the end of the step (schedule.ccl,
    // AsterX_Resistive_EndOfStepRepair AT CCTK_EVOL); any other value is refused.
    if (!CCTK_EQUALS(resistive_repair_mode, "final") &&
        !CCTK_EQUALS(resistive_repair_mode, "all"))
      CCTK_VERROR("RESISTIVE-REFUSE-CAP-REPAIR-MODE: resistive_repair_mode = \"%s\" does "
                  "not run the repair at the end of the step; the cap needs it",
                  resistive_repair_mode);
  }
  if (resistive_repair_tau_clamp && !CCTK_EQUALS(resistive_repair_mode, "final"))
    CCTK_VERROR("RESISTIVE-REFUSE-TAU-CLAMP-MODE: resistive_repair_tau_clamp = yes with "
                "resistive_repair_mode = \"%s\": a failed cell is reset after the last "
                "stage, before the clamp runs; use \"final\"",
                resistive_repair_mode);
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

// RESISTIVE-REFUSE-EOS, at CCTK_WRAGH before EOSX_Setup_EOSID opens a table.
extern "C" void AsterX_CheckResistiveEOS(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;
  if (!CCTK_EQUALS(evolution_eos, "IdealGas"))
    CCTK_VERROR("RESISTIVE-REFUSE-EOS: evolution_eos = \"%s\"; version 1 closes "
                "on IdealGas (C20)",
                evolution_eos);
}

// Checks of metric_interp_order and hofv_source_quadrature at non-default values,
// whether or not use_resistive is set.
extern "C" void AsterX_CheckGpu4Params(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;

  // gpu4 E1/E2: metric_interp_order = 4 is implemented in the source terms (E1: S3 in
  // source.cxx and source_body.inc, S7, S12 in rhs.cxx) and at the cell-centre, face and
  // edge metric call sites of the HOFV path (E2: prim2con, con2prim, flux face metric and
  // floors, rhs, computeBfromA, edge EMF, resistive cell_metric callers). The Lorenz-gauge
  // metric (CalcFstag, ledger K006) and the initial-data check (AsterX_CheckPrims) stay
  // 2nd order, so it is accepted with a warning.
  if (metric_interp_order == 4)
    CCTK_VWARN(CCTK_WARN_ALERT,
               "RESISTIVE-WARN-METRIC-PARTIAL: metric_interp_order = 4 leaves two "
               "metric interpolations at 2nd order: the Lorenz-gauge metric in "
               "CalcFstag (ledger K006) and the initial-data check AsterX_CheckPrims. "
               "It also drops to 2nd order where the 4-point 3-metric is not positive "
               "definite, as next to a puncture");
  // "pointwise" has two parts: S6 (gpu4 E1: the hydro source quadrature in source.cxx,
  // pointwise source density then laplace_3d/24) and S19 (gpu4 D2: the HOFV evolved-charge
  // GLM source in rhs.cxx). Both are HOFV cell-average corrections, so use_ho_fv is required.
  if (!CCTK_EQUALS(hofv_source_quadrature, "product") && !use_ho_fv)
    CCTK_VPARAMWARN("hofv_source_quadrature = \"%s\" requires use_ho_fv = yes "
                    "(it is the HOFV cell-average quadrature of the source terms)",
                    hofv_source_quadrature);
}

extern "C" void AsterX_CheckResistiveParams(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;

  if (!use_resistive)
    return;
  if (!CCTK_EQUALS(evolution_eos, "IdealGas"))
    CCTK_VERROR("RESISTIVE-REFUSE-EOS: evolution_eos = \"%s\"", evolution_eos);
  check_refusals(true);
  startup_shock_detector = use_deriv_shock_detector;

  if (CCTK_EQUALS(flux_type, "LxF"))
    CCTK_INFO("flux_type = \"LxF\" is ignored: resistive fluxes use the "
              "light-cone HLLE solver (a11)");
  if (use_ho_fv && local_spatial_order != 4)
    CCTK_VINFO("use_ho_fv with local_spatial_order = %d: resistive HOFV uses "
               "fourth-order shift derivatives",
               int(local_spatial_order));
  if (resistive_upwind_ct_2nd) {
    if (!use_ho_fv)
      CCTK_VINFO("RESISTIVE-UPWIND-CT-2ND active recon=%s: every interior edge takes the "
                 "upwind-CT EMF (Cheong eq. 85, second-order quarter states) in place of "
                 "flux-CT",
                 reconstruction_method);
    else
      CCTK_VWARN(CCTK_WARN_ALERT,
                 "RESISTIVE-WARN-UPWIND-CT-2ND-INACTIVE: resistive_upwind_ct_2nd = yes has "
                 "no effect with use_ho_fv = yes, which already takes the upwind-CT EMF");
  }
  if (resistive_repair_tau_clamp)
    CCTK_INFO("RESISTIVE-TAU-CLAMP active: a dense cell that fails the end-of-step "
              "admissibility test gets the smallest admissible tau before the reset");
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

// dt sum_k (|beta^k| + alpha sqrt(gamma^kk)) / dx^k per level,
// MPI_MAX, reported and never refused. For the evolved charge, refuse
// max[alpha (K + kappa_E) dt] above 2.50 (IMEX32L), 2.75 (IMEX42L) or 4.20 (ARK436L2SA),
// warn above 1.70, 1.95 or 3.40 (ARK436L2SA by the same procedure, gpu4 D2). Runs the
// full check once at CCTK_POSTSTEP (end of Initialise) and at every later CCTK_POSTREGRID;
// when resistive_charge_mode = "evolved", also logs per-step max and min of
// alpha (K + kappa_E) dt on every subsequent CCTK_POSTSTEP (observe only).
extern "C" void AsterX_Resistive_CheckMeshBounds(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;
  static bool did_startup_check = false;
  const cFunctionData *const fd = CCTK_ScheduleQueryCurrentFunction(cctkGH);
  const bool regrid = fd && fd->where && std::strstr(fd->where, "POSTREGRID");
  const bool evolved = CCTK_EQUALS(resistive_charge_mode, "evolved");
  const bool do_full_check = (regrid == did_startup_check);
  const bool step_monitor = (!regrid && did_startup_check && evolved);
  if (!do_full_check && !step_monitor)
    return;
  if (do_full_check)
    did_startup_check = true;

  const CCTK_REAL dt = cctkGH->cctk_delta_time / cctkGH->cctk_timefac;
  const int gi_alp = CCTK_GroupIndex("ADMBaseX::lapse");
  const int gi_beta = CCTK_GroupIndex("ADMBaseX::shift");
  const int gi_g = CCTK_GroupIndex("ADMBaseX::metric");
  const int gi_k = CCTK_GroupIndex("ADMBaseX::curv");
  const int gi_mask = CCTK_GroupIndex("AsterMasks::aster_mask_vc");
  // GLM bound table (D34, D35): refusal and warning thresholds per tableau. The bound is a
  // stability fact of the tableau that ODESolvers does not export, so it stays keyed on the
  // method name; an unlisted method is refused rather than given a neighbour's bound.
  const char *const tab = ext_keyword("method", "ODESolvers");
  CCTK_REAL glm_refuse = 0, glm_warn = 0;
  if (CCTK_EQUALS(tab, "IMEX42L")) {
    glm_refuse = 2.75;
    glm_warn = 1.95;
  } else if (CCTK_EQUALS(tab, "IMEX32L")) {
    glm_refuse = 2.50;
    glm_warn = 1.70;
  } else if (CCTK_EQUALS(tab, "ARK436L2SA")) {
    // gpu4 D2, D34/D35 procedure (.scratch/gpu4/runs/d2/glm_bound.py): the explicit
    // stability polynomial R(z) = 1 + z + z^2/2 + z^3/6 + z^4/24 + c5 z^5 + c6 z^6
    // (c5 = 0.0074074, c6 = 0.0008) has the negative-real endpoint 4.234498; the flat
    // first-order Godunov GLM boundary at sum C_k = 0.40 is 4.234498 - 0.80 = 3.434498.
    // Both floored to a multiple of 0.05, as 2.50/2.75 and 1.70/1.95 are.
    glm_refuse = 4.20;
    glm_warn = 3.40;
  } else if (evolved) {
    CCTK_VERROR("RESISTIVE-REFUSE-GLM-TABLE: no GLM bound for ODESolvers::method = \"%s\"", tab);
  }
  const CCTK_REAL kappa = resistive_glm_kappa;
  const bool do_excise = excise;
  const bool do_use_mask = use_mask;
  const CCTK_REAL alp_cut = alp_thresh;
  const CCTK_REAL big = std::numeric_limits<CCTK_REAL>::max();
  assert(CarpetX::active_levels);
  // A named level type, not auto: nvcc refuses a device lambda inside a generic lambda.
  using LevelData = CarpetX::GHExt::PatchData::LevelData;
  CarpetX::active_levels->loop_serially([&](LevelData &leveldata) {
    const amrex::MultiFab &mf_alp = *leveldata.groupdata.at(gi_alp)->mfab.at(0);
    const amrex::MultiFab &mf_beta = *leveldata.groupdata.at(gi_beta)->mfab.at(0);
    const amrex::MultiFab &mf_g = *leveldata.groupdata.at(gi_g)->mfab.at(0);
    const amrex::MultiFab &mf_k = *leveldata.groupdata.at(gi_k)->mfab.at(0);
    const bool has_mask =
        do_excise && do_use_mask && gi_mask >= 0 &&
        !leveldata.groupdata.at(gi_mask)->mfab.empty();
    const amrex::MultiFab *const mf_mask =
        has_mask ? leveldata.groupdata.at(gi_mask)->mfab.at(0).get() : nullptr;
    const auto dx = CarpetX::ghext->patchdata.at(leveldata.patch)
                        .amrcore->Geom(leveldata.level)
                        .CellSizeArray();
    amrex::ReduceOps<amrex::ReduceOpMax, amrex::ReduceOpMax, amrex::ReduceOpMin> op;
    amrex::ReduceData<CCTK_REAL, CCTK_REAL, CCTK_REAL> data(op);
    using Tuple = typename decltype(data)::Type;
    for (amrex::MFIter mfi(mf_alp); mfi.isValid(); ++mfi) {
      const auto a = mf_alp.const_array(mfi);
      const auto b = mf_beta.const_array(mfi);
      const auto g = mf_g.const_array(mfi);
      const auto K = mf_k.const_array(mfi);
      const auto mask = has_mask ? mf_mask->const_array(mfi)
                                 : amrex::Array4<const CCTK_REAL>{};
      op.eval(mfi.validbox(), data,
              [=] AMREX_GPU_DEVICE(int i, int j, int k) -> Tuple {
                const CCTK_REAL gxx = g(i, j, k, 0), gxy = g(i, j, k, 1),
                                gxz = g(i, j, k, 2), gyy = g(i, j, k, 3),
                                gyz = g(i, j, k, 4), gzz = g(i, j, k, 5);
                const CCTK_REAL det = gxx * (gyy * gzz - gyz * gyz) -
                                      gxy * (gxy * gzz - gyz * gxz) +
                                      gxz * (gxy * gyz - gyy * gxz);
                // gamma^ij in the component order xx xy xz yy yz zz.
                const CCTK_REAL gup[6] = {(gyy * gzz - gyz * gyz) / det,
                                          (gxz * gyz - gxy * gzz) / det,
                                          (gxy * gyz - gyy * gxz) / det,
                                          (gxx * gzz - gxz * gxz) / det,
                                          (gxy * gxz - gxx * gyz) / det,
                                          (gxx * gyy - gxy * gxy) / det};
                CCTK_REAL c = 0;
                for (int d = 0; d < 3; ++d)
                  c += (std::fabs(b(i, j, k, d)) +
                        a(i, j, k, 0) * std::sqrt(gup[d == 0 ? 0 : d == 1 ? 3 : 5])) /
                       dx[d];
                const bool excised_v =
                    do_excise && ((has_mask && mask(i, j, k, 0) != CCTK_REAL(1)) ||
                                  a(i, j, k, 0) < alp_cut);
                if (excised_v)
                  return {dt * c, -big, big};
                CCTK_REAL trK = 0;
                for (int n = 0; n < 6; ++n)
                  trK += (n == 0 || n == 3 || n == 5 ? 1 : 2) * gup[n] * K(i, j, k, n);
                const CCTK_REAL glm = a(i, j, k, 0) * (trK + kappa) * dt;
                return {dt * c, glm, glm};
              });
    }
    const auto red = data.value(op);
    const CCTK_REAL local[3] = {amrex::get<0>(red), amrex::get<1>(red),
                                -amrex::get<2>(red)};
    CCTK_REAL global[3] = {0, 0, 0};
    MPI_Allreduce(local, global, 3, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    CCTK_REAL glm_max = global[1];
    CCTK_REAL glm_min = -global[2];
    if (glm_max < glm_min) {
      glm_max = 0;
      glm_min = 0;
    }
    if (do_full_check) {
      CCTK_VINFO("RESISTIVE-CFL max=%.17g level=%d", double(global[0]),
                 int(leveldata.level));
    }
    if (evolved) {
      CCTK_VINFO("RESISTIVE-GLM-BOUND it=%d level=%d max=%.17g min=%.17g",
                 int(cctkGH->cctk_iteration), int(leveldata.level),
                 double(glm_max), double(glm_min));
    }
    if (do_full_check && evolved) {
      if (glm_max > glm_refuse)
        CCTK_VERROR("RESISTIVE-REFUSE-GLM-BOUND: %s max[alpha (K + kappa_E) dt] = "
                    "%.17g > %.2f at level %d",
                    tab, double(glm_max), double(glm_refuse),
                    int(leveldata.level));
      if (glm_max > glm_warn)
        CCTK_VWARN(CCTK_WARN_ALERT,
                   "RESISTIVE-WARN-GLM-BOUND: %s max[alpha (K + kappa_E) dt] = "
                   "%.17g > %.2f at level %d",
                   tab, double(glm_max), double(glm_warn),
                   int(leveldata.level));
    }
  });
}

} // namespace AsterX

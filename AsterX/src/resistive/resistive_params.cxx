// Checks of a resistive run: parameters, one grid box per process, and the CFL report.

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>
#include <cctk_Schedule.h>

#include <driver.hxx>
#include <mat.hxx>
#include <schedule.hxx>

#include <AMReX_MultiFab.H>
#include <AMReX_ParReduce.H>
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>

#include "resistive_c2p.hxx"
#include "resistive_rhs.hxx"

namespace AsterX {

namespace {

// A parameter that its thorn does not share.
template <typename T> T external(const char *thorn, const char *name) {
  int type;
  const void *const ptr = CCTK_ParameterGet(name, thorn, &type);
  if (!ptr)
    CCTK_VERROR("cannot read parameter %s::%s", thorn, name);
  return *static_cast<const T *>(ptr);
}

int fewest_ghost_zones() {
  const int all = external<CCTK_INT>("CarpetX", "ghost_size");
  if (all >= 0)
    return all;
  return std::min({external<CCTK_INT>("CarpetX", "ghost_size_x"),
                   external<CCTK_INT>("CarpetX", "ghost_size_y"),
                   external<CCTK_INT>("CarpetX", "ghost_size_z")});
}

std::string str(const double x) {
  char buf[40];
  std::snprintf(buf, sizeof buf, "%.17g", x);
  return buf;
}

enum class action { refuse, warn, note };
struct rule {
  action what;
  bool applies;
  std::string text; // starts with the tag
};

// upwind_edges() at the start, when the schedule took or left out AsterX_Resistive_CalcEdgeEMF. A
// run that started with flux-CT keeps it, and its magnetic fluxes, if reconstruction_method is
// steered.
bool upwind_edges_at_start = false;

} // namespace

bool Resistive::upwind_edges() { return upwind_edges_at_start; }

// Runs at the start, before EOSX opens a table, and again in every step, because some of the
// parameters are steerable. Warnings and notes are printed at the start.
extern "C" void AsterX_CheckResistiveParams(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;
  using std::to_string;
  static bool at_start = true;
  static const bool shock_detector_at_start = use_deriv_shock_detector;

  const std::string method = external<const char *>("ODESolvers", "method");
  const std::string recon = reconstruction_method;
  const std::string light = external<const char *>("ODESolvers", "imex_stage_base_poststep");
  const int max_levels = external<CCTK_INT>("CarpetX", "max_num_levels");
  const bool amr = max_levels > 1;
  const std::string levels = "CarpetX::max_num_levels = " + to_string(max_levels) + " > 1";
  const int ghosts = fewest_ghost_zones();
  // The edge EMF of second-order runs (schedule.ccl).
  const bool upwind_ct_2nd =
      !use_ho_fv && Resistive::half_width(Resistive::recon_method(reconstruction_method)) <= 2;
  if (at_start)
    upwind_edges_at_start = use_ho_fv || upwind_ct_2nd;
  const bool bh_state_ok = rho_BH > 0 && rho_BH < 1e90 && eps_BH >= 0 && eps_BH < 1e90 &&
                           vwlim_BH >= 0 && vwlim_BH <= 1e6;
  const CCTK_REAL drift_vw = Resistive::excised_drift_limit(resistive_excised_drift_vw, vw_lim);

  const rule rules[] = {
      {action::refuse, !CCTK_EQUALS(evolution_eos, "IdealGas"),
       "RESISTIVE-REFUSE-EOS: evolution_eos = " + std::string(evolution_eos) +
           "; resistive runs need IdealGas"},
      {action::refuse, !(gl_gamma > 1 && gl_gamma <= 2),
       "RESISTIVE-REFUSE-GAMMA: gl_gamma = " + str(gl_gamma) + " outside (1, 2]"},
      {action::refuse, method != "IMEX32L" && method != "IMEX42L" && method != "ARK436L2SA",
       "RESISTIVE-REFUSE-INTEGRATOR: ODESolvers::method = " + method +
           "; resistive runs need IMEX32L, IMEX42L or ARK436L2SA"},
      // "light" syncs the state of AsterX alone on the stage base.
      {action::refuse, light == "light" && CCTK_IsThornActive("Z4cow"),
       "RESISTIVE-REFUSE-LIGHT-Z4COW: ODESolvers::imex_stage_base_poststep = light leaves the "
       "Z4cow variables of the stage base without a sync; use full"},
      {action::refuse, !std::isfinite(conductivity_sigma),
       "RESISTIVE-REFUSE-SIGMA-NONFINITE: conductivity_sigma = " + str(conductivity_sigma)},
      {action::refuse, amr && use_subcycling,
       "RESISTIVE-REFUSE-SUBCYCLE-AMR: Driver::use_subcycling = yes with " + levels},
      {action::refuse, amr && external<CCTK_INT>("CarpetX", "do_reflux"),
       "RESISTIVE-REFUSE-AMR-REFLUX: CarpetX::do_reflux = yes with " + levels +
           " reads fluxes that ODESolvers has invalidated; set CarpetX::do_reflux = no "
           "(AsterX::restrict_fluxes = yes couples the levels conservatively)"},
      {action::refuse, amr && !restrict_fluxes,
       "RESISTIVE-REFUSE-AMR-NO-RESTRICT-FLUXES: AsterX::restrict_fluxes = no with " + levels +
           " breaks conservation between levels; set AsterX::restrict_fluxes = yes"},
      {action::refuse, interpolate_failed_c2p != 0,
       "RESISTIVE-REFUSE-INTERP-FAILED-C2P: interpolate_failed_c2p = yes"},
      {action::refuse,
       CCTK_EQUALS(c2p_prime, "Entropy") || CCTK_EQUALS(c2p_second, "Entropy") ||
           use_entropy_fix,
       "RESISTIVE-REFUSE-ENTROPY: c2p_prime or c2p_second = Entropy, or use_entropy_fix = yes"},
      {action::refuse, loworder_flux != 0, "RESISTIVE-REFUSE-LOWORDER-FLUX: loworder_flux = yes"},
      {action::refuse, upwind_ct_2nd && ghosts < 2,
       "RESISTIVE-REFUSE-UPWIND-CT-2ND-GHOSTS: " + to_string(ghosts) +
           " ghost zones; the upwind-CT edge EMF of second-order resistive runs needs 2"},
      {action::refuse, use_ho_fv && ghosts < 3,
       "RESISTIVE-REFUSE-GHOSTS: " + to_string(ghosts) + " ghost zones; use_ho_fv needs 3"},
      {action::refuse, use_ho_fv && recon == "eppm",
       "RESISTIVE-REFUSE-RECON-EPPM-HOFV: reconstruction_method = eppm with use_ho_fv = yes"},
      {action::refuse, excise && !bh_state_ok,
       "RESISTIVE-REFUSE-EXCISE-PARAMS: AsterX::excise = yes needs Con2PrimFactory::rho_BH in "
       "(0, 1e90), eps_BH in [0, 1e90) and vwlim_BH in [0, 1e6] (got rho_BH=" +
           str(rho_BH) + ", eps_BH=" + str(eps_BH) + ", vwlim_BH=" + str(vwlim_BH) + ")"},
      {action::refuse,
       use_ho_fv && shock_pv_fallback && use_deriv_shock_detector != shock_detector_at_start,
       "RESISTIVE-REFUSE-STEER-SHOCK: use_deriv_shock_detector changed during the run"},

      {action::warn, amr && !external<CCTK_INT>("CarpetX", "restrict_during_sync"),
       "RESISTIVE-WARN-AMR-NO-RESTRICT-SYNC: CarpetX::restrict_during_sync = no with " + levels +
           " skips the restriction of Avec between stages and degrades div B and the charge at "
           "refinement boundaries"},
      {action::warn, conductivity_sigma > 1e8,
       "RESISTIVE-WARN-SIGMA-LARGE: conductivity_sigma = " + str(conductivity_sigma) + " > 1e8"},
      {action::warn, sigma_max < 1e100 || inv_beta_max < 1e100,
       "RESISTIVE-WARN-C2P-CEILINGS: Con2PrimFactory::sigma_max and inv_beta_max do nothing in a "
       "resistive run; use AsterX::resistive_sigma_max and AsterX::resistive_inv_beta_max"},

      {action::note, use_ho_fv != 0,
       "RESISTIVE-HOFV active: every interior edge takes the upwind-CT EMF (Cheong eq. 85) "
       "because use_ho_fv = yes; fourth-order metric interpolation, except in the Lorenz gauge "
       "and where the interpolated 3-metric is not positive definite"},
      {action::note, upwind_ct_2nd,
       "RESISTIVE-UPWIND-CT-2ND active recon=" + recon +
           ": every interior edge takes the upwind-CT EMF (Cheong eq. 85)"},
      {action::note, !use_ho_fv && !upwind_ct_2nd,
       "RESISTIVE-FLUX-CT recon=" + recon +
           ": every edge keeps the flux-CT EMF; upwind CT at second order needs Godunov, minmod "
           "or monocentral (AsterX::use_uct has no effect in resistive runs)"},
      {action::note, excise && drift_vw > 0,
       "RESISTIVE-EXCISED-DRIFT: excised cells move with E x B / B^2, W v at most " + str(drift_vw) +
           "; Con2PrimFactory::vwlim_BH (" + str(vwlim_BH) +
           ") is used only with AsterX::resistive_excised_drift_vw = 0"},
      {action::note, CCTK_EQUALS(flux_type, "LxF") != 0,
       "flux_type = LxF is ignored: resistive fluxes use the light-cone HLLE solver"},
      {action::note, !(resistive_sigma_max < 1e100) && !(resistive_inv_beta_max < 1e100),
       "RESISTIVE-NOTE-CAPS-OFF: resistive_sigma_max and resistive_inv_beta_max are off. A run "
       "with a nearly empty, strongly magnetized region (black-hole accretion, jet, "
       "magnetosphere) needs AsterX::resistive_sigma_max = 100 and "
       "AsterX::resistive_inv_beta_max = 1000: see section \"Caps\" of README-resistive.md"}};

  const bool print = at_start && CCTK_MyProc(nullptr) == 0;
  for (const rule &r : rules) {
    if (!r.applies)
      continue;
    if (r.what == action::refuse)
      CCTK_ERROR(r.text.c_str());
    if (r.what == action::warn && print)
      CCTK_WARN(CCTK_WARN_ALERT, r.text.c_str());
    if (r.what == action::note && print)
      CCTK_INFO(r.text.c_str());
  }
  at_start = false;
}

// Counts the boxes of all levels that exist, not only the active ones. In a new run that is the
// coarsest level alone.
extern "C" void AsterX_CheckResistiveRankBoxes(CCTK_ARGUMENTS) {
  long long mine = 0, all = 0;
  for (const auto &patchdata : CarpetX::ghext->patchdata)
    for (const auto &leveldata : patchdata.leveldata) {
      mine += leveldata.fab->local_size();
      all += leveldata.fab->size();
    }
  if (mine == 0)
    CCTK_VERROR("RESISTIVE-REFUSE-EMPTY-RANK: no grid box is allocated to MPI process %d "
                "(processes: %d, grid boxes: %lld); use at most as many processes as there are "
                "boxes",
                CCTK_MyProc(cctkGH), CCTK_nProcs(cctkGH), all);
}

// dt sum_k (|beta^k| + alpha sqrt(gamma^kk)) / dx^k per level, reported and never refused: once
// at the end of the initialisation and after every regrid during the run.
extern "C" void AsterX_Resistive_CheckMeshBounds(CCTK_ARGUMENTS) {
  static bool initialised = false;
  const char *const where = CCTK_ScheduleQueryCurrentFunction(cctkGH)->where;
  const bool regrid = std::strstr(where, "POSTREGRID");
  if (regrid != initialised)
    return;
  initialised = true;

  const CCTK_REAL dt = cctkGH->cctk_delta_time / cctkGH->cctk_timefac;
  const int gi_alp = CCTK_GroupIndex("ADMBaseX::lapse");
  const int gi_beta = CCTK_GroupIndex("ADMBaseX::shift");
  const int gi_g = CCTK_GroupIndex("ADMBaseX::metric");
  // A named level type, not auto: nvcc refuses a device lambda inside a generic lambda.
  using LevelData = CarpetX::GHExt::PatchData::LevelData;
  CarpetX::active_levels->loop_serially([&](LevelData &leveldata) {
    const amrex::MultiFab &lapse = *leveldata.groupdata.at(gi_alp)->mfab.at(0);
    const auto alp = lapse.const_arrays();
    const auto beta = leveldata.groupdata.at(gi_beta)->mfab.at(0)->const_arrays();
    const auto g = leveldata.groupdata.at(gi_g)->mfab.at(0)->const_arrays();
    const auto dx = CarpetX::ghext->patchdata.at(leveldata.patch)
                        .amrcore->Geom(leveldata.level)
                        .CellSizeArray();
    double cfl = amrex::ParReduce(
        amrex::TypeList<amrex::ReduceOpMax>{}, amrex::TypeList<CCTK_REAL>{}, lapse,
        amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE(int box, int i, int j, int k) -> amrex::GpuTuple<CCTK_REAL> {
          Arith::smat<CCTK_REAL, 3> glo;
          for (int c = 0; c < 6; ++c)
            glo.elts[c] = g[box](i, j, k, c);
          const Arith::smat<CCTK_REAL, 3> gup = Arith::calc_inv(glo, Arith::calc_det(glo));
          CCTK_REAL rate = 0;
          for (int d = 0; d < 3; ++d)
            rate += (std::fabs(beta[box](i, j, k, d)) +
                     alp[box](i, j, k) * std::sqrt(gup(d, d))) /
                    dx[d];
          return {dt * rate};
        });
    MPI_Allreduce(MPI_IN_PLACE, &cfl, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    CCTK_VINFO("RESISTIVE-CFL max=%.17g level=%d", cfl, int(leveldata.level));
  });
}

} // namespace AsterX

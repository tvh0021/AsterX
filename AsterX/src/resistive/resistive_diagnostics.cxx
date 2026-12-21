// Analysis-bin routines: the (b8) diagnostic E and
// QJoule with the stage assertion and the output projection.
// Recovery-time sigma refusal is AsterX_CheckResistiveRuntimeParams's.

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <loop_device.hxx>

#include <AMReX_Arena.H>
#include <AMReX_Gpu.H>
#include <mpi.h>

#include <limits>

#include "resistive_c2p.hxx"
#include "resistive_grid.hxx"
#include "resistive_ohm.hxx"
#include "resistive_projection.hxx"
#include "setup_eos.hxx"

namespace AsterX {
using namespace Loop;
using namespace Resistive;

namespace {
// The output projection (row 281) is defined for a tableau whose first stage is an implicit
// solve. A tableau with an explicit first stage (IMEX42L, ARK436L2SA) copies the stored
// values instead: the property is read from ODESolvers, not tested by method name.
bool first_stage_explicit() { return ODESolvers_IMEXFirstStageExplicit() != 0; }

enum proj_slot : int { j_nfail, j_zmin, j_zmax, j_active, j_n };
CCTK_REAL *proj_acc() {
  static CCTK_REAL *const a = [] {
    auto *p = static_cast<CCTK_REAL *>(
        amrex::The_Managed_Arena()->alloc(j_n * sizeof(CCTK_REAL)));
    p[j_nfail] = p[j_active] = 0;
    p[j_zmin] = std::numeric_limits<CCTK_REAL>::infinity();
    p[j_zmax] = -std::numeric_limits<CCTK_REAL>::infinity();
    return p;
  }();
  return a;
}
} // namespace

// (b8): E_diag = -v x B + r + W^2 (r.v) v with r = Jbar/(sigma W), and
// QJoule = alpha [Jbar^2 + W^2 (Jbar.v)^2]/(sigma W). Ediag = Evec bit for bit and QJoule = 0
// at iteration 0, sigma = 0, frozen evolution, or before the first stage of a step. Also the
// stage assertion: after the last stage of a step the stage index is nstages, the stage
// count of the ODESolvers tableau (3 IMEX32L, 4 IMEX42L, 6 ARK436L2SA; the first call
// after a start or recovery has no step behind it, so it only records the iteration).
extern "C" void AsterX_Resistive_Diagnostics(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_Diagnostics;
  DECLARE_CCTK_PARAMETERS;
  static int first_it = cctk_iteration;
  const int nstages = ODESolvers_IMEXNumStages();
  if (cctk_iteration > first_it && !freeze_evolution && *resistive_imex_stage != nstages)
    CCTK_VERROR("RESISTIVE-STAGE-MISMATCH: resistive_imex_stage = %d, expected %d at iteration %d",
                int(*resistive_imex_stage), nstages, int(cctk_iteration));
  const CCTK_REAL sigma = conductivity(conductivity_sigma);
  const bool copy = cctk_iteration == 0 || sigma == 0 || freeze_evolution ||
                    *resistive_imex_stage == 0;
  const vec<GF3D2<const CCTK_REAL>, 3> gf_beta{betax, betay, betaz};
  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const int mio = metric_interp_order; // gpu4 E2 (S3)
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        if (copy) {
          Ediagx(p.I) = Evecx(p.I);
          Ediagy(p.I) = Evecy(p.I);
          Ediagz(p.I) = Evecz(p.I);
          QJoule(p.I) = 0;
          return;
        }
        const metric3 m = cell_metric(alp, gf_beta, gf_g, p, mio);
        const vec<CCTK_REAL, 3> v{velx(p.I), vely(p.I), velz(p.I)};
        const vec<CCTK_REAL, 3> B{Bvecx(p.I), Bvecy(p.I), Bvecz(p.I)};
        const vec<CCTK_REAL, 3> J{Jbar_condx(p.I), Jbar_condy(p.I), Jbar_condz(p.I)};
        const CCTK_REAL W = w_lorentz(p.I);
        const vec<CCTK_REAL, 3> r = J / (sigma * W);
        const CCTK_REAL rv = dot3(m, r, v), Jv = dot3(m, J, v);
        const vec<CCTK_REAL, 3> E =
            CCTK_REAL(-1) * cross_up(m, v, B) + r + (W * W * rv) * v;
        Ediagx(p.I) = E(0);
        Ediagy(p.I) = E(1);
        Ediagz(p.I) = E(2);
        QJoule(p.I) = m.alp * (dot3(m, J, J) + W * W * Jv * Jv) / (sigma * W);
      });
}

// vel_proj, Evec_proj, prims_proj from project_output_point; stored values
// are copied bit for bit at iteration 0, sigma = 0, frozen evolution, an explicit first
// stage (IMEX42L, ARK436L2SA), before the first stage, and in atmosphere or non-closed cells. Diagnostic only: nothing is fed back.
extern "C" void AsterX_Resistive_OutputProjection(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_OutputProjection;
  DECLARE_CCTK_PARAMETERS;
  amrex::Gpu::streamSynchronize();
  const CCTK_REAL sigma = conductivity(conductivity_sigma);
  const bool copy_all = cctk_iteration == 0 || sigma == 0 || freeze_evolution ||
                        first_stage_explicit() || *resistive_imex_stage == 0;
  CCTK_REAL *const a = proj_acc();
  if (!copy_all)
    a[j_active] = 1;
  const CCTK_REAL dt = CCTK_DELTA_TIME;
  const imp_params ip{resistive_imp_tol, int(resistive_imp_max_iter),
                      bool(resistive_stiffness_continuation)};
  const auto *const eos_1p = EOSX::global_eos_1p_poly;
  const auto *const eos_3p = EOSX::global_eos_3p_ig;
  const vec<GF3D2<const CCTK_REAL>, 3> gf_beta{betax, betay, betaz};
  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const int mio = metric_interp_order; // gpu4 E2 (S3)
  const vec<GF3D2<const CCTK_REAL>, 5> gf_U =
      use_ho_fv ? vec<GF3D2<const CCTK_REAL>, 5>{dens_pv, tau_pv, momx_pv, momy_pv, momz_pv}
                : vec<GF3D2<const CCTK_REAL>, 5>{dens, tau, momx, momy, momz};
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const metric3 m = cell_metric(alp, gf_beta, gf_g, p, mio);
        const CCTK_REAL s = m.sqrtg;
        const vec<CCTK_REAL, 3> v{velx(p.I), vely(p.I), velz(p.I)};
        const vec<CCTK_REAL, 3> B{Bvecx(p.I), Bvecy(p.I), Bvecz(p.I)};
        const vec<CCTK_REAL, 3> E{Evecx(p.I), Evecy(p.I), Evecz(p.I)};
        const prim_vars stored(rho(p.I), eps(p.I), Ye(p.I), press(p.I), temperature(p.I),
                               entropy(p.I), v, w_lorentz(p.I), B);
        projection_result r{v, E, rho(p.I), eps(p.I), press(p.I), w_lorentz(p.I)};
        const atmosphere atmo = graded_atmosphere(
            eos_1p, eos_3p, sqrt(p.x * p.x + p.y * p.y + p.z * p.z), r_atmo, rho_abs_min,
            n_rho_atmo, thermal_eos_atmo, use_press_atmo, p_atmo, n_press_atmo, t_atmo,
            n_temp_atmo, Ye_atmo, atmo_tol);
        const CCTK_REAL D = gf_U(0)(p.I);
        if (!copy_all && D > s * atmo.rho_cut &&
            int(resistive_c2p_outcome(p.I)) == 0) {
          const CCTK_REAL z = m.alp * sigma * dt;
          atomics::Min(a + j_zmin, z);
          atomics::Max(a + j_zmax, z);
          atmosphere atmo_solve = atmo; // floors are tests only
          atmo_solve.temp_atmo = eos_3p->rgtemp.min;
          r = project_output_point(
              m, D / s, (gf_U(1)(p.I) + D) / s,
              vec<CCTK_REAL, 3>{gf_U(2)(p.I) / s, gf_U(3)(p.I) / s, gf_U(4)(p.I) / s}, B, E, stored,
              vec<CCTK_REAL, 3>{Jbar_condx(p.I), Jbar_condy(p.I), Jbar_condz(p.I)}, sigma,
              dt, ip, c2p_tol, max_iter, atmo_solve, *eos_3p);
          if (r.fallback_increment)
            atomics::Add(a + j_nfail, CCTK_REAL(r.fallback_increment));
        }
        velx_proj(p.I) = r.vel_proj(0);
        vely_proj(p.I) = r.vel_proj(1);
        velz_proj(p.I) = r.vel_proj(2);
        Evecx_proj(p.I) = r.Evec_proj(0);
        Evecy_proj(p.I) = r.Evec_proj(1);
        Evecz_proj(p.I) = r.Evec_proj(2);
        rho_proj(p.I) = r.rho;
        eps_proj(p.I) = r.eps;
        press_proj(p.I) = r.press;
        w_lorentz_proj(p.I) = r.w_lorentz;
      });
}

// Global part of the output projection: resistive_proj_nfail (zero when nothing was projected), the
// RESISTIVE-PROJ log line, and RESISTIVE-WARN-PROJ-WEAKLY-STIFF once, on the first active
// IMEX32L step, when the MPI-global z_min = min(alpha sigma dt) < 1. The projection proceeds.
extern "C" void AsterX_Resistive_ProjectionReport(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_ProjectionReport;
  amrex::Gpu::streamSynchronize();
  CCTK_REAL *const a = proj_acc();
  CCTK_REAL cnt[2] = {a[j_nfail], a[j_active]}, cnt_g[2];
  CCTK_REAL ext[2] = {a[j_zmin], -a[j_zmax]}, ext_g[2]; // z_max rides the MIN reduction
  a[j_nfail] = a[j_active] = 0;
  a[j_zmin] = std::numeric_limits<CCTK_REAL>::infinity();
  a[j_zmax] = -std::numeric_limits<CCTK_REAL>::infinity();
  MPI_Allreduce(cnt, cnt_g, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(ext, ext_g, 2, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
  *resistive_proj_nfail = CCTK_INT(cnt_g[0]);
  if (cnt_g[0] > 0)
    CCTK_VINFO("RESISTIVE-PROJ it=%d n_fallback=%d", int(cctk_iteration), int(cnt_g[0]));
  static int n_active = 0; // the warning is for the first active step only
  if (cnt_g[1] > 0 && n_active++ == 0 && ext_g[0] < 1 && CCTK_MyProc(cctkGH) == 0)
    CCTK_VWARN(CCTK_WARN_ALERT, "RESISTIVE-WARN-PROJ-WEAKLY-STIFF it=%d z_min=%.17g z_max=%.17g",
               int(cctk_iteration), double(ext_g[0]), double(-ext_g[1]));
}

} // namespace AsterX

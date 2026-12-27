// Tau clamp: the smallest rise of tau that makes the totals
// of a failed dense cell admissible, ahead of the end-of-step repair (resistive_repair.cxx).
// AsterX_Resistive_TauClamp runs once per step, after ODESolvers and before
// AsterX_Resistive_EndOfStepRepair. It finds
// the dense cells whose recovery the repair is about to fail (same tests, same seed) and
// changes only their stored tau. The repair kernel itself is unchanged: it recovers such a
// cell again from the new totals, writes its primitives and applies the magnetization cap as
// for any recovered cell. A cell the clamp does not close is left as it was and takes the
// usual reset. The log line counts the evolved cells; the cells under a finer level, whose
// data come from that level, are printed apart.

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <loop_device.hxx>

#include <AMReX_Arena.H>
#include <AMReX_Gpu.H>
#include <mpi.h>

#include <cmath>
#include <limits>

#include "../hofv_options.hxx"
#include "covered_cells.hxx"
#include "resistive_c2p.hxx"
#include "resistive_grid.hxx"
#include "setup_eos.hxx"

namespace AsterX {
using namespace Loop;
using namespace Resistive;

namespace {

// Accumulators (process-local, device-visible); the report reduces and clears them.
// a_have elects one sample cell per process, held in the slots after it.
// The first three count evolved cells, the next three (_c) cells that a finer level covers.
enum clamp_slot : int {
  a_n, a_dT, a_left, a_nc, a_dTc, a_leftc, n_sums,
  a_rmax = n_sums, a_rmin,
  a_have, a_x, a_y, a_z, a_D, a_q0, a_dtau,
  n_slots
};
constexpr int n_sample = n_slots - a_have - 1;

void clear(CCTK_REAL *const a) {
  for (int i = 0; i < n_slots; ++i)
    a[i] = 0;
  a[a_rmin] = std::numeric_limits<CCTK_REAL>::max();
}

CCTK_REAL *clamp_acc() {
  static CCTK_REAL *const a = [] {
    auto *p = static_cast<CCTK_REAL *>(
        amrex::The_Managed_Arena()->alloc(n_slots * sizeof(CCTK_REAL)));
    clear(p);
    return p;
  }();
  return a;
}

// One recovery at fixed E, out of line: the kernel below calls it twice.
// pv is the seed on entry and is kept on failure; cv is not written.
template <typename EOS>
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_NOINLINE c2p_fixedE_outcome
recover_fixedE(const EOS &eos, const c2p_fixedE &c2p, const metric3 &m, cons_vars &cv,
               const vec<CCTK_REAL, 3> &E, prim_vars &pv) {
  return c2p.solve(eos, pv, cv, m, E);
}

// The admissibility test (d2) in parts, by the expressions of c2p_fixedE::solve:
// U_f, root = sqrt(D^2 + S_f^2) and u_EM; the margin is q = U_f - root.
struct admissibility {
  CCTK_REAL U_f, root, u_em;
  bool ok;
};
CCTK_HOST CCTK_DEVICE inline admissibility
admissibility_parts(const metric3 &m, const cons_vars &cv, const vec<CCTK_REAL, 3> &E,
                    const vec<CCTK_REAL, 3> &B) {
  const CCTK_REAL s = m.sqrtg;
  const vec<CCTK_REAL, 3> Sf = (cv.mom - levi_civita(s * E, s * B)) / s;
  const vec<CCTK_REAL, 3> Sf_up = mat_vec3(m.gup, Sf);
  const CCTK_REAL Sf2 = Sf_up(0) * Sf(0) + Sf_up(1) * Sf(1) + Sf_up(2) * Sf(2);
  const CCTK_REAL D = cv.dens / s;
  admissibility r;
  r.u_em = 0.5 * (dot3(m, E, E) + dot3(m, B, B));
  r.U_f = (cv.tau - s * r.u_em + cv.dens) / s;
  r.root = std::sqrt(D * D + Sf2);
  r.ok = fixedE_admissible(m, D, r.U_f, Sf);
  return r;
}

} // namespace

extern "C" void AsterX_Resistive_TauClamp(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_TauClamp;
  DECLARE_CCTK_PARAMETERS;
  amrex::Gpu::streamSynchronize();
  CCTK_REAL *const a = clamp_acc();
  const auto *const eos_1p = EOSX::global_eos_1p_poly;
  const auto *const eos_3p = EOSX::global_eos_3p_ig;
  const vec<GF3D2<const CCTK_REAL>, 3> gf_beta{betax, betay, betaz};
  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const int mio = metric_order();
  // Under HOFV the point values are changed, like the repair does, and
  // AsterX_Resistive_RepairApplyHO carries the change to the averages.
  const bool ho = use_ho_fv;
  using GFr = GF3D2<CCTK_REAL>;
  using GFc = GF3D2<const CCTK_REAL>;
  const vec<GFr, 7> U = ho ? vec<GFr, 7>{dens_pv, momx_pv, momy_pv, momz_pv, tau_pv, DYe_pv, DEnt_pv}
                           : vec<GFr, 7>{dens, momx, momy, momz, tau, DYe, DEnt};
  const vec<GFc, 3> gE = ho ? vec<GFc, 3>{dEx_pv, dEy_pv, dEz_pv} : vec<GFc, 3>{dEx, dEy, dEz};
  const std::vector<amrex::Box> cov_boxes = covered_boxes(grid);
  const amrex::Gpu::AsyncArray<amrex::Box> cov_array(cov_boxes.data(), cov_boxes.size());
  const amrex::Box *const cov = cov_array.data();
  const int ncov = int(cov_boxes.size());
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const metric3 m = cell_metric(alp, gf_beta, gf_g, p, mio);
        const CCTK_REAL s = m.sqrtg;
        CCTK_REAL mask_local =
            use_mask ? AsterUtils::calc_avg_v2c(aster_mask_vc, p) : 1.0;
        if (m.alp < alp_thresh)
          mask_local = 0.0;
        if (excise && mask_local != 1.0)
          return;
        // The selection of AsterX_Resistive_RepairCells at the end of the step.
        const CCTK_REAL r = sqrt(p.x * p.x + p.y * p.y + p.z * p.z);
        const atmosphere atmo = graded_atmosphere(
            eos_1p, eos_3p, r, r_atmo, rho_abs_min, n_rho_atmo, thermal_eos_atmo,
            use_press_atmo, p_atmo, n_press_atmo, t_atmo, n_temp_atmo, Ye_atmo, atmo_tol);
        if (U(0)(p.I) <= s * atmo.rho_cut)
          return; // vacuum, D <= 0 included: always the reset
        const int out0 = int(resistive_c2p_outcome(p.I));
        const bool atmo0 =
            out0 == int(c2p_fixedE_outcome::adjusted) && rho(p.I) <= atmo.rho_cut;
        if (!(out0 == int(c2p_fixedE_outcome::failed) || atmo0 ||
              int(resistive_step_flagged(p.I)) > 0))
          return;
        const vec<CCTK_REAL, 3> E{gE(0)(p.I) / s, gE(1)(p.I) / s, gE(2)(p.I) / s};
        const vec<CCTK_REAL, 3> B{dBx(p.I) / s, dBy(p.I) / s, dBz(p.I) / s};
        cons_vars cv{U(0)(p.I), {U(1)(p.I), U(2)(p.I), U(3)(p.I)}, U(4)(p.I),
                     U(5)(p.I),  U(6)(p.I), {dBx(p.I), dBy(p.I), dBz(p.I)}};
        vec<CCTK_REAL, 3> v{saved_velx(p.I), saved_vely(p.I), saved_velz(p.I)};
        const CCTK_REAL vsq = dot3(m, v, v);
        const CCTK_REAL zsq = vsq < 1 ? vsq / (1 - vsq) : vw_lim * vw_lim;
        if (vsq >= 1)
          v *= vw_lim / sqrt(1 + zsq) / sqrt(vsq);
        CCTK_REAL rs = saved_rho(p.I), es = saved_eps(p.I), ys = saved_Ye(p.I);
        const prim_vars seed(rs, es, ys, eos_3p->press_from_rho_eps_ye(rs, es, ys),
                             eos_3p->temp_from_rho_eps_ye(rs, es, ys),
                             eos_3p->kappa_from_rho_eps_ye(rs, es, ys), v, sqrt(1 + zsq), B);
        atmosphere atmo_solve = atmo; // floors are tests only
        atmo_solve.temp_atmo = eos_3p->rgtemp.min;
        const c2p_fixedE c2p(c2p_tol, max_iter, atmo_solve);
        prim_vars pv = seed;
        if (recover_fixedE(*eos_3p, c2p, m, cv, E, pv) != c2p_fixedE_outcome::failed)
          return;
        const admissibility ad = admissibility_parts(m, cv, E, B);
        const CCTK_REAL q0 = ad.U_f - ad.root;
        if (!std::isfinite(q0))
          return; // non-finite totals: only the reset can clear them

        if (!ad.ok) {
          // tau -> s (root + delta + u_EM) - D at fixed D, S, E, B. delta is the internal
          // energy of the atmosphere pressure, but not below 1e-12 of the energies whose
          // difference U_f is: a smaller rise is lost in the rounding of tau.
          const CCTK_REAL delta = fmax(atmo.press_atmo / (eos_3p->gamma - 1),
                                       CCTK_REAL(1e-12) * (ad.root + ad.u_em));
          const CCTK_REAL tau0 = cv.tau;
          cv.tau = tau0 + s * (ad.root + delta - ad.U_f);
          pv = seed;
          const c2p_fixedE_outcome out = recover_fixedE(*eos_3p, c2p, m, cv, E, pv);
          if (out == c2p_fixedE_outcome::closed ||
              (out == c2p_fixedE_outcome::adjusted && pv.rho > atmo.rho_cut)) {
            U(4)(p.I) = cv.tau;
            if (is_covered(cov, ncov, p.I)) {
              atomics::Add(a + a_nc, CCTK_REAL(1));
              atomics::Add(a + a_dTc, (cv.tau - tau0) * (p.dx * p.dy * p.dz));
              return;
            }
            atomics::Add(a + a_n, CCTK_REAL(1));
            atomics::Add(a + a_dT, (cv.tau - tau0) * (p.dx * p.dy * p.dz));
            atomics::Max(a + a_rmax, r);
            atomics::Min(a + a_rmin, r);
            if (atomics::Add(a + a_have, CCTK_REAL(1)) == 0) {
              a[a_x] = p.x;
              a[a_y] = p.y;
              a[a_z] = p.z;
              a[a_D] = cv.dens;
              a[a_q0] = q0;
              a[a_dtau] = cv.tau - tau0;
            }
            return;
          }
        }
        atomics::Add(a + (is_covered(cov, ncov, p.I) ? a_leftc : a_left), CCTK_REAL(1));
      });
}

// One reduction and one line per step, plus one sample cell on the steps that clamp. The
// totals run since start or recovery. cap_dT is the energy the magnetization cap added in the
// same end-of-step repair (dT + dT_reset of RESISTIVE-CAP), already reduced; it counts covered
// cells too, and so does dT_clamp_cap.
void Resistive::report_tau_clamp(const int it, const CCTK_REAL cap_dT) {
  amrex::Gpu::streamSynchronize();
  CCTK_REAL *const a = clamp_acc();
  CCTK_REAL loc[n_slots], sum[n_sums];
  for (int i = 0; i < n_slots; ++i)
    loc[i] = a[i];
  clear(a);
  MPI_Allreduce(loc, sum, n_sums, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  static double cum[n_sums] = {};
  for (int i = 0; i < n_sums; ++i)
    cum[i] += sum[i];
  // Coordinate radius of the outermost and innermost evolved cell clamped; -1 if there is none.
  double r_max = -1, r_min = -1;
  if (sum[a_n] > 0) {
    MPI_Allreduce(&loc[a_rmax], &r_max, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    MPI_Allreduce(&loc[a_rmin], &r_min, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
  }
  CCTK_VINFO("RESISTIVE-TAU-CLAMP it=%d n_clamp=%lld dT=%.17g n_left=%lld cum_clamp=%lld "
             "cum_dT=%.17g r_max=%.17g r_min=%.17g dT_clamp_cap=%.17g n_clamp_covered=%lld "
             "dT_covered=%.17g n_left_covered=%lld cum_dT_covered=%.17g",
             it, (long long)sum[a_n], double(sum[a_dT]), (long long)sum[a_left],
             (long long)cum[a_n], cum[a_dT], r_max, r_min,
             double(sum[a_dT] + sum[a_dTc] + cap_dT), (long long)sum[a_nc], double(sum[a_dTc]),
             (long long)sum[a_leftc], cum[a_dTc]);
  if (sum[a_n] > 0) {
    // The sample of the lowest rank that has one.
    int rank, src;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    const int mine = loc[a_have] > 0 ? rank : std::numeric_limits<int>::max();
    MPI_Allreduce(&mine, &src, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    double c[n_sample];
    for (int i = 0; i < n_sample; ++i)
      c[i] = loc[a_have + 1 + i];
    MPI_Bcast(c, n_sample, MPI_DOUBLE, src, MPI_COMM_WORLD);
    CCTK_VINFO("RESISTIVE-TAU-CLAMP-CELL it=%d one at (x, y, z) = (%.17g, %.17g, %.17g) "
               "D=%.17g q_before=%.17g dtau=%.17g",
               it, c[0], c[1], c[2], c[3], c[4], c[5]);
  }
}

} // namespace AsterX

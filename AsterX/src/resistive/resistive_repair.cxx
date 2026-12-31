// Repair of cells at the end of a step, after a regrid and after a restriction, and the report
// of what it changed.
//
// One schedule group (cells, carry to the averages, report, outer boundaries, Tmunu) serves the
// three places. AsterX_Resistive_SetRepairMode runs ahead of it at regrid and restriction and
// records which one it is: a routine inside a group only sees the name of the group.
//
// With use_ho_fv the cells change in their point values, and AsterX_Resistive_RepairApplyHO
// carries the change to the averages.

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>
#include <cctk_Schedule.h>

#include <driver.hxx>
#include <loop_device.hxx>

#include <AMReX_Arena.H>
#include <AMReX_Gpu.H>
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <vector>

#include "../hofv_options.hxx"
#include "covered_cells.hxx"
#include "resistive_c2p.hxx"
#include "resistive_grid.hxx"
#include "resistive_implicit.hxx"
#include "setup_eos.hxx"

namespace AsterX {
using namespace Loop;
using namespace Resistive;

namespace {

enum repair_mode : int { m_final = 0, m_regrid = 1, m_restrict = 2 };
int cur_mode = m_final;

// What the kernel counts, one array per process in device-visible memory. A ledger holds the
// number of cells and the volume integrals of the change of D, tau and S_i.
enum ledger : int { l_n, l_dD, l_dT, l_dSx, l_dSy, l_dSz, n_ledger };
enum slot : int {
  // Sums. "_cov": cells under a finer level, whose data come from that level.
  k_reset = 0,                          // reset to the atmosphere
  k_reset_cov = k_reset + n_ledger,
  k_clamp = k_reset_cov + n_ledger,     // tau raised by the clamp
  k_clamp_cov = k_clamp + n_ledger,
  k_cap = k_clamp_cov + n_ledger,       // recovered cells above the magnetization cap
  k_cap_reset = k_cap + n_ledger,       // from the atmosphere at rest to its capped state
  k_left = k_cap_reset + n_ledger,      // failed dense cells that the clamp leaves to the reset
  k_left_cov,
  k_nfail,                              // failed recoveries
  k_nlimit,                             // cells at resistive_fail_streak_limit
  k_ncount,                             // cells that this step counts for the fail streak
  k_nheld,                              // evolved cells above the cut with a held stage
  k_stage,                              // the stage counters of the last PostStep
  n_sums = k_stage + n_counters,
  // Maxima.
  k_streak = n_sums,
  k_rmax,                               // radius of the clamped evolved cells
  k_minus_rmin,
  k_streak_top,                         // the longest fail streak of a cell, below the limit too
  k_held_rmax,                          // radius of the k_nheld cells
  k_held_minus_rmin,
  n_reduced,
  // Samples: a counter, then the data of the first cell counted.
  k_clamp_cell = n_reduced,             // x, y, z, D, margin before the clamp, rise of tau
  k_streak_cell = k_clamp_cell + 7,     // x, y, z, |E|, |B|
  n_slots = k_streak_cell + 6
};

void clear(CCTK_REAL *const a) {
  std::fill(a, a + n_slots, 0);
  std::fill(a + n_sums, a + n_reduced, -std::numeric_limits<CCTK_REAL>::max());
}

CCTK_REAL *acc() {
  static CCTK_REAL *const a = [] {
    auto *const p = static_cast<CCTK_REAL *>(
        amrex::The_Managed_Arena()->alloc(n_slots * sizeof(CCTK_REAL)));
    clear(p);
    return p;
  }();
  return a;
}

// MPI reduction of the whole array. MPI calls it with the lower ranks in "in" (the operation is
// declared as not commutative), so the sample kept is the one of the lowest rank.
void combine(void *in, void *inout, int *, MPI_Datatype *) {
  const CCTK_REAL *const a = static_cast<const CCTK_REAL *>(in);
  CCTK_REAL *const b = static_cast<CCTK_REAL *>(inout);
  for (int i = 0; i < n_sums; ++i)
    b[i] += a[i];
  for (int i = n_sums; i < n_reduced; ++i)
    b[i] = std::max(a[i], b[i]);
  if (a[k_clamp_cell] > 0)
    std::copy(a + k_clamp_cell, a + k_streak_cell, b + k_clamp_cell);
  if (a[k_streak_cell] > 0)
    std::copy(a + k_streak_cell, a + n_slots, b + k_streak_cell);
}

CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
add_change(CCTK_REAL *const a, const cons_vars &before, const cons_vars &after,
           const CCTK_REAL dV) {
  atomics::Add(a + l_n, CCTK_REAL(1));
  atomics::Add(a + l_dD, (after.dens - before.dens) * dV);
  atomics::Add(a + l_dT, (after.tau - before.tau) * dV);
  for (int i = 0; i < 3; ++i)
    atomics::Add(a + l_dSx + i, (after.mom(i) - before.mom(i)) * dV);
}

template <int n>
CCTK_HOST CCTK_DEVICE inline void keep_first(CCTK_REAL *const a, const CCTK_REAL (&x)[n]) {
  if (atomics::Add(a, CCTK_REAL(1)) == 0)
    for (int i = 0; i < n; ++i)
      a[1 + i] = x[i];
}

// Totals of the primitives pv at the given E and B.
CCTK_HOST CCTK_DEVICE inline cons_vars totals(const metric3 &m, const prim_vars &pv,
                                              const vec<CCTK_REAL, 3> &E,
                                              const vec<CCTK_REAL, 3> &B) {
  const face_state U = cons_state(m, pv, em_state{E, B});
  return cons_vars(U.D, U.S_lo, U.tau, U.D * pv.Ye, U.D * pv.entropy, U.Bcons);
}

// One recovery at fixed E, out of line because the kernel calls it twice. pv is the seed on
// entry and is kept on failure; cv is not written.
template <typename EOS>
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_NOINLINE c2p_fixedE_outcome
recover_fixedE(const EOS &eos, const c2p_fixedE &c2p, const metric3 &m, cons_vars &cv,
               const vec<CCTK_REAL, 3> &E, prim_vars &pv) {
  return c2p.solve(eos, pv, cv, m, E);
}

// Tau clamp: the smallest tau that makes the totals of a dense cell admissible at fixed D, S_i,
// E and B. margin = U_f - sqrt(D^2 + S_f^2) is the quantity that has to be positive, in the
// expressions of c2p_fixedE::solve. delta is the internal energy of the atmosphere pressure,
// but not below 1e-12 of the energies whose difference U_f is: a smaller rise is lost in the
// rounding of tau. Returns tau unchanged if the totals are admissible or not finite.
template <typename EOS>
CCTK_HOST CCTK_DEVICE inline CCTK_REAL
clamped_tau(const EOS &eos, const metric3 &m, const cons_vars &cv, const vec<CCTK_REAL, 3> &E,
            const vec<CCTK_REAL, 3> &B, const CCTK_REAL press_atmo, CCTK_REAL &margin) {
  const CCTK_REAL s = m.sqrtg;
  const vec<CCTK_REAL, 3> Sf = (cv.mom - levi_civita(s * E, s * B)) / s;
  const vec<CCTK_REAL, 3> Sf_up = mat_vec3(m.gup, Sf);
  const CCTK_REAL Sf2 = Sf_up(0) * Sf(0) + Sf_up(1) * Sf(1) + Sf_up(2) * Sf(2);
  const CCTK_REAL D = cv.dens / s;
  const CCTK_REAL u_em = 0.5 * (dot3(m, E, E) + dot3(m, B, B));
  const CCTK_REAL U_f = (cv.tau - s * u_em + cv.dens) / s;
  const CCTK_REAL root = std::sqrt(D * D + Sf2);
  margin = U_f - root;
  if (!std::isfinite(margin) || fixedE_admissible(m, D, U_f, Sf))
    return cv.tau;
  const CCTK_REAL delta =
      fmax(press_atmo / (eos.gamma - 1), CCTK_REAL(1e-12) * (root + u_em));
  return cv.tau + s * (root + delta - U_f);
}

} // namespace

extern "C" void AsterX_Resistive_SetRepairMode(CCTK_ARGUMENTS) {
  const char *const where = CCTK_ScheduleQueryCurrentFunction(cctkGH)->where;
  cur_mode = strcasestr(where, "postregrid") ? m_regrid : m_restrict;
}

// A cell is repaired when the last PostStep recovery failed, when a stage solve flagged it in
// this step (end of step only), or when it lies below the atmosphere cut and the recovery was
// not closed. The recovery runs again at the stored E, which with B never changes; the floors
// are tests only. If it fails at the end of a step, the tau clamp makes the totals admissible
// and it runs once more. A cell that still fails takes the graded atmosphere.
//
// At second order the clamp is a call of its own, AsterX_Resistive_ClampCells, which changes
// tau only. Its sync restricts the clamped averages, so the repair sees a cell under a finer
// level with the averages of that level. The point values of use_ho_fv are not restricted
// (hofv_amr.cxx), and one call does both.
//
// The fail streak counts the steps in a row in which this recovery failed after the clamp, or
// in which a stage solve left a cell above the cut with an electric field that is not the
// field of the cell's velocity. Under IMEX32L that is a flag of the first stage, whose solve
// starts from the repaired state of the last step; a later stage that fails keeps the field of
// its base. Under a method with an explicit first stage (IMEX42L, ARK436L2SA) it is a flag of
// any stage that did not take the state of the solve at held pressure (implicit_stage_hold):
// such a cell has the field of its seed velocity, and the first stage of the next step feeds
// the mismatch into every stage base. A stage that took the held state counts nowhere, and
// like a failure of the last PostStep it only causes the repair. Excised cells, cells below
// the cut, which vacuum would soon bring to the limit, and cells under a finer level have no
// streak.
extern "C" void AsterX_Resistive_RepairCells(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_RepairCells;
  DECLARE_CCTK_PARAMETERS;
  amrex::Gpu::streamSynchronize();
  CCTK_REAL *const a = acc();
  const bool at_end = cur_mode == m_final;
  const bool clamp_only =
      strcasestr(CCTK_ScheduleQueryCurrentFunction(cctkGH)->where, "evol") != nullptr;
  const CCTK_REAL limit = resistive_fail_streak_limit;
  const bool explicit_stage0 =
      ODESolvers_IMEXNumStages() > 0 && ODESolvers_IMEXImplicitDiagonal(0) == 0;
  const auto *const eos_1p = EOSX::global_eos_1p_poly;
  const auto *const eos_3p = EOSX::global_eos_3p_ig;
  using GFr = GF3D2<CCTK_REAL>;
  using GFc = GF3D2<const CCTK_REAL>;
  const vec<GFc, 3> gf_beta{betax, betay, betaz};
  const smat<GFc, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const int mio = metric_order();
  const bool ho = use_ho_fv;
  const bool clamp = clamp_only || (at_end && ho);
  const vec<GFr, 7> U =
      ho ? vec<GFr, 7>{dens_pv, momx_pv, momy_pv, momz_pv, tau_pv, DYe_pv, DEnt_pv}
         : vec<GFr, 7>{dens, momx, momy, momz, tau, DYe, DEnt};
  const vec<GFc, 3> gE = ho ? vec<GFc, 3>{dEx_pv, dEy_pv, dEz_pv} : vec<GFc, 3>{dEx, dEy, dEz};
  const CCTK_REAL cap_sigma = resistive_sigma_max;
  const CCTK_REAL cap_ibeta = resistive_inv_beta_max;
  const std::vector<amrex::Box> cov_boxes = covered_boxes(grid);
  const amrex::Gpu::AsyncArray<amrex::Box> cov_array(cov_boxes.data(), cov_boxes.size());
  const amrex::Box *const cov = cov_array.data();
  const int ncov = int(cov_boxes.size());
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const int out0 = int(resistive_c2p_outcome(p.I));
        const int stages = at_end ? int(resistive_step_flagged(p.I)) : 0;
        const bool excised = excise && aster_mask_cc(p.I) != 1;
        const bool closed = out0 == int(c2p_fixedE_outcome::closed) && stages == 0;
        if (clamp_only && (excised || closed))
          return;
        // b^2 <= B^2, so most cells pass the test of the cap without a metric. The margin is
        // for the rounding of b^2.
        const CCTK_REAL B2_test = CCTK_REAL(1.01) * B_norm(p.I) * B_norm(p.I);
        const bool may_cap = at_end && !(B2_test <= cap_sigma * rho(p.I) &&
                                        B2_test <= 2 * cap_ibeta * press(p.I));
        if (!excised && closed && !may_cap) {
          U(6)(p.I) = U(0)(p.I) * entropy(p.I);
          if (at_end)
            resistive_fail_streak(p.I) = 0;
          return;
        }

        const metric3 m = cell_metric(alp, gf_beta, gf_g, p, mio);
        const CCTK_REAL s = m.sqrtg;
        const CCTK_REAL dV = p.dx * p.dy * p.dz;
        const CCTK_REAL r = sqrt(p.x * p.x + p.y * p.y + p.z * p.z);
        const atmosphere atmo = graded_atmosphere(
            eos_1p, eos_3p, r, r_atmo, rho_abs_min, n_rho_atmo, thermal_eos_atmo,
            use_press_atmo, p_atmo, n_press_atmo, t_atmo, n_temp_atmo, Ye_atmo, atmo_tol);
        const vec<CCTK_REAL, 3> E{gE(0)(p.I) / s, gE(1)(p.I) / s, gE(2)(p.I) / s};
        const vec<CCTK_REAL, 3> B{dBx(p.I) / s, dBy(p.I) / s, dBz(p.I) / s};
        const cons_vars entry{U(0)(p.I), {U(1)(p.I), U(2)(p.I), U(3)(p.I)}, U(4)(p.I),
                              U(5)(p.I),  U(6)(p.I), {dBx(p.I), dBy(p.I), dBz(p.I)}};
        const bool below = entry.dens <= s * atmo.rho_cut;
        // An adjusted recovery that published atmosphere primitives above the cut still
        // carries the old totals; the reset rebuilds them.
        const bool atmo0 =
            out0 == int(c2p_fixedE_outcome::adjusted) && rho(p.I) <= atmo.rho_cut;
        const bool need = below ? out0 != int(c2p_fixedE_outcome::closed)
                                : out0 == int(c2p_fixedE_outcome::failed) || atmo0 || stages > 0;
        if (clamp_only && (below || !need))
          return;
        const bool covered = is_covered(cov, ncov, p.I);

        // The new state of the cell: primitives pv, totals cv and outcome.
        prim_vars pv;
        cons_vars cv = entry;
        c2p_fixedE_outcome out = c2p_fixedE_outcome::adjusted;
        bool failed = false;
        bool reset = false;
        bool changed = excised || need;
        if (excised) {
          pv = bh_interior_state(*eos_3p, m, E, B, cv.mom, rho_BH, eps_BH, vwlim_BH,
                                 excised_drift_limit(resistive_excised_drift_vw, vw_lim), Ye_atmo);
          cv = totals(m, pv, E, B);
        } else if (need) {
          // Seed from saved_prims, speed capped at vw_lim as in the PostStep recovery.
          vec<CCTK_REAL, 3> v{saved_velx(p.I), saved_vely(p.I), saved_velz(p.I)};
          const CCTK_REAL vsq = dot3(m, v, v);
          const CCTK_REAL zsq = vsq < 1 ? vsq / (1 - vsq) : vw_lim * vw_lim;
          if (vsq >= 1)
            v *= vw_lim / sqrt(1 + zsq) / sqrt(vsq);
          CCTK_REAL rs = saved_rho(p.I), es = saved_eps(p.I), ys = saved_Ye(p.I);
          const prim_vars seed(rs, es, ys, eos_3p->press_from_rho_eps_ye(rs, es, ys),
                               eos_3p->temp_from_rho_eps_ye(rs, es, ys),
                               eos_3p->kappa_from_rho_eps_ye(rs, es, ys), v, sqrt(1 + zsq), B);
          pv = seed;
          if (!below) {
            atmosphere atmo_solve = atmo;
            atmo_solve.temp_atmo = eos_3p->rgtemp.min;
            const c2p_fixedE c2p(c2p_tol, max_iter, atmo_solve);
            out = recover_fixedE(*eos_3p, c2p, m, cv, E, pv);
            failed = out == c2p_fixedE_outcome::failed;
            if (failed && clamp) {
              CCTK_REAL margin;
              cons_vars raised = entry;
              raised.tau = clamped_tau(*eos_3p, m, entry, E, B, atmo.press_atmo, margin);
              c2p_fixedE_outcome again = c2p_fixedE_outcome::failed;
              if (raised.tau != entry.tau) {
                pv = seed;
                again = recover_fixedE(*eos_3p, c2p, m, raised, E, pv);
              }
              if (again == c2p_fixedE_outcome::closed ||
                  (again == c2p_fixedE_outcome::adjusted && pv.rho > atmo.rho_cut)) {
                add_change(a + (covered ? k_clamp_cov : k_clamp), entry, raised, dV);
                if (!covered) {
                  atomics::Max(a + k_rmax, r);
                  atomics::Max(a + k_minus_rmin, -r);
                  keep_first(a + k_clamp_cell,
                             {p.x, p.y, p.z, entry.dens, margin, raised.tau - entry.tau});
                }
                failed = false;
                out = again;
                cv = raised;
                U(4)(p.I) = cv.tau;
              } else if (std::isfinite(margin)) {
                atomics::Add(a + (covered ? k_left_cov : k_left), CCTK_REAL(1));
              }
            }
            if (clamp_only)
              return;
          }
          reset = below || failed ||
                  (out == c2p_fixedE_outcome::adjusted && pv.rho <= atmo.rho_cut);
          if (failed)
            atomics::Add(a + k_nfail, CCTK_REAL(1));
        } else {
          pv = prim_vars(rho(p.I), eps(p.I), Ye(p.I), press(p.I), temperature(p.I),
                         entropy(p.I), {velx(p.I), vely(p.I), velz(p.I)}, w_lorentz(p.I), B);
          out = c2p_fixedE_outcome(out0);
        }

        if (reset) {
          out = c2p_fixedE_outcome::adjusted;
          pv = prim_vars(atmo.rho_atmo, atmo.eps_atmo, atmo.ye_atmo, atmo.press_atmo,
                         atmo.temp_atmo, atmo.entropy_atmo, {0, 0, 0}, 1, B);
          atmosphere_reset_totals(*eos_3p, m, E, pv, cv);
          cv.DYe = cv.dens * pv.Ye;
          if (cv.dens != entry.dens || cv.tau != entry.tau || cv.mom(0) != entry.mom(0) ||
              cv.mom(1) != entry.mom(1) || cv.mom(2) != entry.mom(2))
            add_change(a + (covered ? k_reset_cov : k_reset), entry, cv, dV);
          // An atmosphere at rest above either ceiling takes the capped drift state.
          const CCTK_REAL B2 = dot3(m, B, B);
          if (!(B2 <= cap_sigma * atmo.rho_atmo && B2 <= 2 * cap_ibeta * atmo.press_atmo)) {
            const cons_vars rest = cv;
            capped_reset_state(*eos_3p, m, E, cap_sigma, cap_ibeta, vw_lim, atmo, pv);
            cv = totals(m, pv, E, B);
            add_change(a + k_cap_reset, rest, cv, dV);
          }
        } else if (!excised && (need || may_cap) &&
                   magnetization_cap(*eos_3p, m, cap_sigma, cap_ibeta, vw_lim, pv)) {
          const cons_vars recovered = cv;
          cv = totals(m, pv, E, B);
          add_change(a + k_cap, recovered, cv, dV);
          changed = true;
        }

        if (changed) {
          U(0)(p.I) = cv.dens;
          U(1)(p.I) = cv.mom(0);
          U(2)(p.I) = cv.mom(1);
          U(3)(p.I) = cv.mom(2);
          U(4)(p.I) = cv.tau;
          U(5)(p.I) = cv.DYe;
          CCTK_REAL Ex, Ey, Ez;
          pv.scatter(rho(p.I), eps(p.I), Ye(p.I), press(p.I), temperature(p.I), entropy(p.I),
                     velx(p.I), vely(p.I), velz(p.I), w_lorentz(p.I), Bvecx(p.I), Bvecy(p.I),
                     Bvecz(p.I), Ex, Ey, Ez);
          const CCTK_REAL W = pv.w_lor;
          const CCTK_REAL hW2 = (pv.rho * (1 + pv.eps) + pv.press) * W * W;
          zvec_x(p.I) = W * pv.vel(0);
          zvec_y(p.I) = W * pv.vel(1);
          zvec_z(p.I) = W * pv.vel(2);
          svec_x(p.I) = hW2 * pv.vel(0);
          svec_y(p.I) = hW2 * pv.vel(1);
          svec_z(p.I) = hW2 * pv.vel(2);
          saved_rho(p.I) = pv.rho;
          saved_eps(p.I) = pv.eps;
          saved_Ye(p.I) = pv.Ye;
          saved_velx(p.I) = pv.vel(0);
          saved_vely(p.I) = pv.vel(1);
          saved_velz(p.I) = pv.vel(2);
          B_norm(p.I) = sqrt(dot3(m, B, B));
          b2small(p.I) = comoving_b2(m, W, pv.vel, em_state{E, B});
          resistive_c2p_outcome(p.I) = CCTK_REAL(int(out));
          if (excised || need) // the cap alone keeps the flag of the recovery
            con2prim_flag(p.I) = 0;
        }
        U(6)(p.I) = U(0)(p.I) * entropy(p.I);

        if (!at_end)
          return;
        const int not_held = (stages % held_shift) & ~(stages / held_shift);
        const bool stage_counts = explicit_stage0 ? not_held != 0 : (stages & 1) != 0;
        const bool counts = !excised && !covered && (failed || (!below && stage_counts));
        const CCTK_REAL streak = counts ? resistive_fail_streak(p.I) + 1 : 0;
        resistive_fail_streak(p.I) = streak;
        if (counts) {
          atomics::Add(a + k_ncount, CCTK_REAL(1));
          atomics::Max(a + k_streak_top, streak);
        }
        if (stages >= held_shift && !excised && !covered && !below) {
          atomics::Add(a + k_nheld, CCTK_REAL(1));
          atomics::Max(a + k_held_rmax, r);
          atomics::Max(a + k_held_minus_rmin, -r);
        }
        if (streak >= limit) {
          atomics::Max(a + k_streak, streak);
          atomics::Add(a + k_nlimit, CCTK_REAL(1));
          keep_first(a + k_streak_cell,
                     {p.x, p.y, p.z, sqrt(dot3(m, E, E)), sqrt(dot3(m, B, B))});
        }
      });
}

// Averages under use_ho_fv: cons += A_d(p_new - p_old) for D, S_i, tau and DYe, with p_old kept
// in the _rhs groups by AsterX_Resistive_RepairSnapshot, and DEnt = A_d(DEnt_pv) in every cell.
// The log lines hold the sums of the point-value changes. On a periodic level without flagged
// cells that is the change of the averages; next to flagged cells, the edge of the domain and a
// refinement edge the two differ by the Laplacian term.
extern "C" void AsterX_Resistive_RepairApplyHO(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_RepairApplyHO;
  DECLARE_CCTK_PARAMETERS;
  const bool fb = shock_pv_fallback;
  const vec<GF3D2<const CCTK_REAL>, 6> pn{dens_pv, momx_pv, momy_pv, momz_pv, tau_pv, DYe_pv},
      po{densrhs, momxrhs, momyrhs, momzrhs, taurhs, DYe_rhs};
  const vec<GF3D2<CCTK_REAL>, 6> U{dens, momx, momy, momz, tau, DYe};
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const bool theta_c = LOflag(p.I) == 0 || !fb;
        for (int c = 0; c < 6; ++c) {
          const auto d = [&](const Arith::vect<int, dim> &J) { return pn(c)(J) - po(c)(J); };
          CCTK_REAL lap = 0;
          for (int j = 0; theta_c && j < 3; ++j)
            lap += d(p.I + p.DI[j]) - 2 * d(p.I) + d(p.I - p.DI[j]);
          U(c)(p.I) += d(p.I) + lap / 24;
        }
        DEnt(p.I) = hofv_cell_avg_Ad(DEnt_pv, p, theta_c);
      });
}

// The one reduction of the repair, its log lines, and the stops: the fail streak at the end of a
// step, a failed recovery at regrid and restriction under resistive_imp_fallback = "abort".
// At the end of a step it also reports the stage counters of the last PostStep, which would
// otherwise appear in the next step.
extern "C" void AsterX_Resistive_RepairReport(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_RepairReport;
  DECLARE_CCTK_PARAMETERS;
  const int mode = cur_mode;
  cur_mode = m_final;
  const int it = cctk_iteration;
  *resistive_nflag_after_repair = 0; // the repair leaves no flagged cell

  amrex::Gpu::streamSynchronize();
  CCTK_INT *const stage = stage_counters();
  for (int i = 0; mode == m_final && i < n_counters; ++i) {
    acc()[k_stage + i] = stage[i];
    stage[i] = 0;
  }
  static MPI_Datatype type = MPI_DATATYPE_NULL;
  static MPI_Op op;
  if (type == MPI_DATATYPE_NULL) {
    MPI_Type_contiguous(n_slots, MPI_DOUBLE, &type); // one element: MPI must not split it
    MPI_Type_commit(&type);
    MPI_Op_create(combine, /*commute*/ 0, &op);
  }
  CCTK_REAL a[n_slots];
  MPI_Allreduce(acc(), a, 1, type, op, MPI_COMM_WORLD);
  clear(acc());

  static const char *const tag[] = {"", "-REGRID", "-RESTRICT"};
  const CCTK_REAL *l = a + k_reset;
  const CCTK_REAL *lc = a + k_reset_cov;
  if (l[l_n] > 0 || lc[l_n] > 0)
    CCTK_VINFO("RESISTIVE-REPAIR%s it=%d n_reset=%.0f dD=%.17g dT=%.17g "
               "dS=(%.17g, %.17g, %.17g) n_reset_covered=%.0f dD_covered=%.17g "
               "dT_covered=%.17g",
               tag[mode], it, l[l_n], l[l_dD], l[l_dT], l[l_dSx], l[l_dSy], l[l_dSz],
               lc[l_n], lc[l_dD], lc[l_dT]);
  // With a ceiling set: at the end of every step, elsewhere when a cell was capped.
  const bool cap_on = resistive_sigma_max < 1e100 || resistive_inv_beta_max < 1e100;
  l = a + k_cap;
  const CCTK_REAL *const lr = a + k_cap_reset;
  if (cap_on && (mode == m_final || l[l_n] > 0 || lr[l_n] > 0))
    CCTK_VINFO("RESISTIVE-CAP%s it=%d n_cap=%.0f dD=%.17g dT=%.17g dS=(%.17g, %.17g, %.17g) "
               "n_cap_reset=%.0f dD_reset=%.17g dT_reset=%.17g "
               "dS_reset=(%.17g, %.17g, %.17g)",
               tag[mode], it, l[l_n], l[l_dD], l[l_dT], l[l_dSx], l[l_dSy], l[l_dSz], lr[l_n],
               lr[l_dD], lr[l_dT], lr[l_dSx], lr[l_dSy], lr[l_dSz]);
  if (mode != m_final) {
    if (a[k_nfail] > 0 && CCTK_EQUALS(resistive_imp_fallback, "abort"))
      CCTK_VERROR("RESISTIVE-RECOVERY-FAILED: %.0f cells failed the recovery after %s at "
                  "iteration %d",
                  a[k_nfail], mode == m_regrid ? "regrid" : "restrict", it);
    return;
  }

  // Totals since the start or the recovery of the run. r_max and r_min are -1 without a
  // clamped cell. dT_clamp_cap adds the energy of the magnetization cap, covered cells included.
  l = a + k_clamp;
  lc = a + k_clamp_cov;
  static CCTK_REAL cum_n = 0, cum_dT = 0, cum_dTc = 0;
  cum_n += l[l_n];
  cum_dT += l[l_dT];
  cum_dTc += lc[l_dT];
  const bool clamped = l[l_n] > 0;
  CCTK_VINFO("RESISTIVE-TAU-CLAMP it=%d n_clamp=%.0f dT=%.17g n_left=%.0f cum_clamp=%.0f "
             "cum_dT=%.17g r_max=%.17g r_min=%.17g dT_clamp_cap=%.17g n_clamp_covered=%.0f "
             "dT_covered=%.17g n_left_covered=%.0f cum_dT_covered=%.17g",
             it, l[l_n], l[l_dT], a[k_left], cum_n, cum_dT, clamped ? a[k_rmax] : -1,
             clamped ? -a[k_minus_rmin] : -1,
             l[l_dT] + lc[l_dT] + (a[k_cap + l_dT] + a[k_cap_reset + l_dT]), lc[l_n],
             lc[l_dT], a[k_left_cov], cum_dTc);
  const CCTK_REAL *c = a + k_clamp_cell;
  if (clamped)
    CCTK_VINFO("RESISTIVE-TAU-CLAMP-CELL it=%d one at (x, y, z) = (%.17g, %.17g, %.17g) "
               "D=%.17g q_before=%.17g dtau=%.17g",
               it, c[1], c[2], c[3], c[4], c[5], c[6]);

  CCTK_VINFO("RESISTIVE-COUNTERS it=%d stage=%d flagged=%.0f adjusted=%.0f cap_hits=%.0f "
             "after_repair=0",
             it, int(*resistive_imex_stage), a[k_stage + int(cnt_flagged)],
             a[k_stage + int(cnt_adjusted)], a[k_stage + int(cnt_cap_hits)]);
  // What the fail streak sees: the cells this step counts and the longest streak among them,
  // and the evolved cells above the cut in which a stage took the held state (such a
  // stage does not count). r_max and r_min are -1 without such a cell.
  if (a[k_ncount] > 0 || a[k_nheld] > 0)
    CCTK_VINFO("RESISTIVE-STREAK it=%d counted=%.0f max=%.0f held_cells=%.0f r_max=%.17g "
               "r_min=%.17g",
               it, a[k_ncount], a[k_ncount] > 0 ? a[k_streak_top] : 0, a[k_nheld],
               a[k_nheld] > 0 ? a[k_held_rmax] : -1,
               a[k_nheld] > 0 ? -a[k_held_minus_rmin] : -1);
  c = a + k_streak_cell;
  if (a[k_nlimit] > 0)
    CCTK_VERROR("RESISTIVE-FAIL-STREAK: it=%d streak=%.0f >= %d in %.0f cells; one at "
                "(x, y, z) = (%.17g, %.17g, %.17g), |E| = %.17g, |B| = %.17g",
                it, a[k_streak], int(resistive_fail_streak_limit), a[k_nlimit], c[1], c[2],
                c[3], c[4], c[5]);
}

} // namespace AsterX

// The repair at the end of a step, after a regrid and after a restriction. RepairCells recovers a
// failed cell again, raises its tau where that is enough (end of step only), and otherwise resets
// it to the graded atmosphere with E and B kept; then the magnetization cap. Under use_ho_fv it
// acts on the point values and RepairApplyHO carries the change to the averages. SetRepairMode,
// scheduled directly in each bin ahead of the group, records which of the three runs (a routine
// inside a group only sees the group name as its "where").

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>
#include <cctk_Schedule.h>

#include <loop_device.hxx>

#include <AMReX_Gpu.H>
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <vector>

#include "covered_cells.hxx"
#include "resistive_implicit.hxx"
#include "resistive_state.hxx"

namespace AsterX {
using namespace Loop;
using namespace Resistive;

namespace {
enum repair_mode : int { m_final = 0, m_regrid = 1, m_restrict = 2 };
int cur_mode = m_final; // set by AsterX_Resistive_SetRepairMode
// Accumulators (process-local, device-visible); the global report reduces and clears them.
enum acc_slot : int {
  k_nreset, k_dD, k_dT, k_dSx, k_dSy, k_dSz, k_nfail, k_streak, k_nlimit, k_have,
  k_x, k_y, k_z, k_E, k_B,
  // Magnetization cap: recovered cells (U_new - U_old) dV, and reset
  // cells on the capped drift branch (U_cap - U_rest) dV.
  k_ncap, k_cD, k_cT, k_cSx, k_cSy, k_cSz, k_ncapr, k_rD, k_rT, k_rSx, k_rSy, k_rSz,
  // Resets of cells that a finer level covers; k_nreset to k_dSz hold those of the evolved cells.
  k_nresetc, k_dDc, k_dTc, k_dSxc, k_dSyc, k_dSzc,
  // Tau clamp: evolved cells, then covered cells: raised, energy added, left as they were.
  k_tn, k_tT, k_tleft, k_tnc, k_tTc, k_tleftc,
  // Largest r and -r of the evolved raised cells, and one such cell per process.
  k_rmax, k_rmin, k_thave, k_tx, k_ty, k_tz, k_tD, k_tq, k_tdtau,
  k_n
};
constexpr int n_sample = k_n - k_tx;

void clear(CCTK_REAL *const a) {
  std::fill(a, a + k_n, CCTK_REAL(0));
  a[k_rmin] = std::numeric_limits<CCTK_REAL>::lowest();
}

CCTK_REAL *acc() {
  static CCTK_REAL *const a = [] {
    CCTK_REAL *const p = device_slots<acc_slot, CCTK_REAL, k_n>();
    clear(p);
    return p;
  }();
  return a;
}

template <typename UT>
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
set_totals(const UT &U, const Arith::vect<int, dim> &I, const CCTK_REAL D,
           const vec<CCTK_REAL, 3> &S, const CCTK_REAL tau, const CCTK_REAL ye) {
  U(0)(I) = D;
  for (int d = 0; d < 3; ++d)
    U(1 + d)(I) = S(d);
  U(4)(I) = tau;
  U(5)(I) = D * ye;
}

// Adds one cell with the change (dD, dT, dS) dV of its totals to six slots from k on.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
log_change(CCTK_REAL *a, const int k, const CCTK_REAL dD, const CCTK_REAL dT,
           const vec<CCTK_REAL, 3> &dS, const CCTK_REAL dV) {
  atomics::Add(a + k, CCTK_REAL(1));
  atomics::Add(a + k + 1, dD * dV);
  atomics::Add(a + k + 2, dT * dV);
  for (int d = 0; d < 3; ++d)
    atomics::Add(a + k + 3 + d, dS(d) * dV);
}

// Totals of a capped recovered cell, rebuilt from the capped primitives at
// unchanged E and B (cons_state, resistive_grid.hxx), logged as (U_new - U_old) dV and
// written to D, S_i, tau; DYe follows D at the cell's Ye. E, B, dEvec, dBvec are not written.
template <typename UT>
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
cap_recovered_totals(const metric3 &m, const vec<CCTK_REAL, 3> &E,
                     const vec<CCTK_REAL, 3> &B, const prim_vars &pv,
                     const cons_vars &c0, CCTK_REAL dV, CCTK_REAL *a, const UT &U,
                     const Arith::vect<int, dim> &I) {
  const face_state Un = cons_state(m, pv, em_state{E, B});
  log_change(a, k_ncap, Un.D - c0.dens, Un.tau - c0.tau, Un.S_lo - c0.mom, dV);
  set_totals(U, I, Un.D, Un.S_lo, Un.tau, pv.Ye);
}

// One recovery at fixed E, out of line: the kernel below calls it twice.
// pv is the seed on entry and is kept on failure; cv is not written.
template <typename EOS>
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_NOINLINE c2p_fixedE_outcome
recover_fixedE(const EOS &eos, const c2p_fixedE &c2p, const metric3 &m, cons_vars &cv,
               const vec<CCTK_REAL, 3> &E, prim_vars &pv) {
  return c2p.solve(eos, pv, cv, m, E);
}

// Tau clamp of a dense cell whose recovery has failed: the smallest rise of tau, at fixed D, S, E
// and B, that makes the totals admissible (d2). tau -> s (root + delta + u_EM) - D with
// root = sqrt(D^2 + S_f^2). delta is the internal energy of the atmosphere pressure, but not below
// 1e-12 of the energies whose difference U_f is: a smaller rise is lost in the rounding of tau.
// On success cv, pv and out hold the raised totals and their recovery. A cell it does not close is
// left as it was and takes the usual reset, and so does one with non-finite totals.
// Sf is written as in c2p_fixedE::solve.
template <typename EOS>
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline void
clamp_tau(const EOS &eos, const c2p_fixedE &search, const metric3 &m, const vec<CCTK_REAL, 3> &E,
          const atmosphere &atmo, const PointDesc &p, const bool covered, CCTK_REAL *const a,
          cons_vars &cv, prim_vars &pv, c2p_fixedE_outcome &out) {
  const CCTK_REAL s = m.sqrtg;
  const vec<CCTK_REAL, 3> Sf = (cv.mom - levi_civita(s * E, s * pv.Bvec)) / s;
  const vec<CCTK_REAL, 3> Sf_up = mat_vec3(m.gup, Sf);
  const CCTK_REAL Sf2 = Sf_up(0) * Sf(0) + Sf_up(1) * Sf(1) + Sf_up(2) * Sf(2);
  const CCTK_REAL D = cv.dens / s;
  const CCTK_REAL u_em = 0.5 * (dot3(m, E, E) + dot3(m, pv.Bvec, pv.Bvec));
  const CCTK_REAL U_f = (cv.tau - s * u_em + cv.dens) / s;
  const CCTK_REAL root = std::sqrt(D * D + Sf2);
  if (!std::isfinite(U_f - root))
    return;
  if (!fixedE_admissible(m, D, U_f, Sf)) {
    const CCTK_REAL delta =
        fmax(atmo.press_atmo / (eos.gamma - 1), CCTK_REAL(1e-12) * (root + u_em));
    cons_vars raised = cv;
    raised.tau = cv.tau + s * (root + delta - U_f);
    prim_vars trial = pv;
    const c2p_fixedE_outcome found = recover_fixedE(eos, search, m, raised, E, trial);
    if (found == c2p_fixedE_outcome::closed ||
        (found == c2p_fixedE_outcome::adjusted && trial.rho > atmo.rho_cut)) {
      const CCTK_REAL dtau = raised.tau - cv.tau;
      cv = raised;
      pv = trial;
      out = found;
      atomics::Add(a + (covered ? k_tnc : k_tn), CCTK_REAL(1));
      atomics::Add(a + (covered ? k_tTc : k_tT), dtau * (p.dx * p.dy * p.dz));
      if (covered)
        return;
      const CCTK_REAL r = sqrt(p.x * p.x + p.y * p.y + p.z * p.z);
      atomics::Max(a + k_rmax, r);
      atomics::Max(a + k_rmin, -r);
      if (atomics::Add(a + k_thave, CCTK_REAL(1)) == 0) {
        const CCTK_REAL sample[n_sample] = {p.x, p.y, p.z, cv.dens, U_f - root, dtau};
        for (int i = 0; i < n_sample; ++i)
          a[k_tx + i] = sample[i];
      }
      return;
    }
  }
  atomics::Add(a + (covered ? k_tleftc : k_tleft), CCTK_REAL(1));
}

// One reduction and one line per step, plus one sample cell on the steps that clamp. The
// totals run since start or recovery. cap_dT is the energy the magnetization cap added in the
// same end-of-step repair (dT + dT_reset of RESISTIVE-CAP); it counts covered cells too, and so
// does dT_clamp_cap. loc and sum are the accumulators of this process and their sums.
void report_tau_clamp(const int it, const CCTK_REAL *const loc, const CCTK_REAL *const sum) {
  static double cum[6] = {};
  for (int i = 0; i < 6; ++i)
    cum[i] += sum[k_tn + i];
  // Coordinate radius of the outermost and innermost evolved cell clamped; -1 if there is none.
  double r[2] = {-1, 1};
  const bool any = sum[k_tn] > 0;
  if (any)
    MPI_Allreduce(&loc[k_rmax], r, 2, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  CCTK_VINFO("RESISTIVE-TAU-CLAMP it=%d n_clamp=%lld dT=%.17g n_left=%lld cum_clamp=%lld "
             "cum_dT=%.17g r_max=%.17g r_min=%.17g dT_clamp_cap=%.17g n_clamp_covered=%lld "
             "dT_covered=%.17g n_left_covered=%lld cum_dT_covered=%.17g",
             it, (long long)sum[k_tn], double(sum[k_tT]), (long long)sum[k_tleft],
             (long long)cum[0], cum[1], r[0], -r[1],
             double(sum[k_tT] + sum[k_tTc] + (sum[k_cT] + sum[k_rT])), (long long)sum[k_tnc],
             double(sum[k_tTc]), (long long)sum[k_tleftc], cum[4]);
  if (any) {
    // The sample of the lowest rank that has one.
    const int rank = CCTK_MyProc(nullptr);
    const int mine = loc[k_thave] > 0 ? rank : std::numeric_limits<int>::max();
    int src;
    MPI_Allreduce(&mine, &src, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    double c[n_sample];
    std::copy(loc + k_tx, loc + k_tx + n_sample, c);
    MPI_Bcast(c, n_sample, MPI_DOUBLE, src, MPI_COMM_WORLD);
    CCTK_VINFO("RESISTIVE-TAU-CLAMP-CELL it=%d one at (x, y, z) = (%.17g, %.17g, %.17g) "
               "D=%.17g q_before=%.17g dtau=%.17g",
               it, c[0], c[1], c[2], c[3], c[4], c[5]);
  }
}

} // namespace

extern "C" void AsterX_Resistive_SetRepairMode(CCTK_ARGUMENTS) {
  const char *const where = CCTK_ScheduleQueryCurrentFunction(cctkGH)->where;
  cur_mode = strcasestr(where, "postregrid")     ? m_regrid
         : strcasestr(where, "postrestrict") ? m_restrict
                                             : m_final;
}

// The cell kernel. A cell is repaired when the last PostStep recovery failed, when a stage
// solve flagged it this step (final mode), or when it lies below the atmosphere
// cut and the recovery was not closed. Recovery is re-run at the stored E (floors are
// tests only); a failed cell takes the graded atmosphere with E and B kept, with no
// further recovery. All interior cells then reset DEnt = D * entropy (step 4).
// Fail streak: only the final mode updates it, once per step. A cell above the cut adds one
// step if the recovery re-run here fails, or if one stage solve flagged the cell: stage 0,
// or under ARK436L2SA, whose stage 0 is explicit, the first implicit stage (stage 1). Any
// other step sets the streak to 0, and so does a below-cut or an excised cell (vacuum would
// trip the limit). A cell that a finer level covers never counts: its data come from that level.
// A failure of the last PostStep recovery and the flags of the other stages
// only cause the re-run. IMEX42L's stage 0 is explicit and never flags a cell, so under it
// only the failed re-run counts.
extern "C" void AsterX_Resistive_RepairCells(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_RepairCells;
  DECLARE_CCTK_PARAMETERS;
  amrex::Gpu::streamSynchronize();
  CCTK_REAL *const a = acc();
  const int mode = cur_mode;
  const CCTK_REAL limit = resistive_fail_streak_limit;
  int ptype;
  const void *const pmethod = CCTK_ParameterGet("method", "ODESolvers", &ptype);
  const bool ark = pmethod && ptype == PARAMETER_KEYWORD &&
                   CCTK_EQUALS(*static_cast<const char *const *>(pmethod), "ARK436L2SA");
  int first_imp = 0;
  if (ark)
    for (const int ns = ODESolvers_IMEXNumStages();
         first_imp < ns && ODESolvers_IMEXImplicitDiagonal(first_imp) == 0;)
      ++first_imp;
  const int streak_bit = 1 << first_imp;
  const auto *const eos_3p = EOSX::global_eos_3p_ig;
  const state_fields st = read_state(CCTK_PASS_CTOC);
  // E06, (e13): under HOFV the repair reads and resets the point values (DEnt_pv included);
  // AsterX_Resistive_RepairApplyHO carries the change to the averages. dEvec is never written.
  const bool ho = use_ho_fv;
  using GFr = GF3D2<CCTK_REAL>;
  const vec<GFr, 7> U =
      ho ? vec<GFr, 7>{dens_pv, momx_pv, momy_pv, momz_pv, tau_pv, DYe_pv, DEnt_pv}
         : vec<GFr, 7>{dens, momx, momy, momz, tau, DYe, DEnt};
  // The magnetization cap is on iff either resistive ceiling is below 1e100.
  // Every statement it adds below sits in a cap_on branch.
  const bool cap_on = resistive_sigma_max < 1e100 || resistive_inv_beta_max < 1e100;
  const CCTK_REAL cap_sigma = resistive_sigma_max, cap_ibeta = resistive_inv_beta_max;
  const std::vector<amrex::Box> cov_boxes = covered_boxes(grid);
  const amrex::Gpu::AsyncArray<amrex::Box> cov_array(cov_boxes.data(), cov_boxes.size());
  const amrex::Box *const cov = cov_array.data();
  const int ncov = int(cov_boxes.size());
  // A covered cell starts at -1, so that the kernel leaves 0 there, whether it fails or not.
  if (mode == m_final)
    for (const amrex::Box &box : cov_boxes)
      amrex::ParallelFor(box, [=] CCTK_DEVICE(int i, int j, int k) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        resistive_fail_streak(i, j, k) = -1;
      });
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const cell_state c = st.load(p);
        const metric3 &m = c.m;
        const vec<CCTK_REAL, 3> &E = c.E;
        const vec<CCTK_REAL, 3> &B = c.B;
        const CCTK_REAL dV = p.dx * p.dy * p.dz;
        if (c.excised) {
          const prim_vars pv = bh_interior_state(*eos_3p, m, E, B, c.cv.mom, rho_BH, eps_BH,
                                                 vwlim_BH, Ye_atmo);
          const face_state Un = cons_state(m, pv, em_state{E, B});
          set_totals(U, p.I, Un.D, Un.S_lo, Un.tau, pv.Ye);
          U(6)(p.I) = Un.D * pv.entropy;
          st.store(p, m, pv, E, true);
          con2prim_flag(p.I) = 0;
          resistive_c2p_outcome(p.I) = CCTK_REAL(int(c2p_fixedE_outcome::adjusted));
          if (mode == m_final)
            resistive_fail_streak(p.I) = 0;
          return;
        }
        const int out0 = int(resistive_c2p_outcome(p.I));
        const int sflag = int(resistive_step_flagged(p.I));
        const atmosphere atmo = st.atmosphere_at(p);
        const bool below = U(0)(p.I) <= m.sqrtg * atmo.rho_cut;
        // An adjusted recovery that published atmosphere primitives above the D cut
        // still carries the old totals; repair it so the reset below rebuilds them.
        const bool atmo0 =
            out0 == int(c2p_fixedE_outcome::adjusted) && rho(p.I) <= atmo.rho_cut;
        const bool need = below ? out0 != 0
                                : out0 == int(c2p_fixedE_outcome::failed) || atmo0 ||
                                      (mode == m_final && sflag > 0);
        bool rfail = false;
        if (need) {
          cons_vars cv = c.cv;
          prim_vars pv = st.saved_state(p, c);
          c2p_fixedE_outcome out = c2p_fixedE_outcome::adjusted;
          if (!below) {
            const c2p_fixedE search = st.solver(atmo);
            out = recover_fixedE(*eos_3p, search, m, cv, E, pv);
            if (out == c2p_fixedE_outcome::failed && mode == m_final) {
              clamp_tau(*eos_3p, search, m, E, atmo, p, is_covered(cov, ncov, p.I), a, cv, pv, out);
              U(4)(p.I) = cv.tau;
            }
            rfail = out == c2p_fixedE_outcome::failed;
          }
          const bool reset = below || rfail ||
                             (out == c2p_fixedE_outcome::adjusted && pv.rho <= atmo.rho_cut);
          if (reset) {
            pv = prim_vars(atmo.rho_atmo, atmo.eps_atmo, atmo.ye_atmo, atmo.press_atmo,
                           atmo.temp_atmo, atmo.entropy_atmo, {0, 0, 0}, 1, B);
            const cons_vars c0 = cv;
            atmosphere_reset_totals(*eos_3p, m, E, pv, cv);
            const vec<CCTK_REAL, 3> dS = cv.mom - c0.mom;
            if (cv.dens != c0.dens || cv.tau != c0.tau || dS(0) != 0 || dS(1) != 0 ||
                dS(2) != 0) {
              log_change(a, is_covered(cov, ncov, p.I) ? k_nresetc : k_nreset, cv.dens - c0.dens,
                         cv.tau - c0.tau, dS, dV);
            }
            if (cap_on) {
              // A rest atmosphere above either ceiling takes the capped
              // drift state; RESISTIVE-REPAIR keeps U_rest - U_old, the cap logs
              // U_cap - U_rest.
              const CCTK_REAL B2r = dot3(m, B, B);
              if (!(B2r <= cap_sigma * atmo.rho_atmo &&
                    B2r <= 2 * cap_ibeta * atmo.press_atmo)) {
                const cons_vars cr = cv;
                capped_reset_state(*eos_3p, m, E, cap_sigma, cap_ibeta, vw_lim, atmo, pv);
                const face_state Uc = cons_state(m, pv, em_state{E, B});
                cv.dens = Uc.D;
                cv.tau = Uc.tau;
                cv.mom = Uc.S_lo;
                log_change(a, k_ncapr, cv.dens - cr.dens, cv.tau - cr.tau, cv.mom - cr.mom, dV);
              }
            }
            set_totals(U, p.I, cv.dens, cv.mom, cv.tau, atmo.ye_atmo);
          }
          if (cap_on) {
            // A recovered cell (re-run recovery) above the cap; cv holds the
            // totals on entry (the recovery does not write them). The outcome is kept.
            if (!reset && magnetization_cap(*eos_3p, m, cap_sigma, cap_ibeta, vw_lim, pv))
              cap_recovered_totals(m, E, B, pv, cv, dV, a, U, p.I);
          }
          if (rfail)
            atomics::Add(a + k_nfail, CCTK_REAL(1));
          st.store(p, m, pv, E, true);
          con2prim_flag(p.I) = 0;
          resistive_c2p_outcome(p.I) = CCTK_REAL(int(reset ? c2p_fixedE_outcome::adjusted : out));
        }
        if (cap_on) {
          // A cell the kernel does not repair carries the PostStep
          // recovery of the end-of-step totals; the final mode caps it. Outcome,
          // con2prim_flag and the streak are not touched.
          if (!need && mode == m_final) {
            prim_vars pv = st.prims(p);
            pv.Bvec = B;
            if (magnetization_cap(*eos_3p, m, cap_sigma, cap_ibeta, vw_lim, pv)) {
              cap_recovered_totals(m, E, B, pv, c.cv, dV, a, U, p.I);
              st.store(p, m, pv, E, true);
            }
          }
        }
        U(6)(p.I) = U(0)(p.I) * entropy(p.I);
        if (mode != m_final)
          return;
        const bool failing = (!below && (sflag & streak_bit)) || rfail;
        const CCTK_REAL streak = failing ? resistive_fail_streak(p.I) + 1 : 0;
        if (streak >= limit) {
          atomics::Max(a + k_streak, streak);
          atomics::Add(a + k_nlimit, CCTK_REAL(1));
          if (atomics::Add(a + k_have, CCTK_REAL(1)) == 0) {
            a[k_x] = p.x;
            a[k_y] = p.y;
            a[k_z] = p.z;
            a[k_E] = sqrt(dot3(m, E, E));
            a[k_B] = sqrt(dot3(m, B, B));
          }
        }
        resistive_fail_streak(p.I) = streak;
      });
}

// (e13) under HOFV: cons += A_d(p_new - p_old) for D, S, tau, DYe, with p_old kept in the
// _rhs groups by AsterX_Resistive_RepairSnapshot, and DEnt = A_d(DEnt_pv) on every cell.
// The magnetization cap uses the same carry: the kernel caps the point values, and the averages
// follow by A_d(p_new - p_old). RESISTIVE-CAP logs the sum of the point-value changes. On a
// periodic level without flagged cells (theta_c) that is the change of the averages; next to
// flagged cells, the edge of the domain and a refinement edge the two differ by the Laplacian term.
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

// Global part of the repair: reduce the accumulators, print RESISTIVE-REPAIR[-REGRID|
// -RESTRICT] (evolved cells, then those under a finer level), publish
// resistive_nflag_after_repair, and act on the fail streak or, at regrid and restrict,
// on a failed recovery under resistive_imp_fallback = "abort".
// At end of step it also consumes the stage counters of the last PostStep and prints
// RESISTIVE-COUNTERS (AdvanceStage's counters line only covers the
// stage solves, so failures of the last PostStep would otherwise land on the next step.
extern "C" void AsterX_Resistive_RepairReport(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_RepairReport;
  DECLARE_CCTK_PARAMETERS;
  amrex::Gpu::streamSynchronize();
  CCTK_REAL *const a = acc();
  CCTK_REAL loc[k_n], sum[k_n];
  std::copy(a, a + k_n, loc);
  clear(a);
  MPI_Allreduce(loc, sum, k_n, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  static const char *const tag[] = {"", "-REGRID", "-RESTRICT"};
  if (sum[k_nreset] > 0 || sum[k_nresetc] > 0)
    CCTK_VINFO("RESISTIVE-REPAIR%s it=%d n_reset=%d dD=%.17g dT=%.17g dS=(%.17g, %.17g, %.17g) "
               "n_reset_covered=%d dD_covered=%.17g dT_covered=%.17g",
               tag[cur_mode], int(cctk_iteration), int(sum[k_nreset]), double(sum[k_dD]),
               double(sum[k_dT]), double(sum[k_dSx]), double(sum[k_dSy]), double(sum[k_dSz]),
               int(sum[k_nresetc]), double(sum[k_dDc]), double(sum[k_dTc]));
  // Every final-mode call when the cap is on, other modes when a count is nonzero.
  const bool cap_on = resistive_sigma_max < 1e100 || resistive_inv_beta_max < 1e100;
  if (cap_on) {
    if (cur_mode == m_final || sum[k_ncap] > 0 || sum[k_ncapr] > 0)
      CCTK_VINFO("RESISTIVE-CAP%s it=%d n_cap=%d dD=%.17g dT=%.17g dS=(%.17g, %.17g, %.17g) "
                 "n_cap_reset=%d dD_reset=%.17g dT_reset=%.17g dS_reset=(%.17g, %.17g, %.17g)",
                 tag[cur_mode], int(cctk_iteration), int(sum[k_ncap]), double(sum[k_cD]),
                 double(sum[k_cT]), double(sum[k_cSx]), double(sum[k_cSy]),
                 double(sum[k_cSz]), int(sum[k_ncapr]), double(sum[k_rD]), double(sum[k_rT]),
                 double(sum[k_rSx]), double(sum[k_rSy]), double(sum[k_rSz]));
  }
  if (cur_mode == m_final) {
    report_tau_clamp(cctk_iteration, loc, sum);
    // Every flagged/rfail cell in m_final was reset to atmosphere and marked adjusted above.
    *resistive_nflag_after_repair = 0;
    report_counters(cctk_iteration, *resistive_imex_stage, *resistive_nflag_after_repair);
    if (sum[k_nlimit] > 0) {
      if (loc[k_have] > 0)
        CCTK_VERROR("RESISTIVE-FAIL-STREAK: it=%d streak=%d >= %d in %d cells; one at "
                    "(x, y, z) = (%.17g, %.17g, %.17g), |E| = %.17g, |B| = %.17g",
                    int(cctk_iteration), int(loc[k_streak]), int(resistive_fail_streak_limit),
                    int(sum[k_nlimit]), double(loc[k_x]), double(loc[k_y]),
                    double(loc[k_z]), double(loc[k_E]), double(loc[k_B]));
      CCTK_VERROR("RESISTIVE-FAIL-STREAK: it=%d >= %d in %d cells", int(cctk_iteration),
                  int(resistive_fail_streak_limit), int(sum[k_nlimit]));
    }
  } else if (sum[k_nfail] > 0 &&
             CCTK_EQUALS(resistive_imp_fallback, "abort"))
    CCTK_VERROR("RESISTIVE-RECOVERY-FAILED: %d cells failed the recovery after %s at "
                "iteration %d",
                int(sum[k_nfail]), cur_mode == m_regrid ? "regrid" : "restrict",
                int(cctk_iteration));
}

} // namespace AsterX

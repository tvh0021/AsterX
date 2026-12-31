// Implicit-stage schedule routines
// (CCTK_PRESTEP, ODESolvers_ImplicitRHS, ODESolvers_ImplicitStep); equation set (b8), (c5),
// (c8); stage counters reported in the RESISTIVE-COUNTERS line.

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <driver.hxx>
#include <schedule.hxx>
#include <loop_device.hxx>

#include <AMReX_Gpu.H>
#include <mpi.h>

#include <algorithm>
#include <vector>

#include "../hofv_options.hxx"
#include "../sync.hxx"
#include "covered_cells.hxx"
#include "resistive_implicit.hxx"
#include "resistive_state.hxx"

namespace AsterX {
using namespace Loop;
using namespace Resistive;

namespace {
// Tableau facts of ODESolvers::method are read from ODESolvers (aliased functions of
// ODESolvers/interface.ccl, gpu4 ledger K003) instead of being copied here. The stage index
// m is resistive_imex_stage. The weight b_imp[m] can be negative (ARK436L2SA: b_imp[4] =
// -2260/8211); nothing below assumes a sign. Host-side calls only, never inside a kernel.
// ODESolvers stops the run if the stage index is outside its tableau.

// The cells on each side that the prolongation of saved_prims reads.
int saved_prims_radius() {
  int type;
  static const void *const order = CCTK_ParameterGet("prolongation_order", "CarpetX", &type);
  return *static_cast<const CCTK_INT *>(order) / 2 + 1;
}

// The driver calls ODESolvers_ImplicitRHS for a stage with a_imp[m][m] = 0 and
// ODESolvers_ImplicitStep for any other. The two schedule groups hold the matching
// resistive routines, so a stage reaching the wrong one means the tableau and the schedule
// disagree.
void require_stage_kind(const char *const who, const int m, const bool explicit_stage) {
  const bool is_explicit = ODESolvers_IMEXImplicitDiagonal(m) == 0;
  if (is_explicit != explicit_stage)
    CCTK_VERROR("%s called at stage %d, whose implicit diagonal a_imp[%d][%d] = %.17g makes it "
                "an %s stage",
                who, m, m, m, double(ODESolvers_IMEXImplicitDiagonal(m)),
                is_explicit ? "explicit" : "implicit");
}

} // namespace

// What a call of the stage solve does: write the cell if an attempt succeeds and the recovery
// needs no search, only tell whether an attempt succeeds, or write the cell in any case.
enum class todo { try_write, tell, write };

// A cell that the first kernel of the solve leaves, and the attempt that solves it.
struct open_cell {
  vect<int, dim> I;
  int attempt;
};

// Jbar_cond restarts each step; resistive_step_flagged holds this step's stages.
extern "C" void AsterX_Resistive_PreStep(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_PreStep;
  grid.loop_all_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        Jbar_condx(p.I) = Jbar_condy(p.I) = Jbar_condz(p.I) = resistive_step_flagged(p.I) = 0;
      });
}

// At the start of a step, and after a restart: these scalars are checkpoint="no".
extern "C" void AsterX_Resistive_ResetCounters(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_ResetCounters;
  *resistive_imex_stage = 0;
  *resistive_convert_cells = 1;
  *resistive_nflag_after_repair = 0;
}

// Until AsterX_Resistive_ResetCounters, after the first recovery of the primitives. The point values
// stay those of the checkpoint: the next implicit solve starts from what the last repair left, not
// from a new conversion of the averages. Behind an open outer face a scheduled routine sets the
// ghosts of the averages, and the driver recovers the primitives on every stage state, which needs
// the conversion. The schedule skips it (IF): the driver poisons what a called routine writes.
extern "C" void AsterX_Resistive_MarkRestart(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_MarkRestart;
  *resistive_imex_stage = -1;
  *resistive_convert_cells = has_open_faces(
      {CCTK_GroupIndex("AsterX::cons_vector_pv"), CCTK_GroupIndex("AsterX::dEvec_pv")});
}

// Row 272, (c8): the source dEvec_rhs = -alpha s sigma W r of a stage with a_imp[m][m] = 0
// (the first, explicit stage of IMEX42L and ARK436L2SA) at the stage state, and
// Jbar_cond += b_imp[m] W sigma r (b8).
extern "C" void AsterX_Resistive_ImplicitRHS_Eval(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_ImplicitRHS_Eval;
  DECLARE_CCTK_PARAMETERS;
  const CCTK_REAL sigma = conductivity(conductivity_sigma);
  require_stage_kind("AsterX_Resistive_ImplicitRHS_Eval", *resistive_imex_stage, true);
  const CCTK_REAL bw = ODESolvers_IMEXImplicitWeight(*resistive_imex_stage);
  const bool ho = use_ho_fv;
  const bool fb = shock_pv_fallback;
  const vec<GF3D2<const CCTK_REAL>, 3> gf_E{dEx, dEy, dEz};
  const vec<GF3D2<const CCTK_REAL>, 3> gf_Epv{dEx_pv, dEy_pv, dEz_pv};
  const vec<GF3D2<CCTK_REAL>, 3> gf_rhs{dExrhs, dEyrhs, dEzrhs};
  const vec<GF3D2<CCTK_REAL>, 3> gf_Jbar{Jbar_condx, Jbar_condy, Jbar_condz};
  const state_fields st = read_state(CCTK_PASS_CTOC);
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const cell_state c = st.load(p);
        const prim_vars pv = st.prims(p);
        const em_state em{c.E, c.B};
        vec<CCTK_REAL, 3> R = implicit_rhs_E(c.m, pv.vel, pv.w_lor, sigma, em);
        vec<CCTK_REAL, 3> J = conduction_current(c.m, pv.vel, pv.w_lor, sigma, em);
        if (ho) {
          // The cell average of the source at the point values (e8), and the source of the rest
          // calE - A_d(calE_pv) that the point values leave out: its linear part (B = 0).
          const bool theta_c = LOflag(p.I) == 0 || !fb;
          vec<CCTK_REAL, 3> lap{0, 0, 0};
          for (int n = 0; theta_c && n < 6; ++n) {
            PointDesc q = p;
            q.I = p.I + (n % 2 ? 1 : -1) * p.DI[n / 2];
            const cell_state cq = st.load(q);
            const prim_vars pq = st.prims(q);
            lap += implicit_rhs_E(cq.m, pq.vel, pq.w_lor, sigma, em_state{cq.E, cq.B}) - R;
          }
          const vec<CCTK_REAL, 3> rest([&](int d) ARITH_INLINE {
            return (gf_E(d)(p.I) - hofv_cell_avg_Ad(gf_Epv(d), p, theta_c)) / c.m.sqrtg;
          });
          const em_state er{rest, vec<CCTK_REAL, 3>{0, 0, 0}};
          R += lap / 24;
          R += implicit_rhs_E(c.m, pv.vel, pv.w_lor, sigma, er);
          J += conduction_current(c.m, pv.vel, pv.w_lor, sigma, er);
        }
        for (int d = 0; d < 3; ++d) {
          gf_rhs(d)(p.I) = R(d);
          gf_Jbar(d)(p.I) += bw * J(d);
        }
      });
}

// (c5)-(d7): solve the stage with K = h alpha sigma, h = cctk_delta_time (ODESolvers sets it to
// a_ii dt here), write E and the primitives that the recovery would find at the new E. A failed
// cell gets bit 2^m in resistive_step_flagged and is counted. It keeps calE_*, except under
// methods with an explicit stage 0 (a_imp[0][0] == 0, i.e. IMEX42L and ARK436L2SA), where it
// takes the state of the solve at held pressure (implicit_stage_hold) or, if that fails too, the
// frozen-velocity (c6) field.
// Jbar_cond += b_imp[m] sigma W [E_* + v x B - b v (E_*.v)] / (1 + lambda), lambda = K W,
// b = 1/(1 + lambda/W^2): the closed form of -(E - E_*)/(alpha h) (b8).
//
// Explicit stage 0. Those methods take the stiff source R_0 explicitly. Where the step-start E is
// off the Ohm relation, dt R_0 has size sigma dt |r| and the intermediate bases calE_* carry it;
// it cancels in the final stage base only if every implicit stage returns an O(1) state. A stage
// that kept its base would leave a fraction of dt R_0, which the next stage 0 multiplies by about
// sigma dt (seen in a TOV star with Z4cow). Hence a failed cell never keeps its base: it takes the
// held-pressure state or the (c6) field.
//
// Fourth order. The solve works on the point values, and A_d of their increment goes to the cell
// average (AsterX_Resistive_ImplicitStep_Write). The point values are a truncated inverse of A_d:
// after n = n_conspv_iters passes calE_* = A_d(calE_*,pv) + r with |r| <= eps^(n+1) |calE_*|,
// eps = 1/3 (2D) or 1/2 (3D) at the grid frequency. The solve does not see r. With an explicit
// stage 0, r would reach the next step multiplied by about eps^(n+1) sigma dt and grow without
// bound once that exceeds 1. r therefore takes the linear part of the same solve at the solved
// velocity, r -> (c6)(E_* = r, B = 0), with its current in Jbar_cond; stage 0 has the
// matching explicit source. A_d does not commute with a varying Ohm coefficient, which leaves a
// small floor of low order in time with n = 1 (KNOWN-LIMITATIONS-resistive.md, section 6).
//
// Uncovered outer faces: the point values of the stage base come from averages that include the
// ghost cells, so A_d(increment) next to such a face undoes that conversion only if the ghost
// cell takes the increment of the same solve. An extrapolated increment left a fixed fraction of
// an error of calE_* behind, which an explicit stage 0 then amplifies.
extern "C" void AsterX_Resistive_ImplicitStep_Solve(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_ImplicitStep_Solve;
  DECLARE_CCTK_PARAMETERS;
  const CCTK_REAL sigma = conductivity(conductivity_sigma);
  const CCTK_REAL h = CCTK_DELTA_TIME;
  const int stage = *resistive_imex_stage;
  require_stage_kind("AsterX_Resistive_ImplicitStep_Solve", stage, false);
  const CCTK_REAL bw = ODESolvers_IMEXImplicitWeight(stage);
  const CCTK_REAL flag_bit = CCTK_REAL(1 << stage);
  const bool explicit_stage0 = ODESolvers_IMEXImplicitDiagonal(0) == 0;
  const imp_params ip{resistive_imp_tol, int(resistive_imp_max_iter), true, explicit_stage0};
  const auto *const eos = EOSX::global_eos_3p_ig;
  CCTK_INT *const cnt = stage_counters();
  CCTK_INT *const n_held = held_counter();
  const bool ho = use_ho_fv;
  const bool fb = shock_pv_fallback;
  const bool relax_rest = ho && explicit_stage0 && sigma != 0;
  // Not has_open_faces: it loops over the levels, which is not allowed inside a parallel region.
  const int gi = CCTK_GroupIndex("AsterX::dEvec_imp_tmp");
  const auto &groups = CarpetX::ghext->patchdata.at(grid.patch).leveldata.at(grid.level).groupdata;
  const bool solve_ghosts = ho && !groups.at(gi)->all_faces_have_symmetries_or_boundaries();
  const vec<GF3D2<const CCTK_REAL>, 3> gf_Epv{dEx_pv, dEy_pv, dEz_pv};
  const vec<GF3D2<CCTK_REAL>, 3> gf_E{dEx, dEy, dEz};
  const vec<GF3D2<CCTK_REAL>, 3> gf_dp{dEx_imp_tmp, dEy_imp_tmp, dEz_imp_tmp};
  const vec<GF3D2<CCTK_REAL>, 3> gf_Jbar{Jbar_condx, Jbar_condy, Jbar_condz};
  vect<int, dim> lo, hi;
  grid.box_int<1, 1, 1>(grid.nghostzones, lo, hi);
  const state_fields st = read_state(CCTK_PASS_CTOC);
  const std::vector<amrex::Box> sources = prolongation_source_boxes(grid, saved_prims_radius());
  const amrex::Gpu::AsyncArray<amrex::Box> source_array(sources.data(), sources.size());
  const amrex::Box *const source = source_array.data();
  const int nsource = int(sources.size());
  // Runs the attempts first..last of a cell. Attempt 0 starts from the last recovered state,
  // attempt 1 + n is attempt n of the full chain (imp_params) from the recovery of the stage base.
  // The first that succeeds counts. Returns the first attempt to go on with, or `done`.
  constexpr int done = -1;
  constexpr int last = 14;
  const auto update =
      [=] CCTK_DEVICE(const vect<int, dim> &I, const todo what, const int first, const int end,
                      const int max_iter) CCTK_ATTRIBUTE_ALWAYS_INLINE -> int {
        const vect<int, dim> none{0, 0, 0};
        const PointDesc p =
            grid.point_desc({true, true, true}, I, 0, none, none, none, lo, hi, lo, hi);
        const bool interior = all(p.I >= lo && p.I < hi);
        if (!interior && !solve_ghosts) {
          for (int d = 0; d < 3; ++d)
            gf_dp(d)(p.I) = 0;
          return done;
        }
        cell_state c = st.load(p);
        const metric3 &m = c.m;
        const CCTK_REAL s = m.sqrtg;
        const CCTK_REAL K = h * m.alp * sigma;
        const vec<CCTK_REAL, 3> Es = c.E;
        const bool solves = !c.excised && !(ho && sigma == 0);
        stage_result res;
        res.status = stage_status::failed;
        res.E = Es;
        if (c.excised) {
          res.pv = bh_interior_state(*eos, m, Es, c.B, c.cv.mom, st.rho_BH, st.eps_BH, st.vwlim_BH,
                                     st.drift_vw, st.Ye_atmo);
          res.E = efield_fixed_velocity(m, res.pv.vel, res.pv.w_lor, c.B, Es, K * res.pv.w_lor);
        } else if (solves) {
          const stage_base base{c.cv.dens, c.cv.tau, c.cv.mom, c.cv.dBvec, c.Econs};
          imp_params part{ip.tol, max_iter, true, explicit_stage0, 0, 0, what != todo::try_write};
          if (first == 0)
            res = implicit_stage_solve(m, base, K, part, st.saved_state(p, c), *eos);
          if (res.status == stage_status::failed && end > 0) {
            part.first = first > 0 ? first - 1 : 0;
            part.last = end - 1;
            c2p_fixedE_outcome out;
            res = implicit_stage_solve(m, base, K, part, st.primitives(p, c, out), *eos);
          }
          if (explicit_stage0 && what == todo::write && res.status == stage_status::failed)
            implicit_stage_hold(m, base, K, part, st.saved_state(p, c), *eos, res);
        }
        const bool solved = res.status != stage_status::failed;
        if (solves && (what == todo::tell || (what == todo::try_write && !solved)))
          return solved ? done : last;
        const bool moved = solved || c.excised || (explicit_stage0 && sigma != 0);
        const vec<CCTK_REAL, 3> dE = moved ? c.Econs + s * (res.E - Es) : c.Econs;
        const vec<CCTK_REAL, 3> dp = dE - c.Econs;
        for (int d = 0; d < 3; ++d)
          gf_dp(d)(p.I) = dp(d);
        if (!interior)
          return done;
        // saved_prims keeps the state before the solve where a failed recovery can read it:
        // in this cell, and in the ghosts of a finer level that are interpolated from it.
        const bool may_search = what == todo::write;
        if (((moved && !solved) || is_covered(source, nsource, p.I)) &&
            !st.recover(p, c, nullptr, true, may_search))
          return 0;
        c.E = dE / s;
        if (!st.recover(p, c, solved ? &res.pv : nullptr, false, may_search))
          return 0;
        // No state at the new E: the cell takes that of the solve at held pressure, also as its
        // saved state, which a later recovery that fails falls back to (at fourth order
        // AsterX_Resistive_Con2PrimSolved recovers every cell again).
        if (res.held && st.outcome(p.I) == CCTK_REAL(int(c2p_fixedE_outcome::failed)))
          st.store(p, c.m, res.pv, c.E, true);
        if (solves && res.iters >= ip.max_iter)
          atomics::Add(cnt + cnt_cap_hits, CCTK_INT(1));
        if (solves && !solved) {
          resistive_step_flagged(p.I) += res.held ? flag_bit * (1 + held_shift) : flag_bit;
          atomics::Add(cnt + cnt_flagged, CCTK_INT(1));
          if (res.held)
            atomics::Add(n_held, CCTK_INT(1));
        }
        vec<CCTK_REAL, 3> J{0, 0, 0};
        vec<CCTK_REAL, 3> dr{0, 0, 0};
        if (moved) {
          const vec<CCTK_REAL, 3> &v = res.pv.vel;
          const CCTK_REAL W = res.pv.w_lor;
          const CCTK_REAL lambda = K * W;
          const CCTK_REAL b = 1 / (1 + lambda / (W * W));
          J = (sigma * W / (1 + lambda)) * (Es + cross_up(m, v, c.B) - (b * dot3(m, Es, v)) * v);
          if (relax_rest) {
            const bool theta_c = LOflag(p.I) == 0 || !fb;
            const vec<CCTK_REAL, 3> r([&](int d) ARITH_INLINE {
              return gf_E(d)(p.I) - hofv_cell_avg_Ad(gf_Epv(d), p, theta_c);
            });
            const vec<CCTK_REAL, 3> zero{0, 0, 0};
            dr = efield_fixed_velocity(m, v, W, zero, r, lambda) - r;
            J += (sigma * W / (1 + lambda) / s) * (r - (b * dot3(m, r, v)) * v);
          }
        }
        for (int d = 0; d < 3; ++d) {
          if (!ho)
            gf_E(d)(p.I) = dE(d);
          else if (relax_rest)
            gf_E(d)(p.I) += dr(d);
          gf_Jbar(d)(p.I) += bw * J(d);
        }
        return done;
      };

  // A GPU kernel lasts as long as its slowest cell, and one cell in thousands needs 15 attempts of
  // max_iter iterations. The first kernel therefore lists the cells that take more than a few
  // iterations or a search in the recovery; the second runs the attempts of the former side by
  // side; the third writes both, starting at the attempt that succeeds. Every attempt starts
  // afresh, so the result is that of the plain chain.
  const int few = std::min(6, ip.max_iter);
  amrex::Gpu::AsyncVector<open_cell> list(prod(grid.tmax - grid.tmin));
  amrex::Gpu::Buffer<int> count({0});
  open_cell *const open = list.data();
  int *const nopen = count.data();
  grid.loop_all_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const int a = update(p.I, todo::try_write, 0, 0, few);
        if (a != done)
          open[atomics::Add(nopen, 1)] = {p.I, a};
      });
  const int n = *count.copyToHost();
  amrex::ParallelFor(n * last, [=] CCTK_DEVICE(const int i) CCTK_ATTRIBUTE_ALWAYS_INLINE {
    open_cell &cell = open[i / last];
    const int a = i % last;
    if (a < cell.attempt && update(cell.I, todo::tell, a, a, ip.max_iter) == done)
      atomics::Min(&cell.attempt, a);
  });
  amrex::ParallelFor(n, [=] CCTK_DEVICE(const int i) CCTK_ATTRIBUTE_ALWAYS_INLINE {
    update(open[i].I, todo::write, open[i].attempt, last, ip.max_iter);
  });
}

// The solve has written the increment everywhere. Its ghosts are exchanged; behind a face with
// neither a symmetry nor a CarpetX boundary condition the values of the solve stay.
extern "C" void AsterX_Resistive_SyncIncrement(CCTK_ARGUMENTS) {
  static const int gi = CCTK_GroupIndex("AsterX::dEvec_imp_tmp");
  using LevelData = CarpetX::GHExt::PatchData::LevelData;
  CarpetX::active_levels->loop_serially([&](const LevelData &leveldata) {
    for (auto &valid : leveldata.groupdata.at(gi)->valid.at(0))
      valid.set_ghosts(false, []() { return "AsterX_Resistive_SyncIncrement: to be exchanged"; });
  });
  CCTK_SyncGroupsByDirI(cctkGH, 1, &gi, nullptr); // the version for subcycling where that is on
}

// (e5) under use_ho_fv: the averages take A_d of the increment.
extern "C" void AsterX_Resistive_ImplicitStep_Write(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_ImplicitStep_Write;
  DECLARE_CCTK_PARAMETERS;
  const bool fb = shock_pv_fallback;
  const vec<GF3D2<const CCTK_REAL>, 3> dp{dEx_imp_tmp, dEy_imp_tmp, dEz_imp_tmp};
  const vec<GF3D2<CCTK_REAL>, 3> E{dEx, dEy, dEz};
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const bool theta_c = LOflag(p.I) == 0 || !fb;
        for (int d = 0; d < 3; ++d) {
          const CCTK_REAL a = hofv_cell_avg_Ad(dp(d), p, theta_c);
          if (a != 0)
            E(d)(p.I) += a;
        }
      });
}

// Stage diagnostic (debug_mode = yes) on the stage base that an implicit solve is about to read.
//   excursion: max of |E + v x B| / max(|E|, |B|), the distance of the base field from the ideal
//     field at the seed velocity; excursion_abs and field_scale: max of its two parts;
//   inadmissible: cells whose base fails the pre-check of the solve (stage_base_admissible);
//   no_ideal_root: of those, the cells where the ideal-MHD recovery of the totals also fails,
//     which the solve sends to its last resort without a Newton attempt;
//   base_c2p_failed / base_c2p_adjusted: outcomes of the recovery on the stage base; -1 where
//     imex_stage_base_poststep = "light" runs none.
// Excised cells are left out. StageDiagReport reduces and prints one line per stage.
namespace {
enum stage_diag_slot : int { sd_exc, sd_exc_abs, sd_scale, sd_inadm, sd_noideal, sd_c2p, sd_n = 7 };
CCTK_REAL *stage_diag_acc() { return device_slots<stage_diag_slot, CCTK_REAL, sd_n>(); }
} // namespace

extern "C" void AsterX_Resistive_StageDiag(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_StageDiag;
  DECLARE_CCTK_PARAMETERS;
  const CCTK_REAL sigma = conductivity(conductivity_sigma);
  const CCTK_REAL h = CCTK_DELTA_TIME;
  const imp_params ip{resistive_imp_tol, int(resistive_imp_max_iter), true,
                      ODESolvers_IMEXImplicitDiagonal(0) == 0};
  const auto *const eos = EOSX::global_eos_3p_ig;
  const CCTK_REAL kg = (eos->gamma - 1) / eos->gamma;
  CCTK_REAL *const a = stage_diag_acc();
  const state_fields st = read_state(CCTK_PASS_CTOC);
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const cell_state c = st.load(p);
        if (c.excised)
          return;
        const metric3 &m = c.m;
        const CCTK_REAL s = m.sqrtg;
        const prim_vars seed = st.prims(p);
        const vec<CCTK_REAL, 3> d = c.E + cross_up(m, seed.vel, c.B);
        const CCTK_REAL E2 = dot3(m, c.E, c.E);
        const CCTK_REAL scale = std::sqrt(std::fmax(E2, dot3(m, c.B, c.B)));
        const CCTK_REAL dn = std::sqrt(dot3(m, d, d));
        if (scale > 0)
          atomics::Max(a + sd_exc, dn / scale);
        atomics::Max(a + sd_exc_abs, dn);
        atomics::Max(a + sd_scale, scale);
        const stage_problem pb{c.cv.dens / s, (c.cv.tau + c.cv.dens) / s, c.cv.mom / s, c.B, c.E,
                               h * m.alp * sigma, kg};
        const stage_point pt_seed = stage_eval(m, pb, seed.w_lor * seed.vel);
        if (!stage_base_admissible(m, pb, ip, pt_seed)) {
          atomics::Add(a + sd_inadm, CCTK_REAL(1));
          prim_vars pv = seed;
          cons_vars cv(c.cv.dens, c.cv.mom, c.cv.tau, c.cv.dens * seed.Ye, 0, c.cv.dBvec);
          const atmosphere no_atmo(0, 0, seed.Ye, 0, 0, 0, 0);
          if (!ideal_solver_call(0, *eos, no_atmo, ip.max_iter, ip.tol, m, pv, cv))
            atomics::Add(a + sd_noideal, CCTK_REAL(1));
        }
        const int out = int(resistive_c2p_outcome(p.I));
        if (out > 0) // sd_c2p: failed, sd_c2p + 1: adjusted
          atomics::Add(a + sd_c2p + (out == int(c2p_fixedE_outcome::adjusted)), CCTK_REAL(1));
      });
}

extern "C" void AsterX_Resistive_StageDiagReport(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_StageDiagReport;
  amrex::Gpu::streamSynchronize();
  CCTK_REAL *const a = stage_diag_acc();
  MPI_Allreduce(MPI_IN_PLACE, a, sd_inadm, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, a + sd_inadm, sd_n - sd_inadm, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  int type;
  const void *const base = CCTK_ParameterGet("imex_stage_base_poststep", "ODESolvers", &type);
  const bool light = CCTK_EQUALS(*static_cast<const char *const *>(base), "light");
  CCTK_VINFO("RESISTIVE-STAGEDIAG it=%d stage=%d base=%s excursion=%.6e excursion_abs=%.6e "
             "field_scale=%.6e inadmissible=%lld no_ideal_root=%lld base_c2p_failed=%lld "
             "base_c2p_adjusted=%lld",
             int(cctk_iteration), int(*resistive_imex_stage), light ? "light" : "full",
             double(a[sd_exc]), double(a[sd_exc_abs]), double(a[sd_scale]), (long long)a[sd_inadm],
             (long long)a[sd_noideal], light ? -1LL : (long long)a[sd_c2p],
             light ? -1LL : (long long)a[sd_c2p + 1]);
  std::fill(a, a + sd_n, 0);
}

// Reduces, prints and clears the stage counters; returns the number of flagged cells. adjusted
// counts the recoveries since the last such line.
long long Resistive::report_counters(const int it, const int stage, const int after_repair) {
  amrex::Gpu::streamSynchronize();
  CCTK_INT *const cnt = stage_counters();
  long long n[n_counters];
  for (int i = 0; i < n_counters; ++i) {
    n[i] = cnt[i];
    cnt[i] = 0;
  }
  MPI_Allreduce(MPI_IN_PLACE, n, n_counters, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
  CCTK_VINFO("RESISTIVE-COUNTERS it=%d stage=%d flagged=%lld adjusted=%lld cap_hits=%lld "
             "after_repair=%d",
             it, stage, n[cnt_flagged], n[cnt_adjusted], n[cnt_cap_hits], after_repair);
  long long held = *held_counter();
  *held_counter() = 0;
  MPI_Allreduce(MPI_IN_PLACE, &held, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
  if (held > 0)
    CCTK_VINFO("RESISTIVE-HELD it=%d stage=%d held=%lld", it, stage, held);
  return n[cnt_flagged];
}

// (OPTIONS: global, last in each group): report the counters, stop on a failure under
// resistive_imp_fallback = "abort", advance the stage index. after_repair is the value from the
// last end-of-step repair.
extern "C" void AsterX_Resistive_AdvanceStage(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_AdvanceStage;
  DECLARE_CCTK_PARAMETERS;
  const long long flagged =
      report_counters(cctk_iteration, *resistive_imex_stage, *resistive_nflag_after_repair);
  if (CCTK_EQUALS(resistive_imp_fallback, "abort") && flagged > 0)
    CCTK_VERROR("RESISTIVE-RECOVERY-FAILED: %lld cells failed the implicit stage solve at "
                "iteration %d stage %d",
                flagged, int(cctk_iteration), int(*resistive_imex_stage));
  *resistive_imex_stage += 1;
}

} // namespace AsterX

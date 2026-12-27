// Implicit-stage schedule routines
// (CCTK_PRESTEP, ODESolvers_ImplicitRHS, ODESolvers_ImplicitStep); equation set (b8), (c5),
// (c8); stage counters reported in the RESISTIVE-COUNTERS line.
// Second order, derived charge. The evolved-charge steps and the HOFV arm are in other files.

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <driver.hxx>
#include <loop_device.hxx>

#include <AMReX_Arena.H>
#include <AMReX_Gpu.H>
#include <mpi.h>

#include "../hofv_options.hxx"
#include "resistive_grid.hxx"
#include "resistive_implicit.hxx"
#include "setup_eos.hxx"

namespace AsterX {
using namespace Loop;
using namespace Resistive;

CCTK_INT *Resistive::stage_counters() {
  static CCTK_INT *const c = [] {
    auto *p = static_cast<CCTK_INT *>(
        amrex::The_Managed_Arena()->alloc(n_counters * sizeof(CCTK_INT)));
    for (int i = 0; i < n_counters; ++i)
      p[i] = 0;
    return p;
  }();
  return c;
}

namespace {
// Tableau facts of ODESolvers::method are read from ODESolvers (aliased functions of
// ODESolvers/interface.ccl, gpu4 ledger K003) instead of being copied here. The stage index
// m is resistive_imex_stage. The weight b_imp[m] can be negative (ARK436L2SA: b_imp[4] =
// -2260/8211); nothing below assumes a sign. Host-side calls only, never inside a kernel.
CCTK_REAL b_imp_weight(const int m) {
  const int ns = ODESolvers_IMEXNumStages();
  if (m < 0 || m >= ns)
    CCTK_VERROR("resistive_imex_stage = %d outside the %d stages of the ODESolvers method", m, ns);
  return ODESolvers_IMEXImplicitWeight(m);
}

// The driver calls ODESolvers_ImplicitRHS for a stage with a_imp[m][m] = 0 and
// ODESolvers_ImplicitStep for any other. The two schedule groups hold the matching
// resistive routines, so a stage reaching the wrong one means the tableau and the schedule
// disagree.
void require_stage_kind(const char *const who, const int m, const bool explicit_stage) {
  const bool is_explicit = ODESolvers_IMEXImplicitDiagonal(m) == 0;
  if (is_explicit != explicit_stage)
    CCTK_VERROR("%s called at stage %d, whose implicit diagonal a_imp[%d][%d] = %.17g makes it an %s stage",
                who, m, m, m, double(ODESolvers_IMEXImplicitDiagonal(m)),
                is_explicit ? "explicit" : "implicit");
}

} // namespace

// Jbar_cond restarts each step; resistive_step_flagged holds this step's stages.
extern "C" void AsterX_Resistive_PreStep(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_PreStep;
  grid.loop_all_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        Jbar_condx(p.I) = 0;
        Jbar_condy(p.I) = 0;
        Jbar_condz(p.I) = 0;
        resistive_step_flagged(p.I) = 0;
      });
}

extern "C" void AsterX_Resistive_ResetStage(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_ResetStage;
  *resistive_imex_stage = 0;
}

// The counters are checkpoint="no" scalars set in INITIAL, which a recovery skips.
extern "C" void AsterX_Resistive_ResetCounters(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_ResetCounters;
  *resistive_nflag_stage = 0;
  *resistive_nflag_after_repair = 0;
}

// Row 272, (c8): the source dEvec_rhs = -alpha s sigma W r of a stage with a_imp[m][m] = 0
// (the first, explicit stage of IMEX42L and ARK436L2SA) at the stage state, and
// Jbar_cond += b_imp[m] W sigma r (b8).
extern "C" void AsterX_Resistive_ImplicitRHS_Eval(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_ImplicitRHS_Eval;
  DECLARE_CCTK_PARAMETERS;
  const CCTK_REAL sigma = conductivity(conductivity_sigma);
  require_stage_kind("AsterX_Resistive_ImplicitRHS_Eval", *resistive_imex_stage, true);
  const CCTK_REAL bw = b_imp_weight(*resistive_imex_stage);
  const vec<GF3D2<const CCTK_REAL>, 3> gf_beta{betax, betay, betaz};
  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const int mio = metric_order(); // gpu4 E2 (S3)
  // (e8), D d: under HOFV, R at the point values of the cell and its six neighbours, then A_d.
  const bool ho = use_ho_fv, fb = shock_pv_fallback;
  const vec<GF3D2<const CCTK_REAL>, 3> gf_E = ho ? vec<GF3D2<const CCTK_REAL>, 3>{cgf(dEx_pv), cgf(dEy_pv), cgf(dEz_pv)}
                                                 : vec<GF3D2<const CCTK_REAL>, 3>{cgf(dEx), cgf(dEy), cgf(dEz)};
  const vec<GF3D2<const CCTK_REAL>, 3> gf_Eavg{cgf(dEx), cgf(dEy), cgf(dEz)};
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const metric3 m = cell_metric(alp, gf_beta, gf_g, p, mio);
        const vec<CCTK_REAL, 3> v{velx(p.I), vely(p.I), velz(p.I)};
        const CCTK_REAL W = w_lorentz(p.I);
        const em_state em{vec<CCTK_REAL, 3>{gf_E(0)(p.I), gf_E(1)(p.I), gf_E(2)(p.I)} / m.sqrtg,
                          vec<CCTK_REAL, 3>{dBx(p.I), dBy(p.I), dBz(p.I)} / m.sqrtg};
        vec<CCTK_REAL, 3> R = implicit_rhs_E(m, v, W, sigma, em);
        if (ho && (LOflag(p.I) == 0 || !fb)) {
          vec<CCTK_REAL, 3> lap{0, 0, 0};
          for (int n = 0; n < 6; ++n) {
            PointDesc q = p;
            q.I = p.I + (n % 2 ? 1 : -1) * p.DI[n / 2];
            const metric3 mq = cell_metric(alp, gf_beta, gf_g, q, mio);
            const em_state eq{vec<CCTK_REAL, 3>{gf_E(0)(q.I), gf_E(1)(q.I), gf_E(2)(q.I)} / mq.sqrtg,
                              vec<CCTK_REAL, 3>{dBx(q.I), dBy(q.I), dBz(q.I)} / mq.sqrtg};
            lap += implicit_rhs_E(mq, vec<CCTK_REAL, 3>{velx(q.I), vely(q.I), velz(q.I)},
                                  w_lorentz(q.I), sigma, eq) - R;
          }
          R += lap / 24; // (e1)
        }
        vec<CCTK_REAL, 3> J = conduction_current(m, v, W, sigma, em);
        if (ho) {
          // The rest r = calE - A_d(calE_pv) that the point values leave out: the linear part
          // (B = 0) of the same source (see AsterX_Resistive_ImplicitStep_Solve).
          const bool theta_c = LOflag(p.I) == 0 || !fb;
          vec<CCTK_REAL, 3> r;
          for (int c = 0; c < 3; ++c)
            r(c) = (gf_Eavg(c)(p.I) - hofv_cell_avg_Ad(gf_E(c), p, theta_c)) / m.sqrtg;
          const em_state er{r, vec<CCTK_REAL, 3>{0, 0, 0}};
          R += implicit_rhs_E(m, v, W, sigma, er);
          J += conduction_current(m, v, W, sigma, er);
        }
        dExrhs(p.I) = R(0);
        dEyrhs(p.I) = R(1);
        dEzrhs(p.I) = R(2);
        Jbar_condx(p.I) += bw * J(0);
        Jbar_condy(p.I) += bw * J(1);
        Jbar_condz(p.I) += bw * J(2);
      });
}

// (c5)-(d7): solve the stage with K = h alpha sigma, h = cctk_delta_time
// (ODESolvers sets it to a_ii dt here), and write calE = calE_* + s (E - E_*). A failed
// cell gets bit 2^m in resistive_step_flagged and is counted. It keeps calE_*, except
// under methods with an explicit stage 0 (a_imp[0][0] == 0, i.e. IMEX42L and ARK436L2SA),
// where it takes the frozen-velocity (c6) field (see explicit_stage0 below).
// Jbar_cond += b_imp[m] sigma W [E_* + v x B - b v (E_*.v)] / (1 + lambda), lambda =
// K W, b = 1/(1 + lambda/W^2): the closed form of -(E - E_*)/(alpha h) (b8).
//
// HOFV with a_imp[0][0] == 0 (IMEX42L, ARK436L2SA): the point values are a truncated
// inverse of A_d. After n = n_conspv_iters passes the base satisfies
//   calE_* = A_d(calE_*,pv) + r,   |r| <= eps^(n+1) |calE_*|,
// with eps = 1/3 (2D) or 1/2 (3D) at the grid frequency. The solve sees calE_*,pv only, so
// r would keep its value while the rest of calE_* relaxes. The explicit stage 0 puts a term
// of size sigma dt |E + v x B| into calE_*, so r reaches the next step multiplied by about
// eps^(n+1) sigma dt and grows without bound once that exceeds 1 (2D, n = 5: sigma dt of
// about 1e3). r therefore takes the linear part of the same implicit solve at the solved
// velocity, r -> (c6)(E_* = r, B = 0), with its current in Jbar_cond and Jvec_cc. Stage 0
// has the matching explicit source. The solve splits the cell average into A_d(point values)
// and r, and A_d does not commute with a varying Ohm coefficient, so the stages still differ
// from one linear operator by O(h^2) times r. That leaves a small floor of low order in time
// with n = 1 (KNOWN-LIMITATIONS-resistive.md, section 6). It is not seen with n >= 2.
// IMEX32L has no stage-0 term and is unchanged.
extern "C" void AsterX_Resistive_ImplicitStep_Solve(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_ImplicitStep_Solve;
  DECLARE_CCTK_PARAMETERS;
  const CCTK_REAL sigma = conductivity(conductivity_sigma);
  const CCTK_REAL h = CCTK_DELTA_TIME;
  const int stage = *resistive_imex_stage;
  require_stage_kind("AsterX_Resistive_ImplicitStep_Solve", stage, false);
  const CCTK_REAL bw = b_imp_weight(stage);
  const CCTK_REAL flag_bit = CCTK_REAL(1 << stage);
  // The evolved path also stores the stage current Jvec_cc = -(calE - calE_*)/h for the
  // Qcons update. It is 0 in a failed cell that keeps calE_*; under methods with
  // a_imp[0][0] == 0 a failed cell takes the (c6) field and stores the current of that
  // field.
  const bool evolved = CCTK_EQUALS(resistive_charge_mode, "evolved");
  // Methods with a_imp[0][0] == 0 (IMEX42L, Izquierdo et al. 2022 Table 10; and
  // ARK436L2SA, Kennedy & Carpenter 2003) take the stiff source R_0 explicitly at stage 0.
  // Where the step-start E is off the Ohm relation (the final explicit increment leaves
  // it there; only the implicit part is stiffly accurate), dt R_0 has size sigma dt |r|,
  // and intermediate stage bases calE_* carry it. With
  // g_j = (U^(j) - U_*^(j))/(a_imp[j][j] dt) the implicit source of stage j:
  // - stage 1 holds a_imp[1][0] dt R_0 directly (+(1/4) dt R_0 for both IMEX42L and
  //   ARK436L2SA);
  // - subsequent intermediate bases carry linear combinations of dt R_0 and earlier
  //   dt g_j (e.g. -(1/6) dt R_0 at stage 2 for IMEX42L);
  // - in the final stage base the stage-0 term cancels only if every earlier implicit
  //   stage returns an O(1) state (solved, or the (c6) field below).
  // At fixed v the solved E (c6) weights the part of E_* perpendicular to v by
  // a = 1/(1 + K W) and the part along v by b = 1/(1 + K/W). Two consequences,
  // handled in stage_solve under explicit_stiff_stage0:
  // - the (d7) pre-check judged admissibility at E_* and rejected stages whose solution is
  //   admissible (Balsara 1, 50 cells, conductivity 1e6);
  // - a cell whose stage has no admissible solution (cold atmosphere falling onto a star,
  //   kinetic energy above its total energy) kept calE_*. A stage that keeps its base
  //   has g_j = 0, so nothing cancelled the stage-0 term: a fraction of dt R_0 reached
  //   the end of the step, and the next stage 0 multiplied it by about sigma dt per step
  //   until the run stopped (TOV star, Z4cow).
  //   Such a cell now takes the frozen-velocity (c6) field, written like a solved one, and
  //   is still flagged and counted.
  // Methods with a_imp[0][0] != 0 (IMEX32L) leave explicit_stiff_stage0 false and are
  // unchanged bit for bit.
  const bool explicit_stage0 = ODESolvers_IMEXImplicitDiagonal(0) == 0;
  const imp_params ip{resistive_imp_tol, int(resistive_imp_max_iter),
                      true, explicit_stage0};
  const auto *const eos = EOSX::global_eos_3p_ig;
  CCTK_INT *const cnt = stage_counters();
  const vec<GF3D2<const CCTK_REAL>, 3> gf_beta{betax, betay, betaz};
  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const int mio = metric_order(); // gpu4 E2 (S3)
  // (e4)-(e6): under HOFV the base is the point values and the stage increment delta p goes
  // to dEvec_imp_tmp only (AsterX_Resistive_ImplicitStep_Write applies A_d); sigma = 0 skips.
  const bool ho = use_ho_fv, fb = shock_pv_fallback;
  const bool relax_rest = ho && explicit_stage0;
  using GFc = GF3D2<const CCTK_REAL>;
  const vec<GFc, 3> gf_E = ho ? vec<GFc, 3>{cgf(dEx_pv), cgf(dEy_pv), cgf(dEz_pv)}
                              : vec<GFc, 3>{cgf(dEx), cgf(dEy), cgf(dEz)};
  const vec<GFc, 3> gf_Eavg{cgf(dEx), cgf(dEy), cgf(dEz)};
  const vec<GFc, 5> gf_U = ho ? vec<GFc, 5>{cgf(dens_pv), cgf(tau_pv), cgf(momx_pv), cgf(momy_pv), cgf(momz_pv)}
                              : vec<GFc, 5>{cgf(dens), cgf(tau), cgf(momx), cgf(momy), cgf(momz)};
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const metric3 m = cell_metric(alp, gf_beta, gf_g, p, mio);
        const CCTK_REAL s = m.sqrtg;
        const vec<CCTK_REAL, 3> Ecs{gf_E(0)(p.I), gf_E(1)(p.I), gf_E(2)(p.I)};
        const auto keep = [&] {
          dEx_imp_tmp(p.I) = dEy_imp_tmp(p.I) = dEz_imp_tmp(p.I) = 0;
          if (evolved)
            Jccx(p.I) = Jccy(p.I) = Jccz(p.I) = 0;
        };
        if (ho && sigma == 0)
          return keep();
        CCTK_REAL mask_local =
            use_mask ? AsterUtils::calc_avg_v2c(aster_mask_vc, p) : 1.0;
        if (m.alp < alp_thresh)
          mask_local = 0.0;
        const bool excised = excise && (mask_local != 1.0);
        const vec<CCTK_REAL, 3> dB{dBx(p.I), dBy(p.I), dBz(p.I)};
        const CCTK_REAL K = h * m.alp * sigma;
        const vec<CCTK_REAL, 3> Es = Ecs / s;
        vec<CCTK_REAL, 3> E_new, v;
        CCTK_REAL W;
        if (excised) {
          const vec<CCTK_REAL, 3> cv_mom{gf_U(2)(p.I), gf_U(3)(p.I), gf_U(4)(p.I)};
          const prim_vars pv_bh = bh_interior_state(
              *eos, m, Es, dB / s, cv_mom, rho_BH, eps_BH, vwlim_BH, Ye_atmo);
          v = pv_bh.vel;
          W = pv_bh.w_lor;
          E_new = efield_fixed_velocity(m, v, W, dB / s, Es, K * W);
        } else {
          const stage_base base{gf_U(0)(p.I), gf_U(1)(p.I),
                                vec<CCTK_REAL, 3>{gf_U(2)(p.I), gf_U(3)(p.I), gf_U(4)(p.I)}, dB, Ecs};
          const prim_vars seed(rho(p.I), eps(p.I), Ye(p.I), press(p.I), temperature(p.I),
                               entropy(p.I), vec<CCTK_REAL, 3>{velx(p.I), vely(p.I), velz(p.I)},
                               w_lorentz(p.I),
                               vec<CCTK_REAL, 3>{Bvecx(p.I), Bvecy(p.I), Bvecz(p.I)});
          const stage_result res = implicit_stage_solve(m, base, K, ip, seed, *eos);
          if (res.iters >= ip.max_iter)
            atomics::Add(cnt + cnt_cap_hits, CCTK_INT(1));
          if (res.status == stage_status::failed) {
            resistive_step_flagged(p.I) += flag_bit;
            atomics::Add(cnt + cnt_flagged, CCTK_INT(1));
            if (!explicit_stage0)
              return keep();
            // Explicit stage 0 (IMEX42L, ARK436L2SA): res.E is the (c6) field at the seed
            // velocity, res.pv the seed; write it below exactly as a solved stage (calE,
            // Jvec_cc, Jbar_cond).
          }
          E_new = res.E;
          v = res.pv.vel;
          W = res.pv.w_lor;
        }
        const vec<CCTK_REAL, 3> dE = Ecs + s * (E_new - Es);
        const vec<CCTK_REAL, 3> dp = dE - Ecs; // delta p; dE keeps its second-order rounding
        dEx_imp_tmp(p.I) = dp(0);
        dEy_imp_tmp(p.I) = dp(1);
        dEz_imp_tmp(p.I) = dp(2);
        if (!ho) {
          dEx(p.I) = dE(0);
          dEy(p.I) = dE(1);
          dEz(p.I) = dE(2);
        }
        if (evolved) {
          Jccx(p.I) = -(dE(0) - Ecs(0)) / h;
          Jccy(p.I) = -(dE(1) - Ecs(1)) / h;
          Jccz(p.I) = -(dE(2) - Ecs(2)) / h;
        }
        const CCTK_REAL lambda = K * W;
        const CCTK_REAL b = 1 / (1 + lambda / (W * W));
        vec<CCTK_REAL, 3> J =
            (sigma * W / (1 + lambda)) *
            (Es + cross_up(m, v, dB / s) - (b * dot3(m, Es, v)) * v);
        if (relax_rest) {
          // dEvec_pv is set in every ghost cell, so A_d needs no one-sided closure here.
          const bool theta_c = LOflag(p.I) == 0 || !fb;
          vec<CCTK_REAL, 3> r;
          for (int c = 0; c < 3; ++c)
            r(c) = gf_Eavg(c)(p.I) - hofv_cell_avg_Ad(gf_E(c), p, theta_c);
          const vec<CCTK_REAL, 3> dr =
              efield_fixed_velocity(m, v, W, vec<CCTK_REAL, 3>{0, 0, 0}, r, lambda) - r;
          dEx(p.I) += dr(0);
          dEy(p.I) += dr(1);
          dEz(p.I) += dr(2);
          if (evolved) { // ImplicitStep_Write adds the part of delta p
            Jccx(p.I) = -dr(0) / h;
            Jccy(p.I) = -dr(1) / h;
            Jccz(p.I) = -dr(2) / h;
          }
          J += (sigma * W / (1 + lambda) / s) * (r - (b * dot3(m, r, v)) * v);
        }
        Jbar_condx(p.I) += bw * J(0);
        Jbar_condy(p.I) += bw * J(1);
        Jbar_condz(p.I) += bw * J(2);
      });
}

// Stage increment delta p in the first ghost layer of a face with neither a symmetry nor a
// CarpetX boundary condition, where a scheduled routine sets the ghost cells of the state.
// The point values of the stage base come from cell averages that include those ghost cells,
// so A_d(delta p) next to the face undoes that conversion only if the ghost cell takes the
// increment of the same solve. Up to 0.2.1 (then v1.2.1) the increment was extrapolated from the interior
// instead. That left a fixed fraction of an error of calE_* behind: about 0.15 next to one
// such face; where two meet, about 0.3 for an error that is uniform along the edge and about
// 0.4 for one that varies along it. IMEX42L and ARK436L2SA multiply what is left by about
// sigma dt in the next step: such runs stopped within a few steps at large sigma dt.
// The solve follows AsterX_Resistive_ImplicitStep_Solve, also where it fails: delta p = 0
// under methods with an implicit first stage, the (c6) field otherwise. It is not counted (neither
// flagged nor cap_hits). The ghosts are written as scratch and not declared (see outer_scratch in
// resistive_charge_evolved.cxx).
extern "C" void AsterX_Resistive_ImplicitStep_SolveGhosts(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_ImplicitStep_SolveGhosts;
  DECLARE_CCTK_PARAMETERS;
  static const int gi = CCTK_GroupIndex("AsterX::dEvec_imp_tmp");
  const auto &pd = CarpetX::ghext->patchdata.at(grid.patch);
  const auto &gd = *pd.leveldata.at(grid.level).groupdata.at(gi);
  int uncov = 0; // bit 2 d + (1 at the upper face)
  for (int k = 0; k < 6; ++k)
    if (pd.symmetries[k % 2][k / 2] == CarpetX::symmetry_t::none && gd.boundaries[k % 2][k / 2] == CarpetX::boundary_t::none)
      uncov |= 1 << k;
  if (uncov == 0)
    return;
  const CCTK_REAL sigma = conductivity(conductivity_sigma);
  const CCTK_REAL h = CCTK_DELTA_TIME;
  const bool explicit_stage0 = ODESolvers_IMEXImplicitDiagonal(0) == 0;
  const imp_params ip{resistive_imp_tol, int(resistive_imp_max_iter),
                      true, explicit_stage0};
  const auto *const eos = EOSX::global_eos_3p_ig;
  const vec<GF3D2<const CCTK_REAL>, 3> gf_beta{betax, betay, betaz};
  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const int mio = metric_order(); // gpu4 E2 (S3)
  const auto scratch = [](const GF3D2<const CCTK_REAL> &X) {
    return GF3D2<CCTK_REAL>(X.layout, const_cast<CCTK_REAL *>(X.ptr));
  };
  const vec<GF3D2<CCTK_REAL>, 3> dp{scratch(dEx_imp_tmp), scratch(dEy_imp_tmp), scratch(dEz_imp_tmp)};
  grid.loop_bnd_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        int dir = -1, nbnd = 0;
        for (int d = 0; d < 3; ++d)
          if (p.NI[d] != 0) {
            dir = d;
            ++nbnd;
          }
        // A_d reads the face neighbours only.
        if (nbnd != 1 || !(uncov & (1 << (2 * dir + (p.NI[dir] > 0)))) ||
            p.I[dir] != p.I0[dir] + p.NI[dir])
          return;
        if (sigma == 0) {
          for (int c = 0; c < 3; ++c)
            dp(c)(p.I) = 0;
          return;
        }
        const metric3 m = cell_metric(alp, gf_beta, gf_g, p, mio);
        const CCTK_REAL s = m.sqrtg;
        CCTK_REAL mask_local = use_mask ? AsterUtils::calc_avg_v2c(aster_mask_vc, p) : 1.0;
        if (m.alp < alp_thresh)
          mask_local = 0.0;
        const vec<CCTK_REAL, 3> Ecs{dEx_pv(p.I), dEy_pv(p.I), dEz_pv(p.I)};
        const vec<CCTK_REAL, 3> dB{dBx(p.I), dBy(p.I), dBz(p.I)};
        const vec<CCTK_REAL, 3> S{momx_pv(p.I), momy_pv(p.I), momz_pv(p.I)};
        const vec<CCTK_REAL, 3> Es = Ecs / s;
        const CCTK_REAL K = h * m.alp * sigma;
        vec<CCTK_REAL, 3> E_new;
        if (excise && mask_local != 1.0) {
          const prim_vars pv_bh = bh_interior_state(*eos, m, Es, dB / s, S, rho_BH, eps_BH,
                                                    vwlim_BH, Ye_atmo);
          E_new = efield_fixed_velocity(m, pv_bh.vel, pv_bh.w_lor, dB / s, Es, K * pv_bh.w_lor);
        } else {
          const stage_base base{dens_pv(p.I), tau_pv(p.I), S, dB, Ecs};
          const prim_vars seed(rho(p.I), eps(p.I), Ye(p.I), press(p.I), temperature(p.I),
                               entropy(p.I), vec<CCTK_REAL, 3>{velx(p.I), vely(p.I), velz(p.I)},
                               w_lorentz(p.I),
                               vec<CCTK_REAL, 3>{Bvecx(p.I), Bvecy(p.I), Bvecz(p.I)});
          const stage_result res = implicit_stage_solve(m, base, K, ip, seed, *eos);
          E_new = res.status == stage_status::failed && !explicit_stage0 ? Es : res.E;
        }
        for (int c = 0; c < 3; ++c)
          dp(c)(p.I) = s * (E_new(c) - Es(c));
      });
}

// (e5), row 273 under HOFV: calE += A_d(delta p) where that is nonzero; the evolved
// stage current is the cell average -A_d(delta p)/h, plus the current of the relaxed rest
// that the solve stored in Jvec_cc (methods with a_imp[0][0] == 0).
extern "C" void AsterX_Resistive_ImplicitStep_Write(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_ImplicitStep_Write;
  DECLARE_CCTK_PARAMETERS;
  const CCTK_REAL h = CCTK_DELTA_TIME;
  const bool evolved = CCTK_EQUALS(resistive_charge_mode, "evolved"), fb = shock_pv_fallback;
  const vec<GF3D2<const CCTK_REAL>, 3> dp{dEx_imp_tmp, dEy_imp_tmp, dEz_imp_tmp};
  const vec<GF3D2<CCTK_REAL>, 3> E{dEx, dEy, dEz}, J{Jccx, Jccy, Jccz};
  const bool relax_rest = ODESolvers_IMEXImplicitDiagonal(0) == 0;
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const bool theta_c = LOflag(p.I) == 0 || !fb;
        for (int c = 0; c < 3; ++c) {
          const CCTK_REAL a = hofv_cell_avg_Ad(dp(c), p, theta_c);
          if (a != 0)
            E(c)(p.I) += a;
          if (evolved)
            J(c)(p.I) = relax_rest ? J(c)(p.I) - a / h : -a / h;
        }
      });
}

// gpu4 D1 stage diagnostic (debug_mode = yes, DESIGN 3.4, gates T-kick and
// T-2): on the stage base an implicit solve is about to read, before the solve.
//   excursion: max over cells of |E + v x B| / max(|E|, |B|), the distance of the base
//     field from the ideal-Ohm field -v x B at the seed velocity v (HydroBaseX::vel; the
//     previous stage's primitives under imex_stage_base_poststep = "light", the stage
//     base's own recovery under "full"), relative to the field scale of the cell;
//   excursion_abs / field_scale: max over cells of |E + v x B| and of max(|E|, |B|), so
//     that excursion_abs / field_scale is the excursion relative to the global field
//     scale (the per-cell ratio is dominated by cells near zeros of both fields);
//   inadmissible: cells whose base fails the admissibility pre-check of the solve
//     (stage_base_admissible: U_f > sqrt(D^2 + S_f^2) at E_*, or at the seed-velocity
//     field when the method takes its first stage explicitly);
//   no_ideal_root: of those, the cells where the ideal-MHD recovery of the totals also
//     fails, which the solve sends to its last resort without a Newton attempt (K013(2));
//   base_c2p_failed / base_c2p_adjusted: resistive_c2p_outcome of the stage-base
//     recovery under "full" (-1 under "light", which runs no recovery on the base).
// Excised cells are left out of every entry: the solve does not run there.
// Writes nothing on the grid; StageDiagReport reduces and prints one line per stage.
namespace {
enum stage_diag_slot : int { sd_exc = 0, sd_exc_abs, sd_scale, sd_inadm, sd_noideal, sd_c2pfail, sd_c2padj, sd_n };
CCTK_REAL *stage_diag_acc() {
  static CCTK_REAL *const a = [] {
    auto *q = static_cast<CCTK_REAL *>(amrex::The_Managed_Arena()->alloc(sd_n * sizeof(CCTK_REAL)));
    for (int i = 0; i < sd_n; ++i)
      q[i] = 0;
    return q;
  }();
  return a;
}
bool light_stage_base() {
  int type;
  const void *const pp = CCTK_ParameterGet("imex_stage_base_poststep", "ODESolvers", &type);
  return pp && type == PARAMETER_KEYWORD &&
         CCTK_EQUALS(*static_cast<const char *const *>(pp), "light");
}
} // namespace

extern "C" void AsterX_Resistive_StageDiag(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_StageDiag;
  DECLARE_CCTK_PARAMETERS;
  require_stage_kind("AsterX_Resistive_StageDiag", *resistive_imex_stage, false);
  const CCTK_REAL sigma = conductivity(conductivity_sigma);
  const CCTK_REAL h = CCTK_DELTA_TIME;
  const imp_params ip{resistive_imp_tol, int(resistive_imp_max_iter),
                      true,
                      ODESolvers_IMEXImplicitDiagonal(0) == 0};
  const auto *const eos = EOSX::global_eos_3p_ig;
  const CCTK_REAL kg = (eos->gamma - 1) / eos->gamma;
  CCTK_REAL *const a = stage_diag_acc();
  const vec<GF3D2<const CCTK_REAL>, 3> gf_beta{betax, betay, betaz};
  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const int mio = metric_order(); // gpu4 E2 (S3)
  const bool ho = use_ho_fv;
  using GFc = GF3D2<const CCTK_REAL>;
  const vec<GFc, 3> gf_E = ho ? vec<GFc, 3>{cgf(dEx_pv), cgf(dEy_pv), cgf(dEz_pv)}
                              : vec<GFc, 3>{cgf(dEx), cgf(dEy), cgf(dEz)};
  const vec<GFc, 5> gf_U = ho ? vec<GFc, 5>{cgf(dens_pv), cgf(tau_pv), cgf(momx_pv), cgf(momy_pv), cgf(momz_pv)}
                              : vec<GFc, 5>{cgf(dens), cgf(tau), cgf(momx), cgf(momy), cgf(momz)};
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const metric3 m = cell_metric(alp, gf_beta, gf_g, p, mio);
        if (excise && (m.alp < alp_thresh ||
                       (use_mask && AsterUtils::calc_avg_v2c(aster_mask_vc, p) != 1.0)))
          return;
        const CCTK_REAL s = m.sqrtg;
        const vec<CCTK_REAL, 3> E{gf_E(0)(p.I) / s, gf_E(1)(p.I) / s, gf_E(2)(p.I) / s};
        const vec<CCTK_REAL, 3> B{dBx(p.I) / s, dBy(p.I) / s, dBz(p.I) / s};
        const prim_vars seed(rho(p.I), eps(p.I), Ye(p.I), press(p.I), temperature(p.I),
                             entropy(p.I), vec<CCTK_REAL, 3>{velx(p.I), vely(p.I), velz(p.I)},
                             w_lorentz(p.I),
                             vec<CCTK_REAL, 3>{Bvecx(p.I), Bvecy(p.I), Bvecz(p.I)});
        const vec<CCTK_REAL, 3> d = E + cross_up(m, seed.vel, B);
        const CCTK_REAL scale = std::fmax(std::sqrt(dot3(m, E, E)), std::sqrt(dot3(m, B, B)));
        const CCTK_REAL dn = std::sqrt(dot3(m, d, d));
        if (scale > 0)
          atomics::Max(a + sd_exc, dn / scale);
        atomics::Max(a + sd_exc_abs, dn);
        atomics::Max(a + sd_scale, scale);
        // The pre-check of stage_solve (resistive_implicit.hxx), on the same base.
        const stage_problem pb{gf_U(0)(p.I) / s, (gf_U(1)(p.I) + gf_U(0)(p.I)) / s,
                               vec<CCTK_REAL, 3>{gf_U(2)(p.I), gf_U(3)(p.I), gf_U(4)(p.I)} / s,
                               B, E, h * m.alp * sigma, kg};
        stage_point pt_seed;
        if (ip.explicit_stiff_stage0)
          pt_seed = stage_eval(m, pb, seed.w_lor * seed.vel);
        if (!stage_base_admissible(m, pb, ip, pt_seed)) {
          atomics::Add(a + sd_inadm, CCTK_REAL(1));
          prim_vars pv = seed;
          cons_vars cv(s * pb.D, s * pb.S, s * (pb.U_tot - pb.D), s * pb.D * seed.Ye, 0,
                       s * pb.B);
          const atmosphere no_atmo(0, 0, seed.Ye, 0, 0, 0, 0);
          if (!ideal_solver_call(0, *eos, no_atmo, ip.max_iter, ip.tol, m, pv, cv))
            atomics::Add(a + sd_noideal, CCTK_REAL(1));
        }
        const int out = int(resistive_c2p_outcome(p.I));
        if (out == int(c2p_fixedE_outcome::failed))
          atomics::Add(a + sd_c2pfail, CCTK_REAL(1));
        else if (out == int(c2p_fixedE_outcome::adjusted))
          atomics::Add(a + sd_c2padj, CCTK_REAL(1));
      });
}

extern "C" void AsterX_Resistive_StageDiagReport(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_StageDiagReport;
  amrex::Gpu::streamSynchronize();
  CCTK_REAL *const a = stage_diag_acc();
  CCTK_REAL mx[3] = {a[sd_exc], a[sd_exc_abs], a[sd_scale]},
            loc[4] = {a[sd_inadm], a[sd_noideal], a[sd_c2pfail], a[sd_c2padj]}, sum[4];
  MPI_Allreduce(MPI_IN_PLACE, mx, 3, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  MPI_Allreduce(loc, sum, 4, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  const bool light = light_stage_base();
  CCTK_VINFO("RESISTIVE-STAGEDIAG it=%d stage=%d base=%s excursion=%.6e excursion_abs=%.6e "
             "field_scale=%.6e inadmissible=%lld no_ideal_root=%lld base_c2p_failed=%lld "
             "base_c2p_adjusted=%lld",
             int(cctk_iteration), int(*resistive_imex_stage), light ? "light" : "full",
             double(mx[0]), double(mx[1]), double(mx[2]), (long long)sum[0], (long long)sum[1],
             light ? -1LL : (long long)sum[2], light ? -1LL : (long long)sum[3]);
  for (int i = 0; i < sd_n; ++i)
    a[i] = 0;
}

// (OPTIONS: global, last in each group): reduce the stage counters over MPI,
// publish resistive_nflag_stage, print RESISTIVE-COUNTERS, stop on a failure under
// resistive_imp_fallback = "abort" (RESISTIVE-RECOVERY-FAILED), reset the counters
// and advance resistive_imex_stage. adjusted counts the con2prim outcomes since the last
// counters line; after_repair is the value from the last end-of-step repair.
extern "C" void AsterX_Resistive_AdvanceStage(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_AdvanceStage;
  DECLARE_CCTK_PARAMETERS;
  amrex::Gpu::streamSynchronize();
  CCTK_INT *const cnt = stage_counters();
  long long local[n_counters], global[n_counters];
  for (int i = 0; i < n_counters; ++i)
    local[i] = cnt[i];
  MPI_Allreduce(local, global, n_counters, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
  *resistive_nflag_stage = CCTK_INT(global[cnt_flagged]);
  CCTK_VINFO("RESISTIVE-COUNTERS it=%d stage=%d flagged=%lld adjusted=%lld cap_hits=%lld "
             "after_repair=%d",
             int(cctk_iteration), int(*resistive_imex_stage), global[cnt_flagged],
             global[cnt_adjusted], global[cnt_cap_hits], int(*resistive_nflag_after_repair));
  if (CCTK_EQUALS(resistive_imp_fallback, "abort") && global[cnt_flagged] > 0)
    CCTK_VERROR("RESISTIVE-RECOVERY-FAILED: %lld cells failed the implicit stage solve at "
                "iteration %d stage %d",
                global[cnt_flagged], int(cctk_iteration), int(*resistive_imex_stage));
  for (int i = 0; i < n_counters; ++i)
    cnt[i] = 0;
  *resistive_imex_stage += 1;
}

} // namespace AsterX

// End-of-step, regrid and restrict repair (PostGridRepair, and
// the EndOfStepRepair group, whose kernel is RepairCells). The atmosphere reset keeps E and B; a fail streak is counted;
// the repair has five steps with no recovery after the reset; counters and a repair log are kept.
// Under use_ho_fv the kernel acts on the point values and RepairApplyHO carries the change to the
// averages. One group (kernel, report, outer BC,
// Tmunu refresh) is scheduled at the end of step ("final"), regrid and restrict; SetRepairMode,
// scheduled directly in each bin ahead of the group, records which one runs (a routine inside a
// group only sees the group name as its "where").

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>
#include <cctk_Schedule.h>

#include <loop_device.hxx>

#include <AMReX_Arena.H>
#include <AMReX_Gpu.H>
#include <mpi.h>

#include <cstring>
#include <vector>

#include <driver.hxx>

#include "../hofv_options.hxx"
#include "resistive_c2p.hxx"
#include "resistive_grid.hxx"
#include "resistive_implicit.hxx"
#include "setup_eos.hxx"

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
  k_n
};

CCTK_REAL *acc() {
  static CCTK_REAL *const a = [] {
    auto *p = static_cast<CCTK_REAL *>(
        amrex::The_Managed_Arena()->alloc(k_n * sizeof(CCTK_REAL)));
    memset(p, 0, k_n * sizeof(CCTK_REAL));
    return p;
  }();
  return a;
}

// The interior cells of this tile that a finer level covers, as boxes of local cell indices. The
// boxes of the next finer level are those of the grid as it is now, so nothing has to be
// refreshed after a regrid or a recovery; every process knows all of them.
std::vector<amrex::Box> covered_boxes(const GridDescBase &grid) {
  std::vector<amrex::Box> boxes;
  const auto &levels = CarpetX::ghext->patchdata.at(grid.patch).leveldata;
  if (grid.level + 1 >= int(levels.size()))
    return boxes;
  vect<int, dim> imin, imax;
  grid.box_int<1, 1, 1>(grid.nghostzones, imin, imax);
  const vect<int, dim> org = grid.lbnd - grid.nghostzones; // global index of local cell 0
  const amrex::IntVect off(org[0], org[1], org[2]);
  const amrex::Box tile(off + amrex::IntVect(imin[0], imin[1], imin[2]),
                        off + amrex::IntVect(imax[0] - 1, imax[1] - 1, imax[2] - 1));
  const amrex::IntVect ratio(2, 2, 2); // as in CarpetX
  for (const auto &isect :
       amrex::coarsen(levels.at(grid.level + 1).fab->boxArray(), ratio).intersections(tile))
    boxes.push_back(amrex::shift(isect.second, -off));
  return boxes;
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
  const vec<CCTK_REAL, 3> dS = Un.S_lo - c0.mom;
  atomics::Add(a + k_ncap, CCTK_REAL(1));
  atomics::Add(a + k_cD, (Un.D - c0.dens) * dV);
  atomics::Add(a + k_cT, (Un.tau - c0.tau) * dV);
  atomics::Add(a + k_cSx, dS(0) * dV);
  atomics::Add(a + k_cSy, dS(1) * dV);
  atomics::Add(a + k_cSz, dS(2) * dV);
  U(0)(I) = Un.D;
  U(4)(I) = Un.tau;
  U(1)(I) = Un.S_lo(0);
  U(2)(I) = Un.S_lo(1);
  U(3)(I) = Un.S_lo(2);
  U(5)(I) = Un.D * pv.Ye;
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
  const auto *const eos_1p = EOSX::global_eos_1p_poly;
  const auto *const eos_3p = EOSX::global_eos_3p_ig;
  const vec<GF3D2<const CCTK_REAL>, 3> gf_beta{betax, betay, betaz};
  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const int mio = metric_order(); // gpu4 E2 (S3)
  // E06, (e13): under HOFV the repair reads and resets the point values (DEnt_pv included);
  // AsterX_Resistive_RepairApplyHO carries the change to the averages. dEvec is never written.
  const bool ho = use_ho_fv;
  using GFr = GF3D2<CCTK_REAL>;
  const vec<GFr, 7> U = ho ? vec<GFr, 7>{dens_pv, momx_pv, momy_pv, momz_pv, tau_pv, DYe_pv, DEnt_pv}
                           : vec<GFr, 7>{dens, momx, momy, momz, tau, DYe, DEnt};
  const vec<GF3D2<const CCTK_REAL>, 3> gE = ho ? vec<GF3D2<const CCTK_REAL>, 3>{cgf(dEx_pv), cgf(dEy_pv), cgf(dEz_pv)}
                                               : vec<GF3D2<const CCTK_REAL>, 3>{cgf(dEx), cgf(dEy), cgf(dEz)};
  // The magnetization cap is on iff either resistive ceiling is below 1e100.
  // Every statement it adds below sits in a cap_on branch.
  const bool cap_on = resistive_sigma_max < 1e100 || resistive_inv_beta_max < 1e100;
  const CCTK_REAL cap_sigma = resistive_sigma_max, cap_ibeta = resistive_inv_beta_max;
  // A covered cell starts at -1, so that the kernel leaves 0 there, whether it fails or not.
  if (mode == m_final)
    for (const amrex::Box &box : covered_boxes(grid))
      amrex::ParallelFor(box, [=] CCTK_DEVICE(int i, int j, int k) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        resistive_fail_streak(i, j, k) = -1;
      });
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const metric3 m = cell_metric(alp, gf_beta, gf_g, p, mio);
        const CCTK_REAL s = m.sqrtg, dV = p.dx * p.dy * p.dz;
        CCTK_REAL mask_local =
            use_mask ? AsterUtils::calc_avg_v2c(aster_mask_vc, p) : 1.0;
        if (m.alp < alp_thresh)
          mask_local = 0.0;
        if (excise && mask_local != 1.0) {
          const vec<CCTK_REAL, 3> E{gE(0)(p.I) / s, gE(1)(p.I) / s, gE(2)(p.I) / s};
          const vec<CCTK_REAL, 3> B{dBx(p.I) / s, dBy(p.I) / s, dBz(p.I) / s};
          const vec<CCTK_REAL, 3> cv_mom{U(1)(p.I), U(2)(p.I), U(3)(p.I)};
          prim_vars pv = bh_interior_state(*eos_3p, m, E, B, cv_mom, rho_BH, eps_BH,
                                           vwlim_BH, Ye_atmo);
          const face_state Un = cons_state(m, pv, em_state{E, B});
          U(0)(p.I) = Un.D;
          U(4)(p.I) = Un.tau;
          U(1)(p.I) = Un.S_lo(0);
          U(2)(p.I) = Un.S_lo(1);
          U(3)(p.I) = Un.S_lo(2);
          U(5)(p.I) = Un.D * pv.Ye;
          U(6)(p.I) = Un.D * pv.entropy;
          CCTK_REAL Ex, Ey, Ez;
          pv.scatter(rho(p.I), eps(p.I), Ye(p.I), press(p.I), temperature(p.I),
                     entropy(p.I), velx(p.I), vely(p.I), velz(p.I), pv.w_lor,
                     Bvecx(p.I), Bvecy(p.I), Bvecz(p.I), Ex, Ey, Ez);
          const CCTK_REAL W = pv.w_lor,
                          hW2 = (pv.rho * (1 + pv.eps) + pv.press) * W * W;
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
          w_lorentz(p.I) = W;
          const CCTK_REAL B2 = dot3(m, pv.Bvec, pv.Bvec);
          B_norm(p.I) = sqrt(B2);
          b2small(p.I) = comoving_b2(m, W, pv.vel, em_state{E, B});
          con2prim_flag(p.I) = 0;
          resistive_c2p_outcome(p.I) = CCTK_REAL(int(c2p_fixedE_outcome::adjusted));
          if (mode == m_final)
            resistive_fail_streak(p.I) = 0;
          return;
        }
        const int out0 = int(resistive_c2p_outcome(p.I));
        const int sflag = int(resistive_step_flagged(p.I));
        const atmosphere atmo = graded_atmosphere(
            eos_1p, eos_3p, sqrt(p.x * p.x + p.y * p.y + p.z * p.z), r_atmo, rho_abs_min,
            n_rho_atmo, thermal_eos_atmo, use_press_atmo, p_atmo, n_press_atmo, t_atmo,
            n_temp_atmo, Ye_atmo, atmo_tol);
        const bool below = U(0)(p.I) <= s * atmo.rho_cut;
        // An adjusted recovery that published atmosphere primitives above the D cut
        // still carries the old totals; repair it so the reset below rebuilds them.
        const bool atmo0 =
            out0 == int(c2p_fixedE_outcome::adjusted) && rho(p.I) <= atmo.rho_cut;
        const bool need = below ? out0 != 0
                                : out0 == int(c2p_fixedE_outcome::failed) || atmo0 ||
                                      (mode == m_final && sflag > 0);
        const vec<CCTK_REAL, 3> E{gE(0)(p.I) / s, gE(1)(p.I) / s, gE(2)(p.I) / s};
        const vec<CCTK_REAL, 3> B{dBx(p.I) / s, dBy(p.I) / s, dBz(p.I) / s};
        bool rfail = false;
        if (need) {
          cons_vars cv{U(0)(p.I), {U(1)(p.I), U(2)(p.I), U(3)(p.I)}, U(4)(p.I),
                       U(5)(p.I),  U(6)(p.I), {dBx(p.I), dBy(p.I), dBz(p.I)}};
          // Seed from saved_prims, speed capped at vw_lim as the PostStep recovery.
          vec<CCTK_REAL, 3> v{saved_velx(p.I), saved_vely(p.I), saved_velz(p.I)};
          const CCTK_REAL vsq = dot3(m, v, v);
          const CCTK_REAL zsq = vsq < 1 ? vsq / (1 - vsq) : vw_lim * vw_lim;
          if (vsq >= 1)
            v *= vw_lim / sqrt(1 + zsq) / sqrt(vsq);
          CCTK_REAL rs = saved_rho(p.I), es = saved_eps(p.I), ys = saved_Ye(p.I);
          prim_vars pv(rs, es, ys, eos_3p->press_from_rho_eps_ye(rs, es, ys),
                       eos_3p->temp_from_rho_eps_ye(rs, es, ys),
                       eos_3p->kappa_from_rho_eps_ye(rs, es, ys), v, sqrt(1 + zsq), B);
          c2p_fixedE_outcome out = c2p_fixedE_outcome::adjusted;
          if (!below) {
            atmosphere atmo_solve = atmo; // floors are tests only
            atmo_solve.temp_atmo = eos_3p->rgtemp.min;
            out = c2p_fixedE(c2p_tol, max_iter, atmo_solve).solve(*eos_3p, pv, cv, m, E);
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
              atomics::Add(a + k_nreset, CCTK_REAL(1));
              atomics::Add(a + k_dD, (cv.dens - c0.dens) * dV);
              atomics::Add(a + k_dT, (cv.tau - c0.tau) * dV);
              atomics::Add(a + k_dSx, dS(0) * dV);
              atomics::Add(a + k_dSy, dS(1) * dV);
              atomics::Add(a + k_dSz, dS(2) * dV);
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
                const vec<CCTK_REAL, 3> dSc = cv.mom - cr.mom;
                atomics::Add(a + k_ncapr, CCTK_REAL(1));
                atomics::Add(a + k_rD, (cv.dens - cr.dens) * dV);
                atomics::Add(a + k_rT, (cv.tau - cr.tau) * dV);
                atomics::Add(a + k_rSx, dSc(0) * dV);
                atomics::Add(a + k_rSy, dSc(1) * dV);
                atomics::Add(a + k_rSz, dSc(2) * dV);
              }
            }
            U(0)(p.I) = cv.dens;
            U(4)(p.I) = cv.tau;
            U(1)(p.I) = cv.mom(0);
            U(2)(p.I) = cv.mom(1);
            U(3)(p.I) = cv.mom(2);
            U(5)(p.I) = cv.dens * atmo.ye_atmo;
          }
          if (cap_on) {
            // A recovered cell (re-run recovery) above the cap; cv holds the
            // totals on entry (the recovery does not write them). The outcome is kept.
            if (!reset && magnetization_cap(*eos_3p, m, cap_sigma, cap_ibeta, vw_lim, pv))
              cap_recovered_totals(m, E, B, pv, cv, dV, a, U, p.I);
          }
          if (rfail)
            atomics::Add(a + k_nfail, CCTK_REAL(1));
          CCTK_REAL Ex, Ey, Ez;
          pv.scatter(rho(p.I), eps(p.I), Ye(p.I), press(p.I), temperature(p.I), entropy(p.I),
                     velx(p.I), vely(p.I), velz(p.I), pv.w_lor, Bvecx(p.I), Bvecy(p.I),
                     Bvecz(p.I), Ex, Ey, Ez);
          const CCTK_REAL W = pv.w_lor, hW2 = (pv.rho * (1 + pv.eps) + pv.press) * W * W;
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
          w_lorentz(p.I) = W;
          const CCTK_REAL B2 = dot3(m, pv.Bvec, pv.Bvec);
          B_norm(p.I) = sqrt(B2);
          b2small(p.I) = comoving_b2(m, W, pv.vel, em_state{E, B});
          con2prim_flag(p.I) = 0;
          resistive_c2p_outcome(p.I) = CCTK_REAL(int(reset ? c2p_fixedE_outcome::adjusted : out));
        }
        if (cap_on) {
          // A cell the kernel does not repair carries the PostStep
          // recovery of the end-of-step totals; the final mode caps it. Outcome,
          // con2prim_flag and the streak are not touched.
          if (!need && mode == m_final) {
            prim_vars pv(rho(p.I), eps(p.I), Ye(p.I), press(p.I), temperature(p.I),
                         entropy(p.I), {velx(p.I), vely(p.I), velz(p.I)}, w_lorentz(p.I), B);
            if (magnetization_cap(*eos_3p, m, cap_sigma, cap_ibeta, vw_lim, pv)) {
              const cons_vars c0{U(0)(p.I), {U(1)(p.I), U(2)(p.I), U(3)(p.I)}, U(4)(p.I),
                                 U(5)(p.I), U(6)(p.I), {dBx(p.I), dBy(p.I), dBz(p.I)}};
              cap_recovered_totals(m, E, B, pv, c0, dV, a, U, p.I);
              // Bvec is not written for a cell the kernel does not repair.
              CCTK_REAL Bx, By, Bz, Ex, Ey, Ez;
              pv.scatter(rho(p.I), eps(p.I), Ye(p.I), press(p.I), temperature(p.I),
                         entropy(p.I), velx(p.I), vely(p.I), velz(p.I), pv.w_lor, Bx, By,
                         Bz, Ex, Ey, Ez);
              const CCTK_REAL W = pv.w_lor, hW2 = (pv.rho * (1 + pv.eps) + pv.press) * W * W;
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
              w_lorentz(p.I) = W;
              const CCTK_REAL B2 = dot3(m, pv.Bvec, pv.Bvec);
              B_norm(p.I) = sqrt(B2);
              b2small(p.I) = comoving_b2(m, W, pv.vel, em_state{E, B});
            }
          }
        }
        U(6)(p.I) = U(0)(p.I) * entropy(p.I);
        if (mode != m_final)
          return;
        CCTK_REAL st = resistive_fail_streak(p.I);
        st = ((!below && (sflag & streak_bit)) || rfail) ? st + 1 : 0;
        if (st >= limit) {
          atomics::Max(a + k_streak, st);
          atomics::Add(a + k_nlimit, CCTK_REAL(1));
          if (atomics::Add(a + k_have, CCTK_REAL(1)) == 0) {
            a[k_x] = p.x;
            a[k_y] = p.y;
            a[k_z] = p.z;
            a[k_E] = sqrt(dot3(m, E, E));
            a[k_B] = sqrt(dot3(m, B, B));
          }
        }
        resistive_fail_streak(p.I) = st;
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
// -RESTRICT], publish resistive_nflag_after_repair, and act on the fail streak or,
// at regrid and restrict, on a failed recovery under resistive_imp_fallback = "abort".
// At end of step it also consumes the stage counters of the last PostStep and prints
// RESISTIVE-COUNTERS (AdvanceStage's counters line only covers the
// stage solves, so failures of the last PostStep would otherwise land on the next step.
extern "C" void AsterX_Resistive_RepairReport(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_RepairReport;
  DECLARE_CCTK_PARAMETERS;
  amrex::Gpu::streamSynchronize();
  CCTK_REAL *const a = acc();
  CCTK_REAL loc[k_n], sum[k_n];
  for (int i = 0; i < k_n; ++i) {
    loc[i] = a[i];
    a[i] = 0;
  }
  MPI_Allreduce(loc, sum, k_n, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  static const char *const tag[] = {"", "-REGRID", "-RESTRICT"};
  if (sum[k_nreset] > 0)
    CCTK_VINFO("RESISTIVE-REPAIR%s it=%d n_reset=%d dD=%.17g dT=%.17g dS=(%.17g, %.17g, %.17g)",
               tag[cur_mode], int(cctk_iteration), int(sum[k_nreset]), double(sum[k_dD]),
               double(sum[k_dT]), double(sum[k_dSx]), double(sum[k_dSy]), double(sum[k_dSz]));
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
    report_tau_clamp(int(cctk_iteration), sum[k_cT] + sum[k_rT]);
    // Every flagged/rfail cell in m_final was reset to atmosphere and marked adjusted above.
    *resistive_nflag_after_repair = 0;
    CCTK_INT *const cnt = stage_counters();
    long long lc[n_counters], gc[n_counters];
    for (int i = 0; i < n_counters; ++i) {
      lc[i] = cnt[i];
      cnt[i] = 0;
    }
    MPI_Allreduce(lc, gc, n_counters, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    CCTK_VINFO("RESISTIVE-COUNTERS it=%d stage=%d flagged=%lld adjusted=%lld cap_hits=%lld "
               "after_repair=%d",
               int(cctk_iteration), int(*resistive_imex_stage), gc[cnt_flagged],
               gc[cnt_adjusted], gc[cnt_cap_hits], int(*resistive_nflag_after_repair));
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

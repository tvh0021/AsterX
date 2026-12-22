#include <loop_device.hxx>

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <mat.hxx>
#include <simd.hxx>
#include <sum.hxx>
#include <vec.hxx>

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>

#include "aster_utils.hxx"
#include "eigenvalues.hxx"
#include "fluxes.hxx"
#include "reconstruct.hxx"
#include "setup_eos.hxx"
#include "resistive/resistive_c2p.hxx"
#include "resistive/resistive_flux.hxx"
#include "resistive/resistive_grid.hxx"
#include "resistive/resistive_speed_switch.hxx"

namespace AsterX {
using namespace std;
using namespace Loop;
using namespace Arith;
using namespace EOSX;
using namespace ReconX;
using namespace AsterUtils;

enum class flux_t { LxF, HLLE };
enum class eos_3param { IdealGas, Hybrid, Tabulated };
enum class rec_var_t { v_vec, z_vec, s_vec };

// Calculate the fluxes in direction `dir`. This function is more
// complex because it has to handle any direction, but as reward,
// there is only one function, not three.
template <int dir_i, typename EOSType, bool resistive = false>
void CalcFlux(CCTK_ARGUMENTS, EOSType *eos_3p, const rec_var_t rec_var,
              const reconstruction_t reconstruction,
              const reconstruction_t reconstruction_LO,
              const reconstruct_params_t reconstruct_params,
              const flux_t fluxtype) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Fluxes;
  DECLARE_CCTK_PARAMETERS;

  switch (reconstruction) {
  case reconstruction_t::Godunov:
    assert(cctk_nghostzones[dir_i] >= 1);
    break;
  case reconstruction_t::minmod:
    assert(cctk_nghostzones[dir_i] >= 2);
    break;
  case reconstruction_t::monocentral:
    assert(cctk_nghostzones[dir_i] >= 2);
    break;
  case reconstruction_t::ppm:
    assert(cctk_nghostzones[dir_i] >= 3);
    break;
  case reconstruction_t::eppm:
    assert(cctk_nghostzones[dir_i] >= 3);
    break;
  case reconstruction_t::wenoz:
    assert(cctk_nghostzones[dir_i] >= 3);
    break;
  case reconstruction_t::wenozp:
    assert(cctk_nghostzones[dir_i] >= 3);
    break;
  case reconstruction_t::mp5:
    assert(cctk_nghostzones[dir_i] >= 3);
    break;
  }

  // The face-flux correction of hydro_correction_order differentiates the point fluxes
  // of the (order - 2) / 2 neighbouring faces on each side, so the reconstruction runs
  // that many faces into the ghost zones (use_ho_fv sets its own loop bounds). Without
  // the extra ghosts the stencil reads outside the array.
  {
    const int need = reconstruction == reconstruction_t::Godunov ? 1
                     : (reconstruction == reconstruction_t::minmod ||
                        reconstruction == reconstruction_t::monocentral)
                         ? 2
                         : 3;
    const int extra = use_ho_fv ? 0 : (hydro_correction_order - 2) / 2;
    if (cctk_nghostzones[dir_i] < need + extra)
      CCTK_VERROR("AsterX: hydro_correction_order = %d with this reconstruction "
                  "needs %d ghost zones in direction %d, but the grid has %d. "
                  "Increase CarpetX::ghost_size or lower hydro_correction_order.",
                  int(hydro_correction_order), need + extra, dir_i,
                  int(cctk_nghostzones[dir_i]));
  }

  /* grid functions for fluxes */
  const vec<GF3D2<CCTK_REAL>, dim> fluxdenss{fxdens, fydens, fzdens};
  const vec<GF3D2<CCTK_REAL>, dim> fluxDEnts{fxDEnt, fyDEnt, fzDEnt};
  const vec<GF3D2<CCTK_REAL>, dim> fluxmomxs{fxmomx, fymomx, fzmomx};
  const vec<GF3D2<CCTK_REAL>, dim> fluxmomys{fxmomy, fymomy, fzmomy};
  const vec<GF3D2<CCTK_REAL>, dim> fluxmomzs{fxmomz, fymomz, fzmomz};
  const vec<GF3D2<CCTK_REAL>, dim> fluxtaus{fxtau, fytau, fztau};
  const vec<GF3D2<CCTK_REAL>, dim> fluxDYes{fxDYe, fyDYe, fzDYe};
  const vec<GF3D2<CCTK_REAL>, dim> fluxBxs{fxBx, fyBx, fzBx};
  const vec<GF3D2<CCTK_REAL>, dim> fluxBys{fxBy, fyBy, fzBy};
  const vec<GF3D2<CCTK_REAL>, dim> fluxBzs{fxBz, fyBz, fzBz};

  /* grid functions */
  const vec<GF3D2<const CCTK_REAL>, dim> gf_vels{velx, vely, velz};
  const vec<GF3D2<const CCTK_REAL>, dim> gf_zvec{zvec_x, zvec_y, zvec_z};
  const vec<GF3D2<const CCTK_REAL>, dim> gf_svec{svec_x, svec_y, svec_z};
  const vec<GF3D2<const CCTK_REAL>, dim> gf_Bvecs{Bvecx, Bvecy, Bvecz};
  const vec<GF3D2<const CCTK_REAL>, dim> gf_dBstags{dBx_stag, dBy_stag,
                                                    dBz_stag};
  // Face averages of dBstag; only read with HO FV (AsterX_InitFaceAvgB zeroes
  // them otherwise, so the group is always defined)
  const vec<GF3D2<const CCTK_REAL>, dim> gf_dBstag_fas{dBx_stag_fa, dBy_stag_fa,
                                                       dBz_stag_fa};
  const bool Bstag_fallback = use_ho_fv && shock_Bstag_fallback;
  const vec<GF3D2<const CCTK_REAL>, dim> gf_beta{betax, betay, betaz};
  const smat<GF3D2<const CCTK_REAL>, dim> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const int mio = metric_interp_order; // gpu4 E2 (S3, S4)

  /* grid functions for Upwind CT */
  const vec<GF3D2<CCTK_REAL>, dim> vbar_j{vbar_y_xface, vbar_z_yface,
                                          vbar_x_zface};
  const vec<GF3D2<CCTK_REAL>, dim> vbar_k{vbar_z_xface, vbar_x_yface,
                                          vbar_y_zface};
  const vec<GF3D2<CCTK_REAL>, dim> ap_face{amax_xface, amax_yface, amax_zface};
  const vec<GF3D2<CCTK_REAL>, dim> am_face{amin_xface, amin_yface, amin_zface};

  /* grid functions for PP flux limiter */
  // const vec<GF3D2<CCTK_REAL>, dim> gf_theta{theta_x, theta_y, theta_z};

  static_assert(dir_i >= 0 && dir_i < 3, "");

  // Velocity limit from Con2PrimFactory parameters
  const CCTK_REAL w_lim = sqrt(1.0 + vw_lim * vw_lim);
  const CCTK_REAL v_lim = vw_lim / w_lim;

  // Prebind the velocity slice for this direction once
  const auto gf_vel_dir_i = gf_vels(dir_i);

  const auto reconstruct_pt = [=] CCTK_DEVICE(const GF3D2<const CCTK_REAL> &var,
                                              const PointDesc &p,
                                              bool gf_is_rho,
                                              bool gf_is_press) {
    return reconstruct<vec<CCTK_REAL, 2> >(var, p, reconstruction, dir_i,
                                           gf_is_rho, gf_is_press, press,
                                           gf_vel_dir_i, reconstruct_params);
  };
  const auto reconstruct_loworder =
      [=] CCTK_DEVICE(const GF3D2<const CCTK_REAL> &var, const PointDesc &p,
                      bool gf_is_rho, bool gf_is_press) {
        return reconstruct<vec<CCTK_REAL, 2> >(
            var, p, reconstruction_LO, dir_i, gf_is_rho, gf_is_press, press,
            gf_vel_dir_i, reconstruct_params);
      };

  const auto calcflux =
      [=] CCTK_DEVICE(vec<vec<CCTK_REAL, 4>, 2> lam, vec<CCTK_REAL, 2> var,
                      vec<CCTK_REAL, 2> flux) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        CCTK_REAL flx;
        switch (fluxtype) {
        case flux_t::LxF: {
          flx = laxf(lam, var, flux);
          break;
        }
        case flux_t::HLLE: {
          flx = hlle(lam, var, flux);
          break;
        }
        default:
          assert(0);
        }
        return flx;
      };

  // Face-centred grid functions (in direction `dir_i`)
  constexpr array<int, dim> face_centred = {!(dir_i == 0), !(dir_i == 1),
                                            !(dir_i == 2)};

  constexpr int dir_j = (dir_i == 0) ? 1 : ((dir_i == 1) ? 2 : 0);
  constexpr int dir_k = (dir_i == 0) ? 2 : ((dir_i == 1) ? 0 : 1);

  // Flag for tabulated EOS
  const bool istab = CCTK_EQUALS(evolution_eos, "Tabulated3d") ? true : false;

  // initialize to zero
  grid.loop_all_device<face_centred[0], face_centred[1], face_centred[2]>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        fluxdenss(dir_i)(p.I) = 0;
        fluxDEnts(dir_i)(p.I) = 0;
        fluxmomxs(dir_i)(p.I) = 0;
        fluxmomys(dir_i)(p.I) = 0;
        fluxmomzs(dir_i)(p.I) = 0;
        fluxtaus(dir_i)(p.I) = 0;
        fluxDYes(dir_i)(p.I) = 0;
        fluxBxs(dir_i)(p.I) = 0;
        fluxBys(dir_i)(p.I) = 0;
        fluxBzs(dir_i)(p.I) = 0;

        ap_face(dir_i)(p.I) = 0;
        am_face(dir_i)(p.I) = 0;
        vbar_j(dir_i)(p.I) = 0;
        vbar_k(dir_i)(p.I) = 0;

        // gf_theta(dir_i)(p.I) = 1.0;
      });

  const int nloop = (hydro_correction_order - 2) / 2;
  // The loop body is fluxes_body.inc; each instantiation pastes it into its own
  // lambda, so the ideal lambda names nothing resistive.
  if constexpr (!resistive) {
    grid.loop_mixpn_device<
        face_centred[0], face_centred[1],
        face_centred
            [2]>(grid.nghostzones, nloop, [=] CCTK_DEVICE(const PointDesc &p) {
#include "fluxes_body.inc"
    });
  } else {
    // Resistive tail (AsterX_Resistive_Fluxes): every face
    // flux is overwritten with the (a11) HLLE flux of (a4)-(a8) on the light-cone fan,
    // and use_pplim is the admissibility limiter. Derived charge: Q = Psi_E = 0.
    // Evolved charge (a14-e, a16-e): faces also carry Q V^k and the GLM flux, from
    // reconstructed undensitized q = Q/s_c and psi_E = Psi_E/s_c densitized with s_f.
    const bool evolved = CCTK_EQUALS(resistive_charge_mode, "evolved");
    const bool sw = resistive_use_speed_switch;
    const bool shared = CCTK_EQUALS(resistive_E_flux_speeds, "shared_fan");
    const vec<GF3D2<const CCTK_REAL>, dim> gf_Evecs{Evecx, Evecy, Evecz};
    const vec<vec<GF3D2<CCTK_REAL>, dim>, dim> fluxEs{
        {fxEx, fyEx, fzEx}, {fxEy, fyEy, fzEy}, {fxEz, fyEz, fzEz}};
    const vec<GF3D2<CCTK_REAL>, dim> fluxQs{fxQ, fyQ, fzQ};
    const vec<GF3D2<CCTK_REAL>, dim> fluxPsiEs{fxPsiE, fyPsiE, fzPsiE};
    // Jflux is free in ODESolvers_RHS: it carries the GLM face value psi_E-hat to the RHS
    // for the Ediag split; Jvec_cc holds cell q (x) and psi_E (y) filled everywhere
    // by AsterX_Resistive_PrepareChargeFlux.
    const vec<GF3D2<CCTK_REAL>, dim> psiEhats{fxJ, fyJ, fzJ};
    const GF3D2<const CCTK_REAL> gf_q(Jccx.layout, Jccx.ptr);
    const GF3D2<const CCTK_REAL> gf_psi(Jccy.layout, Jccy.ptr);
    // Eflux is written everywhere: zero the faces loop_mixpn leaves out, as above.
    grid.loop_all_device<face_centred[0], face_centred[1], face_centred[2]>(
        grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          for (int d = 0; d < dim; ++d)
            fluxEs(d)(dir_i)(p.I) = 0;
          if (evolved) {
            fluxQs(dir_i)(p.I) = 0;
            fluxPsiEs(dir_i)(p.I) = 0;
            psiEhats(dir_i)(p.I) = 0;
          }
        });
    const vec<GF3D2<const CCTK_REAL>, dim> gf_moms{momx, momy, momz};
    grid.loop_mixpn_device<face_centred[0], face_centred[1], face_centred[2]>(
        grid.nghostzones, nloop, [=] CCTK_DEVICE(const PointDesc &p) {
#include "fluxes_body.inc"
          using namespace Resistive;
          const metric3 mf{alp_avg, betas_avg, g_avg, calc_inv(g_avg, detg_avg),
                           sqrtg};
          const auto lam = lightcone_speeds(dir_i, mf);
          // (a13), D29: theta blends the light-cone bounds toward the ideal fast speeds.
          auto lamb = lam;
          if (sw) {
            CCTK_REAL lp = lambda(0)(0), lm = lp;
            for (int s = 0; s < 8; ++s) {
              lp = fmax(lp, lambda(s / 4)(s % 4));
              lm = fmin(lm, lambda(s / 4)(s % 4));
            }
            const CCTK_REAL th = blend_theta(
                speed_switch_pi(conductivity_sigma, p.DX[dir_i],
                                fmax(w_lorentz_rc(0), w_lorentz_rc(1)), mf.gup(dir_i, dir_i)),
                resistive_speed_switch_pi0, resistive_speed_switch_p);
            lamb = {th * lam[0] + (1 - th) * lm, th * lam[1] + (1 - th) * lp};
          }
          const CCTK_REAL a2cfl_r = 6 * CCTK_DELTA_TIME / p.DX[dir_i];
          const auto rc = [&](const GF3D2<const CCTK_REAL> &gf) {
            return useLO ? reconstruct_loworder(gf, p, false, false)
                         : reconstruct_pt(gf, p, false, false);
          };
          const vec<vec<CCTK_REAL, 2>, 3> Es_rc2{rc(gf_Evecs(0)), rc(gf_Evecs(1)),
                                                 rc(gf_Evecs(2))};
          const vec<CCTK_REAL, 2> zero2{0, 0};
          const vec<CCTK_REAL, 2> q_rc = evolved ? rc(gf_q) : zero2;
          const vec<CCTK_REAL, 2> psi_rc = evolved ? rc(gf_psi) : zero2;
          // Face states of one side: physical flux, conserved state, entropy, Ye.
          const auto side = [&](const metric3 &m, const prim_vars &pv, const em_state &em,
                                CCTK_REAL q, CCTK_REAL psi, face_state &F, face_state &U) {
            F = physical_flux(dir_i, m, pv, em, q, m.sqrtg * psi);
            U = cons_state(m, pv, em);
            U.Q = m.sqrtg * q;
            U.psiE = m.sqrtg * psi;
          };
          face_state F[2], U[2];
          for (int f = 0; f < 2; ++f)
            side(mf,
                 prim_vars(rho_rc(f), eps_rc(f), Ye_rc(f), press_rc(f), temp_rc(f),
                           entropy_rc(f), {vels_rc(0)(f), vels_rc(1)(f), vels_rc(2)(f)},
                           w_lorentz_rc(f), {Bs_rc(0)(f), Bs_rc(1)(f), Bs_rc(2)(f)}),
                 em_state{{Es_rc2(0)(f), Es_rc2(1)(f), Es_rc2(2)(f)},
                          {Bs_rc(0)(f), Bs_rc(1)(f), Bs_rc(2)(f)}},
                 q_rc(f), psi_rc(f), F[f], U[f]);
          face_state H = hll_flux(F[0], F[1], U[0], U[1], lam[0], lam[1]);
          if (sw) { // fluid, B and Q on the blended fan; E per resistive_E_flux_speeds; Psi_E light cone
            face_state Hf = hll_flux(F[0], F[1], U[0], U[1], lamb[0], lamb[1]);
            if (!shared)
              Hf.Econs = H.Econs;
            Hf.psiE = H.psiE;
            H = Hf;
          }
          const CCTK_REAL ap_r = lam[1] > 0 ? lam[1] : CCTK_REAL(0);
          const CCTK_REAL am_r = lam[0] < 0 ? -lam[0] : CCTK_REAL(0);
          const CCTK_REAL apb = lamb[1] > 0 ? lamb[1] : CCTK_REAL(0);
          const CCTK_REAL amb = lamb[0] < 0 ? -lamb[0] : CCTK_REAL(0);
          // Passive scalars ride on the D flux: F(D X) = F_D X per side, HLL as D.
          const auto passive = [&](const vec<CCTK_REAL, 2> &X) {
            return hll_component(F[0].D * X(0), F[1].D * X(1), U[0].D * X(0),
                                 U[1].D * X(1), apb, amb);
          };
          CCTK_REAL fDEnt = passive(entropy_rc), fDYe = passive(Ye_rc);
          // GLM part of the HLL E flux, alpha_f gamma_f^{k.} s_f psi-hat (linear split).
          CCTK_REAL psihat = hll_component(psi_rc(0), psi_rc(1), CCTK_REAL(0),
                                           CCTK_REAL(0), shared ? apb : ap_r, shared ? amb : am_r);
          face_state Hb = H;
          if (use_pplim && !ppl_atmo) {
            // Second step of the limiter: first-order Godunov states at Im, Ip, all-light-cone HLLE.
            const auto cell = [&](const auto &I) {
              // v and W from W v^i with the face metric: |v| < 1 for any metric, while
              // 1 / sqrt(1 - v^2) of the cell velocity is NaN where the face metric
              // gives v^2 >= 1 (steep metric gradients near a horizon).
              const vec<CCTK_REAL, 3> z{zvec_x(I), zvec_y(I), zvec_z(I)};
              const CCTK_REAL w = sqrt(1 + dot3(mf, z, z));
              const vec<CCTK_REAL, 3> v{z(0) / w, z(1) / w, z(2) / w};
              return prim_vars(rho(I), eps(I), Ye(I), press(I), temperature(I),
                               entropy(I), v, w,
                               {Bvecx(I), Bvecy(I), Bvecz(I)});
            };
            const prim_vars pm = cell(Im), pp = cell(Ip);
            const CCTK_REAL qm = evolved ? gf_q(Im) : 0, qp = evolved ? gf_q(Ip) : 0;
            const CCTK_REAL psim = evolved ? gf_psi(Im) : 0;
            const CCTK_REAL psip = evolved ? gf_psi(Ip) : 0;
            face_state FL[2], UL[2];
            side(mf, pm, em_state{{Evecx(Im), Evecy(Im), Evecz(Im)}, pm.Bvec}, qm, psim,
                 FL[0], UL[0]);
            side(mf, pp, em_state{{Evecx(Ip), Evecy(Ip), Evecz(Ip)}, pp.Bvec}, qp, psip,
                 FL[1], UL[1]);
            const face_state L = hll_flux(FL[0], FL[1], UL[0], UL[1], lam[0], lam[1]);
            const auto passive_lo = [&](CCTK_REAL Xm, CCTK_REAL Xp) {
              return hll_component(FL[0].D * Xm, FL[1].D * Xp, UL[0].D * Xm,
                                   UL[1].D * Xp, ap_r, am_r);
            };
            const CCTK_REAL lDEnt = passive_lo(entropy(Im), entropy(Ip));
            const CCTK_REAL lDYe = passive_lo(Ye(Im), Ye(Ip));
            // theta_dens: the upstream density formula (fluxes.cxx body) on these fluxes.
            PointDesc pIm = p; // cell Im, for the 4th-order cell-centre metric (gpu4 E2)
            pIm.I = Im;
            const metric3 mc[2] = {
                {0, {0, 0, 0}, mio == 4 ? calc_gamma_v2c<4>(gf_g, pIm)
                                        : smat<CCTK_REAL, 3>([&](int i, int j) ARITH_INLINE {
                   return calc_avg_v2c(gf_g(i, j), p, Im);
                 }), {}, 0},
                {0, {0, 0, 0}, mio == 4 ? calc_gamma_v2c<4>(gf_g, p)
                                        : smat<CCTK_REAL, 3>([&](int i, int j) ARITH_INLINE {
                   return calc_avg_v2c(gf_g(i, j), p);
                 }), {}, 0}};
            CCTK_REAL theta = 1;
            for (int f = 0; f < 2; ++f) {
              metric3 m = mc[f];
              const CCTK_REAL det = calc_det(m.glo);
              m.gup = calc_inv(m.glo, det);
              m.sqrtg = sqrt(det);
              const auto I = f ? Ip : Im;
              const CCTK_REAL sg = f ? a2cfl_r : -a2cfl_r;
              const CCTK_REAL dmin = m.sqrtg * rho_atm(f);
              const CCTK_REAL nH = dens(I) + sg * H.D, nL = dens(I) + sg * L.D;
              if (nH < dmin)
                theta = min(theta, max(CCTK_REAL(0), (nL - dmin) / (nL - nH)));
              // theta_admis: (d2) on U_cell + sg [(1 - t) F_LO + t F_HO].
              const vec<CCTK_REAL, 3> Bc{Bvecx(I), Bvecy(I), Bvecz(I)};
              const auto ok = [&](CCTK_REAL t) {
                const auto mix = [&](CCTK_REAL l, CCTK_REAL h) {
                  return sg * ((1 - t) * l + t * h);
                };
                const CCTK_REAL D = (dens(I) + mix(L.D, H.D)) / m.sqrtg;
                const vec<CCTK_REAL, 3> S([&](int i) ARITH_INLINE {
                  return (gf_moms(i)(I) + mix(L.S_lo(i), H.S_lo(i))) / m.sqrtg;
                });
                const vec<CCTK_REAL, 3> E([&](int i) ARITH_INLINE {
                  return gf_Evecs(i)(I) + mix(L.Econs(i), H.Econs(i)) / m.sqrtg;
                });
                const CCTK_REAL Uf = (tau(I) + mix(L.tau, H.tau)) / m.sqrtg + D -
                                     0.5 * (dot3(m, E, E) + dot3(m, Bc, Bc));
                return fixedE_admissible(m, D, Uf, S - cross_lo(m, E, Bc));
              };
              CCTK_REAL lo = 0, hi = 1;
              for (int it = 0; it < 8; ++it) {
                const CCTK_REAL mid = CCTK_REAL(0.5) * (lo + hi);
                const bool g = ok(mid);
                lo = g ? mid : lo;
                hi = g ? hi : mid;
              }
              theta = min(theta, ok(1) ? CCTK_REAL(1) : (ok(0) ? lo : CCTK_REAL(0)));
            }
            // Third step of the limiter: every face flux blends with the same theta.
            const auto bl = [&](const auto &l, const auto &h) {
              return (1 - theta) * l + theta * h;
            };
            Hb.D = bl(L.D, H.D);
            Hb.tau = bl(L.tau, H.tau);
            Hb.S_lo = bl(L.S_lo, H.S_lo);
            Hb.Bcons = bl(L.Bcons, H.Bcons);
            Hb.Econs = bl(L.Econs, H.Econs);
            Hb.Q = bl(L.Q, H.Q);
            Hb.psiE = bl(L.psiE, H.psiE);
            psihat = bl(hll_component(psim, psip, CCTK_REAL(0), CCTK_REAL(0), ap_r, am_r),
                        psihat);
            fDEnt = bl(lDEnt, fDEnt);
            fDYe = bl(lDYe, fDYe);
          }
          fluxdenss(dir_i)(p.I) = Hb.D;
          fluxDEnts(dir_i)(p.I) = fDEnt;
          fluxmomxs(dir_i)(p.I) = Hb.S_lo(0);
          fluxmomys(dir_i)(p.I) = Hb.S_lo(1);
          fluxmomzs(dir_i)(p.I) = Hb.S_lo(2);
          fluxtaus(dir_i)(p.I) = Hb.tau;
          fluxDYes(dir_i)(p.I) = fDYe;
          fluxBxs(dir_i)(p.I) = (dir_i != 0) * Hb.Bcons(0);
          fluxBys(dir_i)(p.I) = (dir_i != 1) * Hb.Bcons(1);
          fluxBzs(dir_i)(p.I) = (dir_i != 2) * Hb.Bcons(2);
          for (int d = 0; d < 3; ++d)
            fluxEs(d)(dir_i)(p.I) = Hb.Econs(d);
          if (evolved) {
            fluxQs(dir_i)(p.I) = Hb.Q;
            fluxPsiEs(dir_i)(p.I) = Hb.psiE;
            psiEhats(dir_i)(p.I) = psihat;
          }
          // (a11), (a13): the face speed grids hold the (blended) bounds the UCT edges read.
          ap_face(dir_i)(p.I) = apb;
          am_face(dir_i)(p.I) = amb;
        });
  }
}

extern "C" void AsterX_Fluxes(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS_AsterX_Fluxes;
  DECLARE_CCTK_PARAMETERS;

  eos_3param eos_3p_type;

  if (CCTK_EQUALS(evolution_eos, "IdealGas")) {
    eos_3p_type = eos_3param::IdealGas;
  } else if (CCTK_EQUALS(evolution_eos, "Hybrid")) {
    eos_3p_type = eos_3param::Hybrid;
  } else if (CCTK_EQUALS(evolution_eos, "Tabulated3d")) {
    eos_3p_type = eos_3param::Tabulated;
  } else {
    CCTK_ERROR("Unknown value for parameter \"evolution_eos\"");
  }

  rec_var_t rec_var;
  if (CCTK_EQUALS(recon_type, "v_vec")) {
    rec_var = rec_var_t::v_vec;
  } else if (CCTK_EQUALS(recon_type, "z_vec")) {
    rec_var = rec_var_t::z_vec;
  } else if (CCTK_EQUALS(recon_type, "s_vec")) {
    rec_var = rec_var_t::s_vec;
  } else {
    CCTK_ERROR("Unknown value for parameter \"recon_type\"");
  }

  // Primary reconstruction method
  reconstruction_t reconstruction;
  if (CCTK_EQUALS(reconstruction_method, "Godunov"))
    reconstruction = reconstruction_t::Godunov;
  else if (CCTK_EQUALS(reconstruction_method, "minmod"))
    reconstruction = reconstruction_t::minmod;
  else if (CCTK_EQUALS(reconstruction_method, "monocentral"))
    reconstruction = reconstruction_t::monocentral;
  else if (CCTK_EQUALS(reconstruction_method, "ppm"))
    reconstruction = reconstruction_t::ppm;
  else if (CCTK_EQUALS(reconstruction_method, "eppm"))
    reconstruction = reconstruction_t::eppm;
  else if (CCTK_EQUALS(reconstruction_method, "wenoz"))
    reconstruction = reconstruction_t::wenoz;
  else if (CCTK_EQUALS(reconstruction_method, "wenozp"))
    reconstruction = reconstruction_t::wenozp;
  else if (CCTK_EQUALS(reconstruction_method, "mp5"))
    reconstruction = reconstruction_t::mp5;
  else
    CCTK_ERROR("Unknown value for parameter \"reconstruction_method\"");

  // Lower-order fallback for negative values
  reconstruction_t reconstruction_LO;
  if (CCTK_EQUALS(loworder_method, "Godunov"))
    reconstruction_LO = reconstruction_t::Godunov;
  else if (CCTK_EQUALS(loworder_method, "minmod"))
    reconstruction_LO = reconstruction_t::minmod;
  else if (CCTK_EQUALS(loworder_method, "monocentral"))
    reconstruction_LO = reconstruction_t::monocentral;
  else if (CCTK_EQUALS(loworder_method, "ppm"))
    reconstruction_LO = reconstruction_t::ppm;
  else
    CCTK_ERROR("Unknown value for parameter \"loworder_method\"");

  // reconstruction parameters struct
  reconstruct_params_t reconstruct_params;

  // ppm parameters
  reconstruct_params.ppm_shock_detection = ppm_shock_detection;
  reconstruct_params.ppm_zone_flattening = ppm_zone_flattening;
  reconstruct_params.poly_k = poly_k;
  reconstruct_params.poly_gamma = poly_gamma;
  reconstruct_params.ppm_eta1 = ppm_eta1;
  reconstruct_params.ppm_eta2 = ppm_eta2;
  reconstruct_params.ppm_eps = ppm_eps;
  reconstruct_params.ppm_eps_shock = ppm_eps_shock;
  reconstruct_params.ppm_small = ppm_small;
  reconstruct_params.ppm_omega1 = ppm_omega1;
  reconstruct_params.ppm_omega2 = ppm_omega2;
  reconstruct_params.enhanced_ppm_C2 = enhanced_ppm_C2;
  // wenoz parameters
  reconstruct_params.weno_eps = weno_eps;
  reconstruct_params.weno_mp = weno_mp;
  // mp5 parameters
  reconstruct_params.mp5_alpha = mp5_alpha;

  flux_t fluxtype;
  if (CCTK_EQUALS(flux_type, "LxF")) {
    fluxtype = flux_t::LxF;
  } else if (CCTK_EQUALS(flux_type, "HLLE")) {
    fluxtype = flux_t::HLLE;
  } else {
    CCTK_ERROR("Unknown value for parameter \"flux_type\"");
  }

  switch (eos_3p_type) {
  case eos_3param::IdealGas: {
    // Get local eos object
    auto eos_3p_ig = global_eos_3p_ig;

    if (use_resistive) { // the resistive variant is IdealGas only
      using EOS = std::remove_pointer_t<decltype(eos_3p_ig)>;
      CalcFlux<0, EOS, true>(cctkGH, eos_3p_ig, rec_var, reconstruction,
                             reconstruction_LO, reconstruct_params, fluxtype);
      CalcFlux<1, EOS, true>(cctkGH, eos_3p_ig, rec_var, reconstruction,
                             reconstruction_LO, reconstruct_params, fluxtype);
      CalcFlux<2, EOS, true>(cctkGH, eos_3p_ig, rec_var, reconstruction,
                             reconstruction_LO, reconstruct_params, fluxtype);
      break;
    }
    CalcFlux<0>(cctkGH, eos_3p_ig, rec_var, reconstruction, reconstruction_LO,
                reconstruct_params, fluxtype);
    CalcFlux<1>(cctkGH, eos_3p_ig, rec_var, reconstruction, reconstruction_LO,
                reconstruct_params, fluxtype);
    CalcFlux<2>(cctkGH, eos_3p_ig, rec_var, reconstruction, reconstruction_LO,
                reconstruct_params, fluxtype);
    break;
  }
  case eos_3param::Hybrid: {
    // Note: the nested if conditions below could be inefficient.
    // This needs to be tested, and restructured, if required.
    if (global_eos_3p_hyb_pwpoly) {
      auto eos_3p_hyb = global_eos_3p_hyb_pwpoly;

      CalcFlux<0>(cctkGH, eos_3p_hyb, rec_var, reconstruction,
                  reconstruction_LO, reconstruct_params, fluxtype);
      CalcFlux<1>(cctkGH, eos_3p_hyb, rec_var, reconstruction,
                  reconstruction_LO, reconstruct_params, fluxtype);
      CalcFlux<2>(cctkGH, eos_3p_hyb, rec_var, reconstruction,
                  reconstruction_LO, reconstruct_params, fluxtype);

    } else if (global_eos_3p_hyb_poly) {
      auto eos_3p_hyb = global_eos_3p_hyb_poly;

      CalcFlux<0>(cctkGH, eos_3p_hyb, rec_var, reconstruction,
                  reconstruction_LO, reconstruct_params, fluxtype);
      CalcFlux<1>(cctkGH, eos_3p_hyb, rec_var, reconstruction,
                  reconstruction_LO, reconstruct_params, fluxtype);
      CalcFlux<2>(cctkGH, eos_3p_hyb, rec_var, reconstruction,
                  reconstruction_LO, reconstruct_params, fluxtype);

    } else {
      CCTK_ERROR(
          "Hybrid EOS selected but no hybrid EOS object was initialized");
    }

    break;
  }
  case eos_3param::Tabulated: {
    // Get local eos object
    auto eos_3p_tab3d = global_eos_3p_tab3d;

    CalcFlux<0>(cctkGH, eos_3p_tab3d, rec_var, reconstruction,
                reconstruction_LO, reconstruct_params, fluxtype);
    CalcFlux<1>(cctkGH, eos_3p_tab3d, rec_var, reconstruction,
                reconstruction_LO, reconstruct_params, fluxtype);
    CalcFlux<2>(cctkGH, eos_3p_tab3d, rec_var, reconstruction,
                reconstruction_LO, reconstruct_params, fluxtype);
    break;
  }
  default:
    assert(0);
  }
}

template <int i, bool use_uct_flag>
void CalcE_impl(CCTK_ARGUMENTS, const reconstruction_t reconstruction,
                const reconstruct_params_t reconstruct_params) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_CalcAuxTermsForAvecPsiRHS;
  DECLARE_CCTK_PARAMETERS;

  // the other two directions
  constexpr int j = (i == 0) ? 1 : ((i == 1) ? 2 : 0);
  constexpr int k = (i == 0) ? 2 : ((i == 1) ? 0 : 1);

  // flux-CT
  const vec<vec<GF3D2<const CCTK_REAL>, dim>, dim> gf_fBs{
      {fxBx, fyBx, fzBx}, {fxBy, fyBy, fzBy}, {fxBz, fyBz, fzBz}};

  // upwind-CT
  const vec<GF3D2<const CCTK_REAL>, dim> gf_vels{velx, vely, velz};
  const vec<GF3D2<const CCTK_REAL>, dim> dB_stag{dBx_stag, dBy_stag, dBz_stag};
  const vec<GF3D2<const CCTK_REAL>, dim> ap_face{amax_xface, amax_yface,
                                                 amax_zface};
  const vec<GF3D2<const CCTK_REAL>, dim> am_face{amin_xface, amin_yface,
                                                 amin_zface};
  const vec<vec<GF3D2<const CCTK_REAL>, 2>, dim> vbars{
      {vbar_x_yface, vbar_x_zface},
      {vbar_y_zface, vbar_y_xface},
      {vbar_z_xface, vbar_z_yface}};
  // mapping from 3d to 2d, since we don't need iface
  constexpr int jface = 1;
  constexpr int kface = 0;

  const vec<GF3D2<CCTK_REAL>, dim> gf_E{Ex, Ey, Ez};

  // edge centered loop
  if constexpr (use_uct_flag) { // upwind-CT
    if (use_ho_fv && use_subcycling) {
      // Under subcycling, AsterX_SyncE uses same-level ghost exchange only
      // (preserving UCT's stage-local longitudinal refinement ghosts instead
      // of prolongating stale parent E). Zero unused transverse ghosts first
      // so CarpetX poison checks never see NaN in transverse coarse-fine halos
      // that laplace_1d<i> never reads.
      grid.loop_all_device<i == 0, i == 1, i == 2>(
          grid.nghostzones,
          [=] CCTK_DEVICE(const PointDesc &p)
              CCTK_ATTRIBUTE_ALWAYS_INLINE { gf_E(i)(p.I) = 0.0; });
    }
    grid.loop_mix_device<i == 0, i == 1, i == 2>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          // reconstruct in k-dir
          const vec<CCTK_REAL, 2> dBstag_jface_krc{
              reconstruct(dB_stag(j), p, reconstruction, k, false, false, press,
                          gf_vels(k), reconstruct_params)};
          const vec<CCTK_REAL, 2> vbar_k_jface_krc{
              reconstruct(vbars(k)(jface), p, reconstruction, k, false, false,
                          press, gf_vels(k), reconstruct_params)};
          // reconstruct in j-dir
          const vec<CCTK_REAL, 2> dBstag_kface_jrc{
              reconstruct(dB_stag(k), p, reconstruction, j, false, false, press,
                          gf_vels(j), reconstruct_params)};
          const vec<CCTK_REAL, 2> vbar_j_kface_jrc{
              reconstruct(vbars(j)(kface), p, reconstruction, j, false, false,
                          press, gf_vels(j), reconstruct_params)};

          const CCTK_REAL BjL = dBstag_jface_krc(0);
          const CCTK_REAL BjR = dBstag_jface_krc(1);
          const CCTK_REAL vkL = vbar_k_jface_krc(0);
          const CCTK_REAL vkR = vbar_k_jface_krc(1);

          const CCTK_REAL BkL = dBstag_kface_jrc(0);
          const CCTK_REAL BkR = dBstag_kface_jrc(1);
          const CCTK_REAL vjL = vbar_j_kface_jrc(0);
          const CCTK_REAL vjR = vbar_j_kface_jrc(1);

          // Each edge is shared by two k-faces separated in the j direction
          // and two j-faces separated in the k direction. Use the fastest
          // one-sided signal speed from both adjacent faces in each HLL solve.
          const auto a_k = uct_edge_speed_envelope(
              ap_face(k)(p.I), am_face(k)(p.I),
              ap_face(k)(p.I - p.DI[j]), am_face(k)(p.I - p.DI[j]));
          const auto a_j = uct_edge_speed_envelope(
              ap_face(j)(p.I), am_face(j)(p.I),
              ap_face(j)(p.I - p.DI[k]), am_face(j)(p.I - p.DI[k]));

          gf_E(i)(p.I) =
              hll_upwind(BjL, BjR, vkL * BjL, vkR * BjR, a_k(0), a_k(1)) -
              hll_upwind(BkL, BkR, vjL * BkL, vjR * BkR, a_j(0), a_j(1));
        });
  } else { // flux-CT
    grid.loop_int_device<i == 0, i == 1, i == 2>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const CCTK_REAL Fjk = gf_fBs(j)(k)(p.I);
          const CCTK_REAL Fjk_m = gf_fBs(j)(k)(p.I - p.DI[j]);
          const CCTK_REAL Fkj = gf_fBs(k)(j)(p.I);
          const CCTK_REAL Fkj_m = gf_fBs(k)(j)(p.I - p.DI[k]);
          gf_E(i)(p.I) = CCTK_REAL(0.25) * ((Fjk + Fjk_m) - (Fkj + Fkj_m));
        });
  }
}

template <int i>
void CalcE(CCTK_ARGUMENTS, const bool use_uct,
           const reconstruction_t reconstruction,
           const reconstruct_params_t reconstruct_params) {
  if (use_uct) {
    CalcE_impl<i, true>(CCTK_PASS_CTOC, reconstruction, reconstruct_params);
  } else {
    CalcE_impl<i, false>(CCTK_PASS_CTOC, reconstruction, reconstruct_params);
  }
}

template <int i> void CalcFstag(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_CalcAuxTermsForAvecPsiRHS;
  DECLARE_CCTK_PARAMETERS;

  // the other two directions
  constexpr int j = (i == 0) ? 1 : ((i == 1) ? 2 : 0);
  constexpr int k = (i == 0) ? 2 : ((i == 1) ? 0 : 1);

  const vec<GF3D2<CCTK_REAL>, dim> gf_Fstag{Fx_stag, Fy_stag, Fz_stag};
  const vec<GF3D2<const CCTK_REAL>, dim> gf_Avecs{Avec_x, Avec_y, Avec_z};
  const smat<GF3D2<const CCTK_REAL>, dim> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};

  // initialize to zero: loop_mix below skips the transverse ghost edges
  grid.loop_all_device<i == 0, i == 1, i == 2>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p)
          CCTK_ATTRIBUTE_ALWAYS_INLINE { gf_Fstag(i)(p.I) = 0; });

  grid.loop_mix_device<i == 0, i == 1, i == 2>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const CCTK_REAL alp_e = calc_avg_v2e<i>(alp, p);
        const smat<CCTK_REAL, 3> g_e([&](int m, int n) ARITH_INLINE {
          return calc_avg_v2e<i>(gf_g(m, n), p);
        });
        const CCTK_REAL detg_e = calc_det(g_e);
        const CCTK_REAL sqrtg_e = sqrt(detg_e);
        const smat<CCTK_REAL, 3> ug_e = calc_inv(g_e, detg_e);

        vec<CCTK_REAL, 3> A_e;
        A_e(i) = gf_Avecs(i)(p.I);
        A_e(j) = calc_avg_e2e<i, j>(gf_Avecs(j), p);
        A_e(k) = calc_avg_e2e<i, k>(gf_Avecs(k), p);

        const vec<CCTK_REAL, 3> Aup_e = calc_contraction(ug_e, A_e);

        gf_Fstag(i)(p.I) = alp_e * sqrtg_e * Aup_e(i);
      });
}

extern "C" void AsterX_CalcAuxTermsForAvecPsiRHS(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_CalcAuxTermsForAvecPsiRHS;
  DECLARE_CCTK_PARAMETERS;

  reconstruction_t reconstruction;
  if (CCTK_EQUALS(reconstruction_method, "Godunov"))
    reconstruction = reconstruction_t::Godunov;
  else if (CCTK_EQUALS(reconstruction_method, "minmod"))
    reconstruction = reconstruction_t::minmod;
  else if (CCTK_EQUALS(reconstruction_method, "monocentral"))
    reconstruction = reconstruction_t::monocentral;
  else if (CCTK_EQUALS(reconstruction_method, "ppm"))
    reconstruction = reconstruction_t::ppm;
  else if (CCTK_EQUALS(reconstruction_method, "eppm"))
    reconstruction = reconstruction_t::eppm;
  else if (CCTK_EQUALS(reconstruction_method, "wenoz"))
    reconstruction = reconstruction_t::wenoz;
  else if (CCTK_EQUALS(reconstruction_method, "wenozp"))
    reconstruction = reconstruction_t::wenozp;
  else if (CCTK_EQUALS(reconstruction_method, "mp5"))
    reconstruction = reconstruction_t::mp5;
  else
    CCTK_ERROR("Unknown value for parameter \"reconstruction_method\"");

  // reconstruction parameters struct
  reconstruct_params_t reconstruct_params;

  // ppm parameters
  reconstruct_params.ppm_shock_detection = ppm_shock_detection;
  reconstruct_params.ppm_zone_flattening = ppm_zone_flattening;
  reconstruct_params.poly_k = poly_k;
  reconstruct_params.poly_gamma = poly_gamma;
  reconstruct_params.ppm_eta1 = ppm_eta1;
  reconstruct_params.ppm_eta2 = ppm_eta2;
  reconstruct_params.ppm_eps = ppm_eps;
  reconstruct_params.ppm_eps_shock = ppm_eps_shock;
  reconstruct_params.ppm_small = ppm_small;
  reconstruct_params.ppm_omega1 = ppm_omega1;
  reconstruct_params.ppm_omega2 = ppm_omega2;
  reconstruct_params.enhanced_ppm_C2 = enhanced_ppm_C2;
  // wenoz parameters
  reconstruct_params.weno_eps = weno_eps;
  reconstruct_params.weno_mp = weno_mp;
  // mp5 parameters
  reconstruct_params.mp5_alpha = mp5_alpha;

  const vec<GF3D2<const CCTK_REAL>, dim> gf_Avecs{Avec_x, Avec_y, Avec_z};
  const smat<GF3D2<const CCTK_REAL>, dim> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const vec<GF3D2<const CCTK_REAL>, dim> gf_beta{betax, betay, betaz};

  // Resistive runs take flux-CT here; under HOFV AsterX_Resistive_CalcEdgeEMF overwrites it.
  const bool uct = use_uct && !use_resistive;
  CalcE<0>(CCTK_PASS_CTOC, uct, reconstruction, reconstruct_params);
  CalcE<1>(CCTK_PASS_CTOC, uct, reconstruction, reconstruct_params);
  CalcE<2>(CCTK_PASS_CTOC, uct, reconstruction, reconstruct_params);

  grid.loop_all_device<0, 0, 0>(grid.nghostzones,
                                [=] CCTK_DEVICE(const PointDesc &p)
                                    CCTK_ATTRIBUTE_ALWAYS_INLINE {
                                      Fbetax(p.I) = betax(p.I) * Psi(p.I);
                                      Fbetay(p.I) = betay(p.I) * Psi(p.I);
                                      Fbetaz(p.I) = betaz(p.I) * Psi(p.I);

                                      // Init G
                                      G(p.I) = 0.0;
                                    });

  CalcFstag<0>(CCTK_PASS_CTOC);
  CalcFstag<1>(CCTK_PASS_CTOC);
  CalcFstag<2>(CCTK_PASS_CTOC);

  const int minghosts =
      min(cctk_nghostzones[0], min(cctk_nghostzones[1], cctk_nghostzones[2]));
  // Under HOFV, CalcRHSofAvec_impl uses the 2-point edge-averaged gradient
  // (G_{i+1} - G_i)/h so curl(grad G) vanishes identically.
  const int g_order = use_ho_fv ? 2 : mag_correction_order;
  const int offset = minghosts + 1 - (g_order / 2);
  grid.loop_allmn_device<0, 0, 0>(
      grid.nghostzones, offset,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const vec<CCTK_REAL, 3> A_vert([&](int i) ARITH_INLINE {
          return calc_avg_e2v(gf_Avecs(i), p, i);
        });
        const smat<CCTK_REAL, 3> g(
            [&](int i, int j) ARITH_INLINE { return gf_g(i, j)(p.I); });
        const vec<CCTK_REAL, 3> betas(
            [&](int i) ARITH_INLINE { return gf_beta(i)(p.I); });
        const CCTK_REAL detg = calc_det(g);
        const CCTK_REAL sqrtg = sqrt(detg);

        G(p.I) = alp(p.I) * Psi(p.I) / sqrtg - calc_contraction(betas, A_vert);
      });
}

} // namespace AsterX

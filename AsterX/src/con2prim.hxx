#ifndef ASTERX_CON2PRIM_HXX
#define ASTERX_CON2PRIM_HXX

#include <loop_device.hxx>

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>
#include <cmath>

#include "c2p.hxx"
#include "c2p_1DEntropy.hxx"
#include "c2p_1DPalenzuela.hxx"
#include "c2p_1DRePrimAnd.hxx"
#include "c2p_2DNoble.hxx"

#include "aster_utils.hxx"
#include "setup_eos.hxx"

namespace AsterX {
using namespace std;
using namespace Loop;
using namespace EOSX;
using namespace Con2PrimFactory;
using namespace AsterUtils;

enum class c2p_solver_t { None, Noble, RePrimAnd, Palenzuela, Entropy };

enum C2PFlag : CCTK_INT {
  C2P_INIT = 0,    // initial value
  C2P_PRIME = 1,   // first solver succeeded
  C2P_SECOND = 2,  // second solver succeeded
  C2P_ENTROPY = 3, // 1‑D Entropy (kappa) solver succeeded
  C2P_ATMO = 5,    // when (cv.dens <= sqrt_detg * rho_atmo_cut) is true
  C2P_ADJ = 6,     // Point Val C2P succeeded with adjustment to cons
  C2P_AVG = 7,     // primitives obtained by neighbour‑averaging
  C2P_FAIL = 8     // when C2P fails
};

template <typename EOSIDType, typename EOSType>
void AsterX_Con2Prim_typeEoS(CCTK_ARGUMENTS, EOSIDType *eos_1p,
                             EOSType *eos_3p) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Con2Prim;
  DECLARE_CCTK_PARAMETERS;

  c2p_solver_t c2p_fir, c2p_sec;

  if (CCTK_EQUALS(c2p_prime, "Noble")) {
    c2p_fir = c2p_solver_t::Noble;
  } else if (CCTK_EQUALS(c2p_prime, "RePrimAnd")) {
    c2p_fir = c2p_solver_t::RePrimAnd;
  } else if (CCTK_EQUALS(c2p_prime, "Palenzuela")) {
    c2p_fir = c2p_solver_t::Palenzuela;
  } else if (CCTK_EQUALS(c2p_prime, "Entropy")) {
    c2p_fir = c2p_solver_t::Entropy;
  } else if (CCTK_EQUALS(c2p_prime, "None")) {
    c2p_fir = c2p_solver_t::None;
  } else {
    CCTK_ERROR("Unknown value for parameter \"c2p_prime\"");
  }

  if (CCTK_EQUALS(c2p_second, "Noble")) {
    c2p_sec = c2p_solver_t::Noble;
  } else if (CCTK_EQUALS(c2p_second, "RePrimAnd")) {
    c2p_sec = c2p_solver_t::RePrimAnd;
  } else if (CCTK_EQUALS(c2p_second, "Palenzuela")) {
    c2p_sec = c2p_solver_t::Palenzuela;
  } else if (CCTK_EQUALS(c2p_second, "Entropy")) {
    c2p_sec = c2p_solver_t::Entropy;
  } else if (CCTK_EQUALS(c2p_second, "None")) {
    c2p_sec = c2p_solver_t::None;
  } else {
    CCTK_ERROR("Unknown value for parameter \"c2p_second\"");
  }

  const vec<GF3D2<const CCTK_REAL>, dim> gf_beta{betax, betay, betaz};

  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};

  const auto c2p_impl = [=] CCTK_DEVICE(
                            const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
    // Note that HydroBaseX gfs are NaN when entering this loop due
    // explicit dependence on conservatives from
    // AsterX -> dependents tag

    // Setting up atmosphere
    CCTK_REAL rho_atm = 0.0;   // dummy initialization
    CCTK_REAL press_atm = 0.0; // dummy initialization
    CCTK_REAL eps_atm = 0.0;   // dummy initialization
    CCTK_REAL temp_atm = 0.0;  // dummy initialization

    CCTK_REAL radial_distance = sqrt(p.x * p.x + p.y * p.y + p.z * p.z);

    // Grading rho
    rho_atm = (radial_distance > r_atmo)
                  ? (rho_abs_min * pow((r_atmo / radial_distance), n_rho_atmo))
                  : rho_abs_min;
    rho_atm = std::max(eos_3p->rgrho.min, rho_atm);

    // Grading temperature or pressure based on either cold or thermal EOS
    if (thermal_eos_atmo) {
      // rho_atm = max(rho_atm, eos_3p->interptable->xmin<0>());

      if (use_press_atmo) {
        press_atm = (radial_distance > r_atmo)
                        ? (p_atmo * pow(r_atmo / radial_distance, n_press_atmo))
                        : p_atmo;
        press_atm = std::max(eos_3p->press_from_rho_temp_ye(
                                 rho_atm, eos_3p->rgtemp.min, Ye_atmo),
                             press_atm);
        eps_atm = eos_3p->eps_from_rho_press_ye(rho_atm, press_atm, Ye_atmo);
        temp_atm = eos_3p->temp_from_rho_eps_ye(rho_atm, eps_atm, Ye_atmo);
      } else {
        temp_atm = (radial_distance > r_atmo)
                       ? (t_atmo * pow(r_atmo / radial_distance, n_temp_atmo))
                       : t_atmo;
        temp_atm = std::max(eos_3p->rgtemp.min, temp_atm);
        // temp_atm = max(temp_atm, eos_3p->interptable->xmin<1>());
        press_atm = eos_3p->press_from_rho_temp_ye(rho_atm, temp_atm, Ye_atmo);
        eps_atm = eos_3p->eps_from_rho_temp_ye(rho_atm, temp_atm, Ye_atmo);
        // eps_atm should be kept consistent with temp_atm, so we do not use
        // the setting below
        // eps_atm =
        //    std::min(std::max(eos_3p->rgeps.min, eps_atm), eos_3p->rgeps.max);
      }

    } else {
      const CCTK_REAL gm1 = eos_1p->gm1_from_rho(rho_atm);
      temp_atm = eos_1p->temp_from_gm1(gm1);
      temp_atm = std::max(eos_3p->rgtemp.min, temp_atm);
      eps_atm = eos_3p->eps_from_rho_temp_ye(rho_atm, temp_atm, Ye_atmo);
      // eps_atm should be kept consistent with temp_atm, so we do not use
      // the setting below
      // eps_atm =
      //    std::min(std::max(eos_3p->rgeps.min, eps_atm), eos_3p->rgeps.max);
      press_atm = eos_3p->press_from_rho_eps_ye(rho_atm, eps_atm, Ye_atmo);
    }
    CCTK_REAL entropy_atm =
        eos_3p->kappa_from_rho_eps_ye(rho_atm, eps_atm, Ye_atmo);
    const CCTK_REAL rho_atmo_cut = rho_atm * (1 + atmo_tol);
    atmosphere atmo(rho_atm, eps_atm, Ye_atmo, press_atm, temp_atm, entropy_atm,
                    rho_atmo_cut);

    // ----- Construct C2P objects -----

    // Construct Noble c2p object:
    c2p_2DNoble c2p_Noble(eos_3p, atmo, max_iter, c2p_tol, alp_thresh, vw_lim,
                          B_lim, rho_BH, eps_BH, vwlim_BH, sigma_max,
                          inv_beta_max, Ye_lenient, use_z, use_temperature,
                          use_press_atmo, soft_root_convergence,
                          soft_root_width_factor);

    // Construct RePrimAnd c2p object:
    c2p_1DRePrimAnd c2p_RPA(eos_3p, atmo, max_iter, c2p_tol, alp_thresh, vw_lim,
                            B_lim, rho_BH, eps_BH, vwlim_BH, sigma_max,
                            inv_beta_max, Ye_lenient, use_z, use_temperature,
                            use_press_atmo, soft_root_convergence,
                            soft_root_width_factor);

    // Construct Palenzuela c2p object:
    c2p_1DPalenzuela c2p_Pal(eos_3p, atmo, max_iter, c2p_tol, alp_thresh,
                             vw_lim, B_lim, rho_BH, eps_BH, vwlim_BH, sigma_max,
                             inv_beta_max, Ye_lenient, use_z, use_temperature,
                             use_press_atmo, soft_root_convergence,
                             soft_root_width_factor);

    // Construct Entropy c2p object:
    c2p_1DEntropy c2p_Ent(eos_3p, atmo, max_iter, c2p_tol, alp_thresh, vw_lim,
                          B_lim, rho_BH, eps_BH, vwlim_BH, sigma_max,
                          inv_beta_max, Ye_lenient, use_z, use_temperature,
                          use_press_atmo, soft_root_convergence,
                          soft_root_width_factor);

    // ----------

    /* Get lapse */
    const CCTK_REAL alp_avg = calc_avg_v2c(alp, p);

    /* Get shift */
    const vec<CCTK_REAL, 3> beta_avg(
        [&](int i) ARITH_INLINE { return calc_avg_v2c(gf_beta(i), p); });

    /* Get covariant metric */
    const smat<CCTK_REAL, 3> glo(
        [&](int i, int j) ARITH_INLINE { return calc_avg_v2c(gf_g(i, j), p); });

    /* Get mask */
    CCTK_REAL mask_local = use_mask ? calc_avg_v2c(aster_mask_vc, p) : 1.0;

    /* Calculate inverse of 3-metric */
    const CCTK_REAL spatial_detg = calc_det(glo);
    const CCTK_REAL sqrt_detg = sqrt(spatial_detg);

    vec<CCTK_REAL, 3> v_up{saved_velx(p.I), saved_vely(p.I), saved_velz(p.I)};
    vec<CCTK_REAL, 3> v_low = calc_contraction(glo, v_up);
    CCTK_REAL zsq{0.0};

    // TODO: Debug code to capture v>1 early,
    // remove soon
    const CCTK_REAL vsq = calc_contraction(v_low, v_up);
    if (vsq >= 1.0) {
      CCTK_REAL wlim = sqrt(1.0 + vw_lim * vw_lim);
      CCTK_REAL vlim = vw_lim / wlim;
      v_up *= vlim / sqrt(vsq);
      v_low *= vlim / sqrt(vsq);
      zsq = vw_lim * vw_lim;
    } else {
      zsq = vsq / (1.0 - vsq);
    }

    // CCTK_REAL wlor = calc_wlorentz(v_low, v_up);
    CCTK_REAL wlor = sqrt(1.0 + zsq);

    // We don't write back conservatives for the FV HO case
    // See code inside next if condition
    bool write_back_cons = true;
    cons_vars cv;

    if (use_ho_fv) {
      write_back_cons = false;
      // Note that cv are densitized, i.e. they all include sqrt_detg
      cv = cons_vars{dens_pv(p.I), {momx_pv(p.I), momy_pv(p.I), momz_pv(p.I)},
                     tau_pv(p.I),  DYe_pv(p.I),
                     DEnt_pv(p.I), {dBx(p.I), dBy(p.I), dBz(p.I)}};
    } else {
      // Note that cv are densitized, i.e. they all include sqrt_detg
      cv = cons_vars{dens(p.I), {momx(p.I), momy(p.I), momz(p.I)},
                     tau(p.I),  DYe(p.I),
                     DEnt(p.I), {dBx(p.I), dBy(p.I), dBz(p.I)}};
    }

    // Undensitized magnetic fields
    const vec<CCTK_REAL, 3> Bup{cv.dBvec(0) / sqrt_detg,
                                cv.dBvec(1) / sqrt_detg,
                                cv.dBvec(2) / sqrt_detg};

    prim_vars pv;
    prim_vars pv_seeds{saved_rho(p.I),
                       saved_eps(p.I),
                       saved_Ye(p.I),
                       eos_3p->press_from_rho_eps_ye(
                           saved_rho(p.I), saved_eps(p.I), saved_Ye(p.I)),
                       temperature(p.I),
                       eos_3p->kappa_from_rho_eps_ye(
                           saved_rho(p.I), saved_eps(p.I), saved_Ye(p.I)),
                       v_up,
                       wlor,
                       Bup};

    /* set flag to success */
    bool c2p_flag_local = true;
    CCTK_INT c2p_flag_code = C2P_INIT;
    bool call_c2p = true;

    // Check if point is below atmosphere, and if atmosphere obeys magnetization
    // limits (RPA only). Magnetization limits are currently only applied for RPA C2P, 
    // while they are not obeyed in the other cases in the atmopshere -> TODO
    const CCTK_REAL b2_atm = calc_norm(Bup, glo);
    const bool set_atmo = (cv.dens <= sqrt_detg * rho_atmo_cut) &&
                          (c2p_off_floor_strict ||
                           ((b2_atm / rho_atm <= sigma_max) &&
                            (b2_atm / (2 * press_atm) <= inv_beta_max)));
    if (set_atmo) {
      pv.Bvec = Bup;
      atmo.set(pv, cv, glo);
      //atmo.set(pv_seeds);
      c2p_flag_code = C2P_ATMO;
      call_c2p = false;
    }

    // Modifying primitive seeds within BH interiors before C2Ps are called
    // NOTE: By default, alp_thresh=0 so the if condition below is never
    // triggered. One must be very careful when using this functionality and
    // must correctly set alp_thresh, rho_BH, eps_BH and vwlim_BH in the parfile

    if (alp_avg < alp_thresh) {
      mask_local = 0.0;
    }
    aster_mask_cc(p.I) = mask_local;

    if (excise) {

      if (mask_local != 1.0) {
        c2p_Noble.bh_interior<EOSType, false>(eos_3p, pv_seeds, cv, glo);
        pv = pv_seeds;
        write_back_cons = true;
        call_c2p = false;
      }
    }

    // Construct error report object:
    c2p_report rep_first;
    c2p_report rep_second;
    c2p_report rep_ent;

    // Limit conservatives before calling C2P
    c2p_Noble.cons_floors_and_ceilings(eos_3p, cv, glo, tauFluid_atmo, write_back_cons);

    // ----- ----- C2P ----- -----

    if (call_c2p) {

      // Calling the first C2P
      c2p_flag_code = C2P_PRIME;
#define C2P_SOLVER c2p_fir
#define C2P_REPORT rep_first
#include "con2prim_solve.inc"

      if (rep_first.failed()) {
        c2p_flag_code = C2P_SECOND;

        if (debug_mode) {
          printf("First C2P failed :( \n");
          rep_first.debug_message();
          printf("Calling the back up C2P.. \n");
        }

        // Calling the second C2P
#define C2P_SOLVER c2p_sec
#define C2P_REPORT rep_second
#include "con2prim_solve.inc"
      } else if (rep_first.adjust_cons) {
	      write_back_cons = true;
      }

      if (rep_first.failed() && rep_second.failed()) {
        bool failed = true;

        if (use_entropy_fix) {

          c2p_flag_code = C2P_ENTROPY;
          c2p_Ent.solve(eos_3p, pv, cv, alp_avg, beta_avg, glo, rep_ent);

          failed = rep_ent.failed();
          if (!failed && rep_ent.adjust_cons)
            write_back_cons = true;
        }
        if (failed) {

          c2p_flag_local = false;
          c2p_flag_code = C2P_FAIL;

          if (debug_mode) {
            printf(use_entropy_fix
                       ? "Entropy C2P failed. Setting point to atmosphere.\n"
                       : "Second C2P failed too :( :( \n");
            (use_entropy_fix ? rep_ent : rep_second).debug_message();
            printf(
                "WARNING: \n"
                "C2Ps failed. Printing cons and saved prims before set to "
                "atmo: \n"
                "cctk_iteration = %i \n "
                "x, y, z = %26.16e, %26.16e, %26.16e \n "
                "dens = %26.16e \n tau = %26.16e \n momx = %26.16e \n "
                "momy = %26.16e \n momz = %26.16e \n dBx = %26.16e \n "
                "dBy = %26.16e \n dBz = %26.16e \n "
                "saved_rho = %26.16e \n saved_eps = %26.16e \n press= %26.16e "
                "\n "
                "saved_velx = %26.16e \n saved_vely = %26.16e \n saved_velz = "
                "%26.16e \n "
                "Bvecx = %26.16e \n Bvecy = %26.16e \n "
                "Bvecz = %26.16e \n "
                "Avec_x = %26.16e \n Avec_y = %26.16e \n Avec_z = %26.16e \n ",
                cctk_iteration, p.x, p.y, p.z, dens(p.I), tau(p.I), momx(p.I),
                momy(p.I), momz(p.I), dBx(p.I), dBy(p.I), dBz(p.I), pv.rho,
                pv.eps, pv.press, pv.vel(0), pv.vel(1), pv.vel(2), pv.Bvec(0),
                pv.Bvec(1), pv.Bvec(2),
                // rho(p.I), eps(p.I), press(p.I), velx(p.I), vely(p.I),
                // velz(p.I), Bvecx(p.I), Bvecy(p.I), Bvecz(p.I),
                Avec_x(p.I), Avec_y(p.I), Avec_z(p.I));
          }

          if (mask_local != 1.0) {
            // Failure inside mask
            c2p_Noble.bh_interior<EOSType, false>(eos_3p, pv_seeds, cv, glo);
            pv = pv_seeds;
          } else {
            // Failure outside, set to atmo
            cv.dBvec(0) = sqrt_detg * Bup(0);
            cv.dBvec(1) = sqrt_detg * Bup(1);
            cv.dBvec(2) = sqrt_detg * Bup(2);
            pv.Bvec = Bup;
            atmo.set(pv, cv, glo);
          }
	        write_back_cons = true;
        }
      } else if (rep_first.failed() && rep_second.adjust_cons) {
	      write_back_cons = true;
      }

      // Inside mask, C2P success
      if ((mask_local != 1.0) && c2p_flag_local) {
        c2p_Noble.bh_interior<EOSType, true>(eos_3p, pv, cv, glo);
        write_back_cons = true;
      }
    }

    con2prim_flag(p.I) = c2p_flag_code;

    // ----- ----- C2P ----- -----

    // ----- Write to gfs -----

    // dummy vars
    CCTK_REAL Ex, Ey, Ez;

    // Write back pv
    pv.scatter(rho(p.I), eps(p.I), Ye(p.I), press(p.I), temperature(p.I),
               entropy(p.I), velx(p.I), vely(p.I), velz(p.I), wlor, Bvecx(p.I),
               Bvecy(p.I), Bvecz(p.I), Ex, Ey, Ez);

    zvec_x(p.I) = wlor * pv.vel(0);
    zvec_y(p.I) = wlor * pv.vel(1);
    zvec_z(p.I) = wlor * pv.vel(2);

    svec_x(p.I) =
        (pv.rho + pv.rho * pv.eps + pv.press) * wlor * wlor * pv.vel(0);
    svec_y(p.I) =
        (pv.rho + pv.rho * pv.eps + pv.press) * wlor * wlor * pv.vel(1);
    svec_z(p.I) =
        (pv.rho + pv.rho * pv.eps + pv.press) * wlor * wlor * pv.vel(2);

    // Write back cv
    if (use_ho_fv) {
      cv.scatter(dens_pv(p.I), momx_pv(p.I), momy_pv(p.I), momz_pv(p.I), tau_pv(p.I), DYe_pv(p.I),
                 DEnt_pv(p.I), dBx(p.I), dBy(p.I), dBz(p.I));
      if (write_back_cons && (c2p_flag_code < 6))
        con2prim_flag(p.I) = C2P_ADJ;
    } else {
      cv.scatter(dens(p.I), momx(p.I), momy(p.I), momz(p.I), tau(p.I), DYe(p.I),
                 DEnt(p.I), dBx(p.I), dBy(p.I), dBz(p.I));
    }

    // Update saved prims
    // saved_rho(p.I) = rho(p.I);
    // saved_velx(p.I) = velx(p.I);
    // saved_vely(p.I) = vely(p.I);
    // saved_velz(p.I) = velz(p.I);
    // saved_eps(p.I) = eps(p.I);
    // saved_Ye(p.I) = Ye(p.I);

    // Compute diagnostics
    v_low = calc_contraction(glo, pv.vel);
    const vec<CCTK_REAL, 3> B_low = calc_contraction(glo, pv.Bvec);

    const CCTK_REAL alp_b0 = wlor * calc_contraction(pv.Bvec, v_low);

    const CCTK_REAL B2 = calc_contraction(pv.Bvec, B_low);
    const CCTK_REAL bsq = (B2 + alp_b0 * alp_b0) / (wlor * wlor);

    w_lorentz(p.I) = wlor;
    B_norm(p.I) = sqrt(B2);
    b2small(p.I) = bsq;
    volform(p.I) = sqrt_detg;
  };

  cctk_grid.loop_all_device<1, 1, 1>(grid.nghostzones, c2p_impl);
}

} // namespace AsterX

// One instance; each con2prim_*.cxx compiles those of one gas law
#define ASTERX_CON2PRIM(COLD, GAS)                                             \
  template void AsterX::AsterX_Con2Prim_typeEoS<EOSX::COLD, EOSX::GAS>(        \
      CCTK_ARGUMENTS, EOSX::COLD *, EOSX::GAS *)

#endif // ASTERX_CON2PRIM_HXX

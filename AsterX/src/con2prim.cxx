#include <loop_device.hxx>

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>
#include <cmath>

#include "hofv_options.hxx"
#include "c2p.hxx"
#include "c2p_1DEntropy.hxx"
#include "c2p_1DPalenzuela.hxx"
#include "c2p_1DRePrimAnd.hxx"
#include "c2p_2DNoble.hxx"

#include "aster_utils.hxx"
#include "setup_eos.hxx"
#include "resistive/resistive_c2p.hxx"
#include "resistive/resistive_grid.hxx"

namespace AsterX {
using namespace std;
using namespace Loop;
using namespace EOSX;
using namespace Con2PrimFactory;
using namespace AsterUtils;

enum class eos_3param { IdealGas, Hybrid, Tabulated };
enum class c2p_first_t { None, Noble, RePrimAnd, Palenzuela, Entropy };
enum class c2p_second_t { None, Noble, RePrimAnd, Palenzuela, Entropy };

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

template <typename EOSIDType, typename EOSType, bool resistive = false>
void AsterX_Con2Prim_typeEoS(CCTK_ARGUMENTS, EOSIDType *eos_1p,
                             EOSType *eos_3p) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Con2Prim;
  DECLARE_CCTK_PARAMETERS;

  c2p_first_t c2p_fir;
  c2p_second_t c2p_sec;

  if (CCTK_EQUALS(c2p_prime, "Noble")) {
    c2p_fir = c2p_first_t::Noble;
  } else if (CCTK_EQUALS(c2p_prime, "RePrimAnd")) {
    c2p_fir = c2p_first_t::RePrimAnd;
  } else if (CCTK_EQUALS(c2p_prime, "Palenzuela")) {
    c2p_fir = c2p_first_t::Palenzuela;
  } else if (CCTK_EQUALS(c2p_prime, "Entropy")) {
    c2p_fir = c2p_first_t::Entropy;
  } else if (CCTK_EQUALS(c2p_prime, "None")) {
    c2p_fir = c2p_first_t::None;
  } else {
    CCTK_ERROR("Unknown value for parameter \"c2p_prime\"");
  }

  if (CCTK_EQUALS(c2p_second, "Noble")) {
    c2p_sec = c2p_second_t::Noble;
  } else if (CCTK_EQUALS(c2p_second, "RePrimAnd")) {
    c2p_sec = c2p_second_t::RePrimAnd;
  } else if (CCTK_EQUALS(c2p_second, "Palenzuela")) {
    c2p_sec = c2p_second_t::Palenzuela;
  } else if (CCTK_EQUALS(c2p_second, "Entropy")) {
    c2p_sec = c2p_second_t::Entropy;
  } else if (CCTK_EQUALS(c2p_second, "None")) {
    c2p_sec = c2p_second_t::None;
  } else {
    CCTK_ERROR("Unknown value for parameter \"c2p_second\"");
  }

  const vec<GF3D2<const CCTK_REAL>, dim> gf_beta{betax, betay, betaz};

  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const int mio = metric_order(); // gpu4 E2 (S3)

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

    /* Lapse, shift and covariant metric at the cell centre. gpu4 E2 (S3):
       mio = 4 uses the 4-point vertex-to-centre interpolation;
       the default (2) arm keeps the v1 expressions verbatim (bit identity). */
    /* Get lapse */
    const CCTK_REAL alp_avg =
        mio == 4 ? calc_metric_v2c<4>(alp, gf_beta, gf_g, p).alp
                 : calc_avg_v2c(alp, p);

    /* Get shift */
    const vec<CCTK_REAL, 3> beta_avg =
        mio == 4 ? calc_metric_v2c<4>(alp, gf_beta, gf_g, p).beta
                 : vec<CCTK_REAL, 3>(
                       [&](int i) ARITH_INLINE { return calc_avg_v2c(gf_beta(i), p); });

    /* Get covariant metric */
    const smat<CCTK_REAL, 3> glo =
        mio == 4 ? calc_metric_v2c<4>(alp, gf_beta, gf_g, p).g
                 : smat<CCTK_REAL, 3>([&](int i, int j) ARITH_INLINE {
                     return calc_avg_v2c(gf_g(i, j), p);
                   });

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
      switch (c2p_fir) {
      case c2p_first_t::Noble: {
        c2p_Noble.solve(eos_3p, pv, pv_seeds, cv, alp_avg, beta_avg, glo,
                        rep_first, use_entropy_fix);
        break;
      }
      case c2p_first_t::RePrimAnd: {
        c2p_RPA.solve(eos_3p, pv, cv, alp_avg, beta_avg, glo, rep_first,
                      use_entropy_fix);
        break;
      }
      case c2p_first_t::Palenzuela: {
        c2p_Pal.solve(eos_3p, pv, cv, alp_avg, beta_avg, glo, rep_first,
                      use_entropy_fix);
        break;
      }
      case c2p_first_t::Entropy: {
        c2p_Ent.solve(eos_3p, pv, cv, alp_avg, beta_avg, glo, rep_first);
        break;
      }
      case c2p_first_t::None: {
        // solve not called, pv remains unwritten
        break;
      }
      default:
        assert(0);
      }

      if (rep_first.failed()) {
        c2p_flag_code = C2P_SECOND;

        if (debug_mode) {
          printf("First C2P failed :( \n");
          rep_first.debug_message();
          printf("Calling the back up C2P.. \n");
        }

        // Calling the second C2P
        switch (c2p_sec) {
        case c2p_second_t::Noble: {
          c2p_Noble.solve(eos_3p, pv, pv_seeds, cv, alp_avg, beta_avg, glo,
                          rep_second, use_entropy_fix);
          break;
        }
        case c2p_second_t::RePrimAnd: {
          c2p_RPA.solve(eos_3p, pv, cv, alp_avg, beta_avg, glo, rep_second,
                        use_entropy_fix);
          break;
        }
        case c2p_second_t::Palenzuela: {
          c2p_Pal.solve(eos_3p, pv, cv, alp_avg, beta_avg, glo, rep_second,
                        use_entropy_fix);
          break;
        }
        case c2p_second_t::Entropy: {
          c2p_Ent.solve(eos_3p, pv, cv, alp_avg, beta_avg, glo, rep_second);
          break;
        }
        case c2p_second_t::None: {
          // solve not called, pv remains unwritten
          break;
        }
        default:
          assert(0);
        }
      } else if (rep_first.adjust_cons) {
	      write_back_cons = true;
      }

      if (rep_first.failed() && rep_second.failed()) {

        if (use_entropy_fix) {

          c2p_flag_code = C2P_ENTROPY;
          c2p_Ent.solve(eos_3p, pv, cv, alp_avg, beta_avg, glo, rep_ent);

          if (rep_ent.failed()) {

            c2p_flag_local = false;
            c2p_flag_code = C2P_FAIL;

            if (debug_mode) {
              printf("Entropy C2P failed. Setting point to atmosphere.\n");
              rep_ent.debug_message();
              printf("WARNING: \n"
                     "C2Ps failed. Printing cons and saved prims before set to "
                     "atmo: \n"
                     "cctk_iteration = %i \n "
                     "x, y, z = %26.16e, %26.16e, %26.16e \n "
                     "dens = %26.16e \n tau = %26.16e \n momx = %26.16e \n "
                     "momy = %26.16e \n momz = %26.16e \n dBx = %26.16e \n "
                     "dBy = %26.16e \n dBz = %26.16e \n "
                     "saved_rho = %26.16e \n saved_eps = %26.16e \n press= "
                     "%26.16e "
                     "\n "
                     "saved_velx = %26.16e \n saved_vely = %26.16e \n "
                     "saved_velz = "
                     "%26.16e \n "
                     "Bvecx = %26.16e \n Bvecy = %26.16e \n "
                     "Bvecz = %26.16e \n "
                     "Avec_x = %26.16e \n Avec_y = %26.16e \n Avec_z = %26.16e "
                     "\n ",
                     cctk_iteration, p.x, p.y, p.z, dens(p.I), tau(p.I),
                     momx(p.I), momy(p.I), momz(p.I), dBx(p.I), dBy(p.I),
                     dBz(p.I), pv.rho, pv.eps, pv.press, pv.vel(0), pv.vel(1),
                     pv.vel(2), pv.Bvec(0), pv.Bvec(1), pv.Bvec(2),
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

          } else if (rep_ent.adjust_cons) {
            write_back_cons = true;
	        }

        } else {

          c2p_flag_local = false;
          c2p_flag_code = C2P_FAIL;

          if (debug_mode) {
            printf("Second C2P failed too :( :( \n");
            rep_second.debug_message();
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

  if constexpr (!resistive) {
    cctk_grid.loop_all_device<1, 1, 1>(grid.nghostzones, c2p_impl);
  } else {
    // c2p_fixedE at the stored E = dEvec / sqrt(gamma); the
    // conserved variables are read only. A failed cell keeps the
    // saved_prims seed with p, T, s from the EOS and resistive_c2p_outcome = failed.
    // It is not counted in the flagged entry of RESISTIVE-COUNTERS, which counts
    // implicit solves only; the end-of-step repair reports it (RESISTIVE-REPAIR
    // n_reset, and the fail streak). saved_prims is written on success. Below the atmosphere cut the cell takes the
    // graded atmosphere state as adjusted; the totals are reset by the
    // end-of-step repair.
    using namespace Resistive;
    CCTK_INT *const cnt = stage_counters();
    // Under HOFV (e3) the recovery reads the point values of the totals and of E.
    using GFc = GF3D2<const CCTK_REAL>;
    const vec<GFc, 3> gf_dE = use_ho_fv ? vec<GFc, 3>{cgf(dEx_pv), cgf(dEy_pv), cgf(dEz_pv)}
                                    : vec<GFc, 3>{cgf(dEx), cgf(dEy), cgf(dEz)};
    const vec<GFc, 7> U = use_ho_fv ? vec<GFc, 7>{cgf(dens_pv), cgf(momx_pv), cgf(momy_pv), cgf(momz_pv), cgf(tau_pv), cgf(DYe_pv), cgf(DEnt_pv)}
                                    : vec<GFc, 7>{cgf(dens), cgf(momx), cgf(momy), cgf(momz), cgf(tau), cgf(DYe), cgf(DEnt)};
    grid.loop_all_device<1, 1, 1>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const metric3 m = cell_metric(alp, gf_beta, gf_g, p, mio);
          CCTK_REAL mask_local = use_mask ? calc_avg_v2c(aster_mask_vc, p) : 1.0;
          if (m.alp < alp_thresh)
            mask_local = 0.0;
          aster_mask_cc(p.I) = mask_local;
          const bool excised = excise && (mask_local != 1.0);
          const atmosphere atmo = graded_atmosphere(
              eos_1p, eos_3p, sqrt(p.x * p.x + p.y * p.y + p.z * p.z), r_atmo,
              rho_abs_min, n_rho_atmo, thermal_eos_atmo, use_press_atmo, p_atmo,
              n_press_atmo, t_atmo, n_temp_atmo, Ye_atmo, atmo_tol);
          cons_vars cv{U(0)(p.I), {U(1)(p.I), U(2)(p.I), U(3)(p.I)}, U(4)(p.I),
                       U(5)(p.I), U(6)(p.I), {dBx(p.I), dBy(p.I), dBz(p.I)}};
          const vec<CCTK_REAL, 3> E(
              [&](int i) ARITH_INLINE { return gf_dE(i)(p.I) / m.sqrtg; });
          const vec<CCTK_REAL, 3> B(
              [&](int i) ARITH_INLINE { return cv.dBvec(i) / m.sqrtg; });
          prim_vars pv;
          c2p_fixedE_outcome out = c2p_fixedE_outcome::adjusted;
          if (excised) {
            pv = bh_interior_state(*eos_3p, m, E, B, cv.mom, rho_BH, eps_BH,
                                   vwlim_BH, atmo.ye_atmo);
          } else {
            // Seed as the ideal path: saved velocity, capped at vw_lim if v >= 1.
            vec<CCTK_REAL, 3> v{saved_velx(p.I), saved_vely(p.I), saved_velz(p.I)};
            const CCTK_REAL vsq = dot3(m, v, v);
            const CCTK_REAL zsq = vsq < 1 ? vsq / (1 - vsq) : vw_lim * vw_lim;
            if (vsq >= 1)
              v *= vw_lim / sqrt(1 + zsq) / sqrt(vsq);
            CCTK_REAL rs = saved_rho(p.I), es = saved_eps(p.I), ys = saved_Ye(p.I);
            pv = prim_vars(rs, es, ys, eos_3p->press_from_rho_eps_ye(rs, es, ys),
                           eos_3p->temp_from_rho_eps_ye(rs, es, ys),
                           eos_3p->kappa_from_rho_eps_ye(rs, es, ys), v,
                           sqrt(1 + zsq), B);
            if (cv.dens <= m.sqrtg * atmo.rho_cut)
              pv = prim_vars(atmo.rho_atmo, atmo.eps_atmo, atmo.ye_atmo,
                             atmo.press_atmo, atmo.temp_atmo, atmo.entropy_atmo,
                             {0, 0, 0}, 1, B);
            else {
              // ideal_solver_call runs the temperature floor (use_pressure_atmo = no);
              // floors are tests only here, so it sees the EOS minimum.
              atmosphere atmo_solve = atmo;
              atmo_solve.temp_atmo = eos_3p->rgtemp.min;
              out = c2p_fixedE(c2p_tol, max_iter, atmo_solve).solve(*eos_3p, pv, cv, m, E);
            }
          }
          if (!excised && out == c2p_fixedE_outcome::adjusted)
            atomics::Add(cnt + cnt_adjusted, CCTK_INT(1));
          con2prim_flag(p.I) =
              out == c2p_fixedE_outcome::failed ? C2P_FAIL : C2P_PRIME;
          resistive_c2p_outcome(p.I) = CCTK_REAL(int(out));
          CCTK_REAL Ex, Ey, Ez;
          pv.scatter(rho(p.I), eps(p.I), Ye(p.I), press(p.I), temperature(p.I),
                     entropy(p.I), velx(p.I), vely(p.I), velz(p.I), pv.w_lor,
                     Bvecx(p.I), Bvecy(p.I), Bvecz(p.I), Ex, Ey, Ez);
          Evecx(p.I) = E(0);
          Evecy(p.I) = E(1);
          Evecz(p.I) = E(2);
          const CCTK_REAL W = pv.w_lor, hW2 = (pv.rho * (1 + pv.eps) + pv.press) * W * W;
          zvec_x(p.I) = W * pv.vel(0);
          zvec_y(p.I) = W * pv.vel(1);
          zvec_z(p.I) = W * pv.vel(2);
          svec_x(p.I) = hW2 * pv.vel(0);
          svec_y(p.I) = hW2 * pv.vel(1);
          svec_z(p.I) = hW2 * pv.vel(2);
          if (out != c2p_fixedE_outcome::failed) {
            saved_rho(p.I) = pv.rho;
            saved_eps(p.I) = pv.eps;
            saved_Ye(p.I) = pv.Ye;
            saved_velx(p.I) = pv.vel(0);
            saved_vely(p.I) = pv.vel(1);
            saved_velz(p.I) = pv.vel(2);
          }
          w_lorentz(p.I) = W;
          B_norm(p.I) = sqrt(dot3(m, pv.Bvec, pv.Bvec));
          b2small(p.I) = comoving_b2(m, W, pv.vel, em_state{E, B});
          volform(p.I) = m.sqrtg;
        });
  }
}

extern "C" void AsterX_Con2Prim(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS_AsterX_Con2Prim;
  DECLARE_CCTK_PARAMETERS;

  if (CCTK_EQUALS(evolution_eos, "Hybrid") && thermal_eos_atmo) {
    CCTK_ERROR("Hybrid EOS does not implement *_from_rho_temp_ye; set "
               "Con2PrimFactory::thermal_eos_atmo = no.");
  }
  if (CCTK_EQUALS(evolution_eos, "Tabulated3d") && !use_temperature) {
    CCTK_ERROR("Tabulated3d requires Con2PrimFactory::use_temperature = yes.");
  }
  if (CCTK_EQUALS(evolution_eos, "Tabulated3d") && use_press_atmo) {
    CCTK_ERROR("Tabulated3d does not support eps_from_rho_press_ye; set "
               "Con2PrimFactory::use_press_atmo = no.");
  }

  // defining EOS objects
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

  switch (eos_3p_type) {
  case eos_3param::IdealGas: {
    // Get local eos objects
    auto eos_1p_poly = global_eos_1p_poly;
    auto eos_3p_ig = global_eos_3p_ig;

    if (use_resistive) // the resistive variant is IdealGas only
      AsterX_Con2Prim_typeEoS<std::remove_pointer_t<decltype(eos_1p_poly)>,
                              std::remove_pointer_t<decltype(eos_3p_ig)>, true>(
          CCTK_PASS_CTOC, eos_1p_poly, eos_3p_ig);
    else
      AsterX_Con2Prim_typeEoS(CCTK_PASS_CTOC, eos_1p_poly, eos_3p_ig);
    break;
  }
  case eos_3param::Hybrid: {
    if (global_eos_3p_hyb_pwpoly) {
      // pwpoly cold + pwpoly-hybrid
      auto eos_cold = global_eos_1p_pwpoly;
      auto eos_3p_hyb = global_eos_3p_hyb_pwpoly;

      if (!eos_cold) {
        CCTK_ERROR("Hybrid(PWPolytropic) selected but no pwpoly cold EOS was "
                   "initialized");
      }
      AsterX_Con2Prim_typeEoS(CCTK_PASS_CTOC, eos_cold, eos_3p_hyb);

    } else if (global_eos_3p_hyb_poly) {
      // poly cold + poly-hybrid
      auto eos_cold = global_eos_1p_poly;
      auto eos_3p_hyb = global_eos_3p_hyb_poly;

      if (!eos_cold) {
        CCTK_ERROR("Hybrid(Polytropic) selected but no polytropic cold EOS was "
                   "initialized");
      }
      AsterX_Con2Prim_typeEoS(CCTK_PASS_CTOC, eos_cold, eos_3p_hyb);

    } else {
      CCTK_ERROR(
          "Hybrid EOS selected but no hybrid EOS object was initialized");
    }

    break;
  }
  case eos_3param::Tabulated: {
    // Get local eos objects
    auto eos_1p_poly = global_eos_1p_poly;
    auto eos_3p_tab3d = global_eos_3p_tab3d;

    AsterX_Con2Prim_typeEoS(CCTK_PASS_CTOC, eos_1p_poly, eos_3p_tab3d);
    break;
  }
  default:
    assert(0);
  }
}

extern "C" void AsterX_Con2Prim_Interpolate_Failed(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Con2Prim_Interpolate_Failed;
  DECLARE_CCTK_PARAMETERS;

  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const vec<GF3D2<CCTK_REAL>, 6> gf_prims{rho, velx, vely, velz, eps, press};
  const vec<GF3D2<CCTK_REAL>, 5> gf_cons{dens, momx, momy, momz, tau};

  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        if (con2prim_flag(p.I) == C2P_FAIL) {

          const vec<CCTK_REAL, 6> flag_nbs = get_neighbors(con2prim_flag, p);
          const vec<CCTK_REAL, 6> rho_nbs = get_neighbors(rho, p);
          const vec<CCTK_REAL, 6> velx_nbs = get_neighbors(velx, p);
          const vec<CCTK_REAL, 6> vely_nbs = get_neighbors(vely, p);
          const vec<CCTK_REAL, 6> velz_nbs = get_neighbors(velz, p);
          const vec<CCTK_REAL, 6> eps_nbs = get_neighbors(eps, p);
          const vec<CCTK_REAL, 6> press_nbs = get_neighbors(press, p);
          const vec<CCTK_REAL, 6> saved_rho_nbs = get_neighbors(saved_rho, p);
          const vec<CCTK_REAL, 6> saved_velx_nbs = get_neighbors(saved_velx, p);
          const vec<CCTK_REAL, 6> saved_vely_nbs = get_neighbors(saved_vely, p);
          const vec<CCTK_REAL, 6> saved_velz_nbs = get_neighbors(saved_velz, p);
          const vec<CCTK_REAL, 6> saved_eps_nbs = get_neighbors(saved_eps, p);

          const auto good_nb = [&](int i) ARITH_INLINE -> CCTK_REAL {
            const CCTK_INT flag_i = CCTK_INT(flag_nbs(i));
            return ((flag_i != C2P_FAIL) && (flag_i != C2P_INIT))
                       ? CCTK_REAL(1)
                       : CCTK_REAL(0);
          };

          const CCTK_REAL sum_nbs =
              sum<6>([&](int i) ARITH_INLINE { return good_nb(i); });
          if (sum_nbs <= CCTK_REAL(0)) {
            return;
          }

          rho(p.I) = sum<6>([&](int i) ARITH_INLINE {
                       return good_nb(i) * rho_nbs(i);
                     }) /
                     sum_nbs;
          velx(p.I) = sum<6>([&](int i) ARITH_INLINE {
                        return good_nb(i) * velx_nbs(i);
                      }) /
                      sum_nbs;
          vely(p.I) = sum<6>([&](int i) ARITH_INLINE {
                        return good_nb(i) * vely_nbs(i);
                      }) /
                      sum_nbs;
          velz(p.I) = sum<6>([&](int i) ARITH_INLINE {
                        return good_nb(i) * velz_nbs(i);
                      }) /
                      sum_nbs;
          eps(p.I) = sum<6>([&](int i) ARITH_INLINE {
                       return good_nb(i) * eps_nbs(i);
                     }) /
                     sum_nbs;
          press(p.I) = sum<6>([&](int i) ARITH_INLINE {
                         return good_nb(i) * press_nbs(i);
                       }) /
                       sum_nbs;

          /* reset flag */
          con2prim_flag(p.I) = C2P_AVG;

          // set to atmos
          /*
          if (rho(p.I) <= rho_abs_min * (1 + atmo_tol))
          {
            const smat<CCTK_REAL, 3> g3_avg([&](int i, int j) ARITH_INLINE
                                            { return calc_avg_v2c(gf_g(i, j),
          p); }); const CCTK_REAL sqrtg = sqrt(calc_det(g3_avg)); const
          vec<CCTK_REAL, 3> Bup{Bvecx(p.I), Bvecy(p.I), Bvecz(p.I)}; const
          vec<CCTK_REAL, 3> Blow = calc_contraction(g3_avg, Bup); const
          CCTK_REAL Bsq = calc_contraction(Bup, Blow);

            set_to_atmosphere(rho_abs_min, poly_K, gamma, sqrtg, Bsq, gf_prims,
                              gf_cons, p);
          };
          */
          saved_rho(p.I) = rho(p.I);
          saved_velx(p.I) = velx(p.I);
          saved_vely(p.I) = vely(p.I);
          saved_velz(p.I) = velz(p.I);
          saved_eps(p.I) = eps(p.I);
        }
      });
}

} // namespace AsterX

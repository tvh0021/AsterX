#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <loop_device.hxx>

#include "aster_utils.hxx"
#include "resistive/resistive_em.hxx"

namespace AsterX {
using namespace std;
using namespace Loop;
using namespace Arith;
using namespace AsterUtils;

template <int interp_order, bool resistive = false>
void Tmunu(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Tmunu;
  DECLARE_CCTK_PARAMETERS;

  /* There are at least two strategies to update vertex-centered Tmunu
   * 1) Use cell-centered mhd variables to first compute cell-centered Tmunu
   * grid-functions, then interpolate cell-centered Tmunu to vertex-centered
   * Tmunu.
   * 2) First, interpolate all mhd quantities to the vertex and then
   * update vertex-centered Tmunu.
   *
   * NOTE: Here, we adopt the (2) strategy.
   * TODO: Include higher order interpolation
   *
   */

  const bool use_v_vec = CCTK_EQUALS(recon_type, "v_vec");

  /* grid functions */
  const vec<GF3D2<const CCTK_REAL>, dim> gf_vels{velx, vely, velz};
  const vec<GF3D2<const CCTK_REAL>, dim> gf_zvecs{zvec_x, zvec_y, zvec_z};
  const vec<GF3D2<const CCTK_REAL>, dim> gf_Bvecs{Bvecx, Bvecy, Bvecz};

  /* Loop over vertex-centers for the entire grid (0 to n-1 cells in each
   * direction) */
  // The interpolation is tmunu_body.inc, shared with the resistive lambda,
  // so the ideal lambda names nothing resistive.
  if constexpr (!resistive) {
  grid.loop_int_device<0, 0, 0>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
#include "tmunu_body.inc"

        /* Computing [ \rho(1+\epsilon) + Pgas ]*W^2 = \rho * h * W^2 */
        const CCTK_REAL rhoenthalpyW2 =
            (rho_avg * (1.0 + eps_avg) + press_avg) * w_lor * w_lor;

        /* Computing lower components of 4-velocity (without the Lorentz factor)
         */
        const CCTK_REAL ut_low =
            -alp(p.I) + calc_contraction(beta_low, vup_avg);
        const vec<CCTK_REAL, 3> ui_low = vlow_avg;

        /* Computing upper components of 4-velocity (without the Lorentz factor)
         */
        // utup = 1/alp(p.I); //not used
        const vec<CCTK_REAL, 3> ui_up = vup_avg - beta_up / alp(p.I);

        /* Computing the upper 4 vector b of the magnetic field */
        const CCTK_REAL bst_up =
            w_lor * (calc_contraction(Bup_avg, vlow_avg)) / alp(p.I);
        const vec<CCTK_REAL, 3> bsi_up =
            (Bup_avg + alp(p.I) * bst_up * w_lor * ui_up) / w_lor;

        /* Computing the lower 4 vector b of the magnetic field */
        const CCTK_REAL bst_low = bst_up * (-alp(p.I) * alp(p.I) + beta_sq) +
                                  calc_contraction(bsi_up, beta_low);
        const vec<CCTK_REAL, 3> bsi_low =
            bst_up * beta_low + calc_contraction(g_low, bsi_up);

        /* Calculating b^2 = b^mu b_mu */
        const CCTK_REAL bs2 =
            bst_up * bst_low + calc_contraction(bsi_up, bsi_low);

        /* Computing lower T_{\mu\nu} */
        const CCTK_REAL t00 = rhoenthalpyW2 * ut_low * ut_low +
                              press_avg * (-alp(p.I) * alp(p.I) + beta_sq) +
                              (w_lor * w_lor * ut_low * ut_low +
                               0.5 * (-alp(p.I) * alp(p.I) + beta_sq)) *
                                  bs2 -
                              bst_low * bst_low;
        const vec<CCTK_REAL, 3> t0 =
            rhoenthalpyW2 * ut_low * ui_low + press_avg * beta_low +
            (w_lor * w_lor * ut_low * ui_low + 0.5 * beta_low) * bs2 -
            bst_low * bsi_low;

        const smat<CCTK_REAL, 3> t([&](int i, int j) ARITH_INLINE {
          return rhoenthalpyW2 * ui_low(i) * ui_low(j) +
                 press_avg * g_low(i, j) +
                 (w_lor * w_lor * ui_low(i) * ui_low(j) + 0.5 * g_low(i, j)) *
                     bs2 -
                 bsi_low(i) * bsi_low(j);
        });

        /* Update the Tmunu grid functions */
        eTtt(p.I) = eTtt(p.I) + t00;
        eTtx(p.I) = eTtx(p.I) + t0(0);
        eTty(p.I) = eTty(p.I) + t0(1);
        eTtz(p.I) = eTtz(p.I) + t0(2);
        eTxx(p.I) = eTxx(p.I) + t(0, 0);
        eTxy(p.I) = eTxy(p.I) + t(0, 1);
        eTxz(p.I) = eTxz(p.I) + t(0, 2);
        eTyy(p.I) = eTyy(p.I) + t(1, 1);
        eTyz(p.I) = eTyz(p.I) + t(1, 2);
        eTzz(p.I) = eTzz(p.I) + t(2, 2);
      }); // end of loop over grid
  } else {
    // Row 275 (a7, a10): total (fluid + EM) covariant T_{mu nu} with Evec
    // interpolated cell-to-vertex as Bvec.
    const vec<GF3D2<const CCTK_REAL>, dim> gf_Evecs{Evecx, Evecy, Evecz};
    grid.loop_int_device<0, 0, 0>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
#include "tmunu_body.inc"
          using namespace Resistive;
          const vec<CCTK_REAL, 3> E_avg([&](int i) ARITH_INLINE {
            return calc_avg_c2v<interp_order>(gf_Evecs(i), p);
          });
          const CCTK_REAL detg = calc_det(g_low);
          const metric3 m{alp(p.I), beta_up, g_low, calc_inv(g_low, detg), sqrt(detg)};
          const smat<CCTK_REAL, 4> T = total_tmunu_lo(
              m, prim_vars(rho_avg, eps_avg, 0, press_avg, 0, 0, vup_avg, w_lor, Bup_avg),
              em_state{E_avg, Bup_avg});
          eTtt(p.I) += T(0, 0);
          eTtx(p.I) += T(0, 1);
          eTty(p.I) += T(0, 2);
          eTtz(p.I) += T(0, 3);
          eTxx(p.I) += T(1, 1);
          eTxy(p.I) += T(1, 2);
          eTxz(p.I) += T(1, 3);
          eTyy(p.I) += T(2, 2);
          eTyz(p.I) += T(2, 3);
          eTzz(p.I) += T(3, 3);
        });
  }
}

extern "C" void AsterX_Tmunu(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Tmunu;
  DECLARE_CCTK_PARAMETERS;

  switch (tmunu_interp_order) {
  case 2:
    use_resistive ? Tmunu<2, true>(cctkGH) : Tmunu<2>(cctkGH);
    break;
  case 4:
    use_resistive ? Tmunu<4, true>(cctkGH) : Tmunu<4>(cctkGH);
    break;
  default:
    CCTK_VERROR("intep_tmunu_order must be set to 2 or 4.");
  }
}

} // namespace AsterX

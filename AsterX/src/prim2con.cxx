#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>
#include <loop_device.hxx>

#include "hofv_options.hxx"
#include "prim2con.hxx"
#include "resistive/resistive_grid.hxx"

namespace AsterX {
using namespace Loop;
using namespace std;

CCTK_DEVICE CCTK_HOST void prim2con(const smat<CCTK_REAL, 3> &g, const prim &pv,
                                    cons &cv) {

  // determinant of spatial metric
  const CCTK_REAL sqrt_detg = sqrt(calc_det(g));

  // TODO: compute specific internal energy based on user-specified EOS
  // currently, computing eps for classical ideal gas

  /* Computing v_j */
  const vec<CCTK_REAL, 3> &v_up = pv.vel;
  const vec<CCTK_REAL, 3> v_low = calc_contraction(g, v_up);

  const CCTK_REAL w_lorentz = calc_wlorentz(v_low, v_up);

  /* Computing B_j */
  const vec<CCTK_REAL, 3> &B_up = pv.Bvec;
  const vec<CCTK_REAL, 3> B_low = calc_contraction(g, B_up);

  /* Computing b^t : this is b^0 * alp */
  const CCTK_REAL bst = w_lorentz * calc_contraction(B_up, v_low);

  /* Computing b_j */
  const vec<CCTK_REAL, 3> b_low = B_low / w_lorentz + bst * v_low;

  /* Computing b^mu b_mu */
  const CCTK_REAL bs2 =
      (calc_contraction(B_up, B_low) + bst * bst) / (w_lorentz * w_lorentz);

  // computing conserved from primitives
  cv.dens = sqrt_detg * pv.rho * w_lorentz;

  cv.mom = sqrt_detg * (w_lorentz * w_lorentz *
                            (pv.rho * (1.0 + pv.eps) + pv.press + bs2) * v_low -
                        bst * b_low);

  cv.tau = sqrt_detg * (w_lorentz * w_lorentz *
                            (pv.rho * (1.0 + pv.eps) + pv.press + bs2) -
                        (pv.press + 0.5 * bs2) - bst * bst) -
           cv.dens;

  cv.DYe = cv.dens * pv.Ye;
  cv.dBvec = sqrt_detg * pv.Bvec;

  cv.DEnt = pv.entropy * cv.dens;
}

extern "C" void AsterX_Prim2Con_Initial(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Prim2Con_Initial;
  DECLARE_CCTK_PARAMETERS;

  if (use_resistive) {
    // Totals (a7, a8) with the EM part of (pv, Evec, Bvec) via cons_state;
    // the *_pv copies are zero at second order and the point values under HOFV.
    using namespace Resistive;
    const bool ho = use_ho_fv;
    const int mio = metric_order(); // gpu4 E2 (S3)
    const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
    grid.loop_int_device<1, 1, 1>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const smat<CCTK_REAL, 3> g =
              mio == 4 ? calc_gamma_v2c<4>(gf_g, p)
                       : smat<CCTK_REAL, 3>{calc_avg_v2c(gxx, p), calc_avg_v2c(gxy, p),
                                            calc_avg_v2c(gxz, p), calc_avg_v2c(gyy, p),
                                            calc_avg_v2c(gyz, p), calc_avg_v2c(gzz, p)};
          const CCTK_REAL detg = calc_det(g);
          const metric3 m{1, {0, 0, 0}, g, calc_inv(g, detg), sqrt(detg)};
          const vec<CCTK_REAL, 3> v{velx(p.I), vely(p.I), velz(p.I)};
          const vec<CCTK_REAL, 3> B{Bvecx(p.I), Bvecy(p.I), Bvecz(p.I)};
          const prim_vars pv(rho(p.I), eps(p.I), Ye(p.I), press(p.I), 0, entropy(p.I),
                             v, calc_wlorentz(calc_contraction(g, v), v), B);
          const face_state U =
              cons_state(m, pv, em_state{{Evecx(p.I), Evecy(p.I), Evecz(p.I)}, B});
          dens(p.I) = U.D;
          momx(p.I) = U.S_lo(0);
          momy(p.I) = U.S_lo(1);
          momz(p.I) = U.S_lo(2);
          tau(p.I) = U.tau;
          DYe(p.I) = U.D * pv.Ye;
          dBx(p.I) = U.Bcons(0);
          dBy(p.I) = U.Bcons(1);
          dBz(p.I) = U.Bcons(2);
          DEnt(p.I) = pv.entropy * U.D;
          dens_pv(p.I) = ho ? U.D : 0;
          momx_pv(p.I) = ho ? U.S_lo(0) : 0;
          momy_pv(p.I) = ho ? U.S_lo(1) : 0;
          momz_pv(p.I) = ho ? U.S_lo(2) : 0;
          tau_pv(p.I) = ho ? U.tau : 0;
          DYe_pv(p.I) = ho ? U.D * pv.Ye : 0;
          DEnt_pv(p.I) = ho ? pv.entropy * U.D : 0;
        });
    return;
  }

  // Loop over the entire grid (0 to n-1 cells in each direction)
  const int mio = metric_order(); // gpu4 E2 (S3)
  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        // Interpolate metric terms from vertices to center
        const smat<CCTK_REAL, 3> g =
            mio == 4 ? calc_gamma_v2c<4>(gf_g, p)
                     : smat<CCTK_REAL, 3>{calc_avg_v2c(gxx, p), calc_avg_v2c(gxy, p),
                                          calc_avg_v2c(gxz, p), calc_avg_v2c(gyy, p),
                                          calc_avg_v2c(gyz, p), calc_avg_v2c(gzz, p)};

        prim pv;
        pv.rho = rho(p.I);
        pv.vel(0) = velx(p.I);
        pv.vel(1) = vely(p.I);
        pv.vel(2) = velz(p.I);
        pv.eps = eps(p.I);
        pv.press = press(p.I);
        pv.entropy = entropy(p.I);
        pv.Ye = Ye(p.I);
        pv.Bvec(0) = Bvecx(p.I);
        pv.Bvec(1) = Bvecy(p.I);
        pv.Bvec(2) = Bvecz(p.I);

        cons cv;
        prim2con(g, pv, cv);

        dens(p.I) = cv.dens;
        momx(p.I) = cv.mom(0);
        momy(p.I) = cv.mom(1);
        momz(p.I) = cv.mom(2);
        tau(p.I) = cv.tau;
        DYe(p.I) = cv.DYe;
        dBx(p.I) = cv.dBvec(0);
        dBy(p.I) = cv.dBvec(1);
        dBz(p.I) = cv.dBvec(2);
        DEnt(p.I) = cv.DEnt;

        if (use_ho_fv) {
          dens_pv(p.I) = cv.dens;
          momx_pv(p.I) = cv.mom(0);
          momy_pv(p.I) = cv.mom(1);
          momz_pv(p.I) = cv.mom(2);
          tau_pv(p.I) = cv.tau;
          DYe_pv(p.I) = cv.DYe;
          DEnt_pv(p.I) = cv.DEnt;
        } else {
          dens_pv(p.I) = 0.0;
          momx_pv(p.I) = 0.0;
          momy_pv(p.I) = 0.0;
          momz_pv(p.I) = 0.0;
          tau_pv(p.I) = 0.0;
          DYe_pv(p.I) = 0.0;
          DEnt_pv(p.I) = 0.0;
        }

      });
}

extern "C" void AsterX_LineAvgAvec_Initial(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_LineAvgAvec_Initial;
  DECLARE_CCTK_PARAMETERS;

  if (!use_ho_fv)
    return;

  constexpr CCTK_REAL one_over_24 = CCTK_REAL(1)/CCTK_REAL(24);
  // Use E GFs as temporary storage
  grid.loop_int_device<1, 0, 0>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p)
          CCTK_ATTRIBUTE_ALWAYS_INLINE { 
          Ex(p.I) = Avec_x(p.I) + one_over_24 * laplace_1d<0>(Avec_x, p);
      });
  grid.loop_int_device<0, 1, 0>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p)
          CCTK_ATTRIBUTE_ALWAYS_INLINE { 
          Ey(p.I) = Avec_y(p.I) + one_over_24 * laplace_1d<1>(Avec_y, p);
      });
  grid.loop_int_device<0, 0, 1>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p)
          CCTK_ATTRIBUTE_ALWAYS_INLINE { 
          Ez(p.I) = Avec_z(p.I) + one_over_24 * laplace_1d<2>(Avec_z, p);
      });
}

extern "C" void AsterX_CopyLineAvgAvec_Initial(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_CopyLineAvgAvec_Initial;
  DECLARE_CCTK_PARAMETERS;

  if (!use_ho_fv)
    return;

  grid.loop_int_device<1, 0, 0>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p)
          CCTK_ATTRIBUTE_ALWAYS_INLINE { 
          Avec_x(p.I) = Ex(p.I);
      });
  grid.loop_int_device<0, 1, 0>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p)
          CCTK_ATTRIBUTE_ALWAYS_INLINE { 
          Avec_y(p.I) = Ey(p.I);
      });
  grid.loop_int_device<0, 0, 1>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p)
          CCTK_ATTRIBUTE_ALWAYS_INLINE { 
          Avec_z(p.I) = Ez(p.I);
      });
}

extern "C" void AsterX_PsiZero_Initial(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_PsiZero_Initial;
  DECLARE_CCTK_PARAMETERS;

  /* Initilaize Psi to 0.0 */
  grid.loop_all_device<0, 0, 0>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p)
                            CCTK_ATTRIBUTE_ALWAYS_INLINE { Psi(p.I) = 0.0; });
}

} // namespace AsterX

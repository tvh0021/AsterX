#include <loop_device.hxx>

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>

#include "aster_utils.hxx"
#include "resistive/resistive_em.hxx"

namespace AsterX {
using namespace std;
using namespace Loop;
using namespace Arith;
using namespace AsterUtils;

namespace {
// The former AsterX_TmunuSource loop, with the resistive lambda chosen by
// if constexpr; the shared metric and velocity part is source_body.inc.
// Forced inline so the body stays in AsterX_TmunuSource.
// MIO: metric interpolation order to the cell centre (metric_interp_order; S3).
template <bool resistive = false, int MIO = 2>
CCTK_ATTRIBUTE_ALWAYS_INLINE inline void TmunuSource_impl(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_TmunuSource;
  DECLARE_CCTK_PARAMETERS;

  const vec<GF3D2<const CCTK_REAL>, 3> gf_beta{betax, betay, betaz};
  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};

  const bool use_v_vec = CCTK_EQUALS(recon_type, "v_vec");

  if constexpr (!resistive) {
  grid.loop_all_device<1, 1, 1>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {

#include "source_body.inc"

        /* Computing [ \rho(1+\epsilon) + Pgas ]*W^2 = \rho * h * W^2 */
        const CCTK_REAL rhoenthalpyW2 =
            (rho(p.I) * (1.0 + eps(p.I)) + press(p.I)) * w_lorentz * w_lorentz;
        /* v^i - beta^i / alpha */
        const vec<CCTK_REAL, 3> velshift = v_up - beta_avg / alp_avg;

        /* cell-centered B^i and B_i */
        const vec<CCTK_REAL, 3> B_up{Bvecx(p.I), Bvecy(p.I), Bvecz(p.I)};
        const vec<CCTK_REAL, 3> B_low = calc_contraction(g_avg, B_up);
        /* b^mu: b^0 and b^i */
        const CCTK_REAL bs0 =
            w_lorentz * calc_contraction(B_up, v_low) / alp_avg;
        const vec<CCTK_REAL, 3> bs =
            (B_up / w_lorentz + alp_avg * bs0 * velshift);
        /* b^2 */
        const CCTK_REAL bs2 =
            (calc_contraction(B_up, B_low) + pow2(alp_avg * bs0)) /
            pow2(w_lorentz);
        /* b_i = g_{ia} * b^a = g_{i0} * b^0 + g_{ik} * b^k */
        const vec<CCTK_REAL, 3> bs_low =
            calc_contraction(g_avg, beta_avg) * bs0 +
            calc_contraction(g_avg, bs);

        /* Computing T^{\mu\nu} */
        const CCTK_REAL t00 = ((rhoenthalpyW2 + bs2 * pow2(w_lorentz)) -
                               (press(p.I) + 0.5 * bs2)) /
                                  pow2(alp_avg) -
                              pow2(bs0);

        const vec<CCTK_REAL, 3> t0 =
            (rhoenthalpyW2 + bs2 * pow2(w_lorentz)) * velshift / alp_avg +
            (press(p.I) + 0.5 * bs2) * beta_avg / pow2(alp_avg) - bs0 * bs;

        const smat<CCTK_REAL, 3> t([&](int i, int j) ARITH_INLINE {
          return (rhoenthalpyW2 + bs2 * pow2(w_lorentz)) * velshift(i) *
                     velshift(j) +
                 (press(p.I) + 0.5 * bs2) *
                     (ug_avg(i, j) -
                      beta_avg(i) * beta_avg(j) / pow2(alp_avg)) -
                 bs(i) * bs(j);
        });

        /* Computing T^0_i = (\rho * h + b^2) * u^0 * u_i -b^0 * b_i */
        const vec<CCTK_REAL, 3> t0low =
            (rhoenthalpyW2 + bs2 * pow2(w_lorentz)) * v_low / alp_avg -
            bs_low * bs0;

        /* Copy to GFs */
        // Cell-centered scratch group Tmunu_src_pv (not the vertex-centered
        // TmunuBaseX::eT*).
        Ttt_pv(p.I) = t00;
        Ttx_pv(p.I) = t0(0);
        Tty_pv(p.I) = t0(1);
        Ttz_pv(p.I) = t0(2);
        Txx_pv(p.I) = t(0,0);
        Txy_pv(p.I) = t(0,1);
        Txz_pv(p.I) = t(0,2);
        Tyy_pv(p.I) = t(1,1);
        Tyz_pv(p.I) = t(1,2);
        Tzz_pv(p.I) = t(2,2);

        Tt_x_pv(p.I) = t0low(0);
        Tt_y_pv(p.I) = t0low(1);
        Tt_z_pv(p.I) = t0low(2);
  });
  } else {
    // Total (fluid + EM) contravariant T^{mu nu} and mixed T^0_i (a7, a10) for the
    // unchanged AsterX_SourceTerms.
    grid.loop_all_device<1, 1, 1>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
#include "source_body.inc"
          using namespace Resistive;
          const metric3 m{alp_avg, beta_avg, g_avg, ug_avg, sqrt_detg};
          const vec<CCTK_REAL, 3> B_up{Bvecx(p.I), Bvecy(p.I), Bvecz(p.I)};
          const tmunu_up_mixed T = total_tmunu_up_mixed(
              m, prim_vars(rho(p.I), eps(p.I), 0, press(p.I), 0, 0, v_up, w_lorentz, B_up),
              em_state{{Evecx(p.I), Evecy(p.I), Evecz(p.I)}, B_up});
          Ttt_pv(p.I) = T.T_up(0, 0);
          Ttx_pv(p.I) = T.T_up(0, 1);
          Tty_pv(p.I) = T.T_up(0, 2);
          Ttz_pv(p.I) = T.T_up(0, 3);
          Txx_pv(p.I) = T.T_up(1, 1);
          Txy_pv(p.I) = T.T_up(1, 2);
          Txz_pv(p.I) = T.T_up(1, 3);
          Tyy_pv(p.I) = T.T_up(2, 2);
          Tyz_pv(p.I) = T.T_up(2, 3);
          Tzz_pv(p.I) = T.T_up(3, 3);
          Tt_x_pv(p.I) = T.Tt_lo(0);
          Tt_y_pv(p.I) = T.Tt_lo(1);
          Tt_z_pv(p.I) = T.Tt_lo(2);
        });
  }
}
} // namespace

extern "C" void AsterX_TmunuSource(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;
  if (metric_interp_order == 4) // gpu4 E1 (S3)
    use_resistive ? TmunuSource_impl<true, 4>(CCTK_PASS_CTOC)
                  : TmunuSource_impl<false, 4>(CCTK_PASS_CTOC);
  else
    use_resistive ? TmunuSource_impl<true>(CCTK_PASS_CTOC)
                  : TmunuSource_impl(CCTK_PASS_CTOC);
}

namespace {
// Metric, extrinsic curvature and metric derivatives at the cell centre.
struct cc_geom {
  CCTK_REAL alp;
  vec<CCTK_REAL, 3> beta;
  smat<CCTK_REAL, 3> g, k;
  vec<CCTK_REAL, 3> d_alp;
  vec<vec<CCTK_REAL, 3>, 3> d_beta; // d_beta(k)(i) = d_k beta^i
  vec<smat<CCTK_REAL, 3>, 3> d_g;   // d_g(k)(i, j) = d_k g_ij
};

// MIO = 2: the v1 operators (calc_avg_v2c, calc_fd_v2c<FDORDER>).
// MIO = 4 (gpu4 E1: S3, S7 per ledger K014(1), S12): one pass per component over the
// 64-vertex stencil gives the 4th-order value and the fully 4th-order gradient
// (calc_interp4_grad4_v2c); K_ij by calc_interp4_v2c. FDORDER is not used for MIO = 4.
// Both fall back to 2nd order where the stencil leaves the array (outermost ghost layer).
template <int FDORDER, int MIO>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline cc_geom
geom_v2c(const GF3D2<const CCTK_REAL> &alp, const vec<GF3D2<const CCTK_REAL>, 3> &gf_beta,
         const smat<GF3D2<const CCTK_REAL>, 3> &gf_g,
         const smat<GF3D2<const CCTK_REAL>, 3> &gf_k, const PointDesc &p) {
  if constexpr (MIO == 4) {
    // Values, gradients and K_ij drop to 2nd order together, at the cells where
    // calc_metric_v2c<4> does (3-metric not positive definite).
    const smat<CCTK_REAL, 3> g4 = calc_smat_v2c<4>(gf_g, p);
    const bool o2 = !interp4_detail::positive_definite(
        g4(0, 0), g4(0, 1), g4(0, 2), g4(1, 1), g4(1, 2), g4(2, 2));
    const array<CCTK_REAL, 4> ga = calc_interp4_grad4_v2c(alp, p, o2);
    const vec<array<CCTK_REAL, 4>, 3> gb([&](int i) ARITH_INLINE {
      return calc_interp4_grad4_v2c(gf_beta(i), p, o2);
    });
    const smat<array<CCTK_REAL, 4>, 3> gg([&](int i, int j) ARITH_INLINE {
      return calc_interp4_grad4_v2c(gf_g(i, j), p, o2);
    });
    return cc_geom{
        ga[0],
        vec<CCTK_REAL, 3>([&](int i) ARITH_INLINE { return gb(i)[0]; }),
        smat<CCTK_REAL, 3>([&](int i, int j) ARITH_INLINE { return gg(i, j)[0]; }),
        o2 ? calc_smat_v2c<2>(gf_k, p) : calc_smat_v2c<4>(gf_k, p),
        vec<CCTK_REAL, 3>([&](int k) ARITH_INLINE { return ga[k + 1]; }),
        vec<vec<CCTK_REAL, 3>, 3>([&](int k) ARITH_INLINE {
          return vec<CCTK_REAL, 3>([&](int i) ARITH_INLINE { return gb(i)[k + 1]; });
        }),
        vec<smat<CCTK_REAL, 3>, 3>([&](int k) ARITH_INLINE {
          return smat<CCTK_REAL, 3>(
              [&](int i, int j) ARITH_INLINE { return gg(i, j)[k + 1]; });
        })};
  } else {
    /* Computing metric components at cell centers */
    const metric_pt<CCTK_REAL> m = calc_metric_v2c<2>(alp, gf_beta, gf_g, p);
    /* Derivatives of the lapse, shift and metric */
    /* calc_fd_v2c takes vertex center input, computes edge-center
     * derivatives along either dir=0, 1 or 2 using 2nd finite difference,
     * i.e, at the four edges of the cube with p.I as starting point. The
     * four edge-centered values are then interpolated to the cell-center
     * using 2nd order interpolation */
    return cc_geom{
        m.alp, m.beta, m.g, calc_smat_v2c<2>(gf_k, p),
        vec<CCTK_REAL, 3>(
            [&](int k) ARITH_INLINE { return calc_fd_v2c<FDORDER>(alp, p, k); }),
        vec<vec<CCTK_REAL, 3>, 3>([&](int k) ARITH_INLINE {
          return vec<CCTK_REAL, 3>([&](int i) ARITH_INLINE {
            return calc_fd_v2c<FDORDER>(gf_beta(i), p, k);
          });
        }),
        vec<smat<CCTK_REAL, 3>, 3>([&](int k) ARITH_INLINE {
          return smat<CCTK_REAL, 3>([&](int i, int j) ARITH_INLINE {
            return calc_fd_v2c<FDORDER>(gf_g(i, j), p, k);
          });
        })};
  }
}

// Geometric source of tau and S_i, before the factor alpha sqrt(gamma):
//   tau: T^00 (beta^i beta^j K_ij - beta^i d_i alpha) + T^0i (2 beta^j K_ij - d_i alpha)
//        + T^ij K_ij
//   S_k: T^00 (beta^i beta^j d_k g_ij / 2 - alpha d_k alpha) + T^0i beta^j d_k g_ij
//        + T^0_i d_k beta^i + T^ij d_k g_ij / 2
struct geo_source {
  CCTK_REAL tau;
  vec<CCTK_REAL, 3> mom;
};
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline geo_source
calc_geo_source(const cc_geom &G, const CCTK_REAL t00, const vec<CCTK_REAL, 3> &t0,
                const vec<CCTK_REAL, 3> &t0low, const smat<CCTK_REAL, 3> &t) {
  const CCTK_REAL alp_avg = G.alp;
  const vec<CCTK_REAL, 3> &beta_avg = G.beta;
  const smat<CCTK_REAL, 3> &k_avg = G.k;
  const vec<CCTK_REAL, 3> &d_alp = G.d_alp;
  const vec<vec<CCTK_REAL, 3>, 3> &d_beta = G.d_beta;
  const vec<smat<CCTK_REAL, 3>, 3> &d_g = G.d_g;

  /* Contract the shift with the extrinsic curvature */
  const vec<CCTK_REAL, 3> shiftk = calc_contraction(k_avg, beta_avg);
  const CCTK_REAL shiftshiftk = calc_contraction(shiftk, beta_avg);

  /* Update term for tau */
  const CCTK_REAL tau_source =
      t00 * (shiftshiftk - calc_contraction(beta_avg, d_alp)) +
      calc_contraction(t0, -d_alp + 2.0 * shiftk) +
      calc_contraction(k_avg, t);

  /* Update term for mom */
  const vec<CCTK_REAL, 3> mom_source([&](int k) ARITH_INLINE {
    return t00 *
               (0.5 * calc_norm(beta_avg, d_g(k)) - alp_avg * d_alp(k)) +
           calc_contraction(d_g(k), t0, beta_avg) +
           calc_contraction(t0low, d_beta(k)) +
           0.5 * calc_contraction(t, d_g(k));
  });
  return geo_source{tau_source, mom_source};
}
} // namespace

// FDORDER: local_spatial_order (S7, used only for MIO = 2). MIO: metric_interp_order
// (S3, S7, S12). PW: hofv_source_quadrature = "pointwise" (S6).
template <int FDORDER, int MIO, bool PW> void SourceTerms(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_SourceTerms;
  DECLARE_CCTK_PARAMETERS;

  /* grid functions */
  const vec<GF3D2<const CCTK_REAL>, 3> gf_beta{betax, betay, betaz};
  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const smat<GF3D2<const CCTK_REAL>, 3> gf_k{kxx, kxy, kxz, kyy, kyz, kzz};

  const vec<GF3D2<const CCTK_REAL>, 3> gf_Tti{Ttx_pv, Tty_pv, Ttz_pv};
  const vec<GF3D2<const CCTK_REAL>, 3> gf_Tt_i{Tt_x_pv, Tt_y_pv, Tt_z_pv};
  const smat<GF3D2<const CCTK_REAL>, 3> gf_Tij{Txx_pv, Txy_pv, Txz_pv, Tyy_pv, Tyz_pv, Tzz_pv};

  constexpr CCTK_REAL one_over_24 = CCTK_REAL(1)/CCTK_REAL(24);

  if constexpr (!PW) {
  /* "product" (v1): cell average of T^{mu nu} times cell-centre metric factors.
     2nd order on a curved metric even with MIO = 4 (DESIGN S6). */
  /* Loop over the interior only: rhs_vector is WRITES(interior) */
  grid.loop_int_device<1, 1, 1>(
    grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const cc_geom G = geom_v2c<FDORDER, MIO>(alp, gf_beta, gf_g, gf_k, p);

        /* Determinant of spatial metric */
        const CCTK_REAL detg = calc_det(G.g);
        const CCTK_REAL sqrt_detg = sqrt(detg);

        const CCTK_REAL thetac = (use_ho_fv && (LOflag(p.I) == 0.0));
        const CCTK_REAL t00 = Ttt_pv(p.I) + thetac * one_over_24 * laplace_3d(Ttt_pv, p);
        const vec<CCTK_REAL, 3> t0( 
            [&](int i) ARITH_INLINE { return gf_Tti(i)(p.I) + thetac * one_over_24 * laplace_3d(gf_Tti(i), p); });
        const vec<CCTK_REAL, 3> t0low(
            [&](int i) ARITH_INLINE { return gf_Tt_i(i)(p.I)  + thetac * one_over_24 * laplace_3d(gf_Tt_i(i), p); });
        const smat<CCTK_REAL, 3> t([&](int i, int j) ARITH_INLINE {
            return gf_Tij(i, j)(p.I)  + thetac * one_over_24 * laplace_3d(gf_Tij(i, j), p);
        });

        const geo_source S = calc_geo_source(G, t00, t0, t0low, t);

        /* Update the RHS grid functions */
        densrhs(p.I) = 0.0;
        DEntrhs(p.I) = 0.0;
        DYe_rhs(p.I) = 0.0;
        momxrhs(p.I) = G.alp * sqrt_detg * S.mom(0);
        momyrhs(p.I) = G.alp * sqrt_detg * S.mom(1);
        momzrhs(p.I) = G.alp * sqrt_detg * S.mom(2);
        taurhs(p.I) = G.alp * sqrt_detg * S.tau;

      }); // end of loop over grid
  } else {
    /* "pointwise" (gpu4 E1, S6), pass 2: the cell average s + laplace_3d(s)/24 of the
       source density that AsterX_SourceDensity (pass 1) wrote into hofv_src_pv at every
       cell, on the interior, with the same LOflag switch as "product". The passes are
       separate scheduled functions because CarpetX calls a function once per CPU tile:
       inside one function, the Laplacian at a tile's last row would read the next
       tile's pass-1 values before they are written (gpu4 K029). */
    const GF3D2<const CCTK_REAL> gf_stau = src_tau_pv;
    const vec<GF3D2<const CCTK_REAL>, 3> gf_smom{src_momx_pv, src_momy_pv, src_momz_pv};
    grid.loop_int_device<1, 1, 1>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const CCTK_REAL thetac = (use_ho_fv && (LOflag(p.I) == 0.0));
          densrhs(p.I) = 0.0;
          DEntrhs(p.I) = 0.0;
          DYe_rhs(p.I) = 0.0;
          momxrhs(p.I) = gf_smom(0)(p.I) + thetac * one_over_24 * laplace_3d(gf_smom(0), p);
          momyrhs(p.I) = gf_smom(1)(p.I) + thetac * one_over_24 * laplace_3d(gf_smom(1), p);
          momzrhs(p.I) = gf_smom(2)(p.I) + thetac * one_over_24 * laplace_3d(gf_smom(2), p);
          taurhs(p.I) = gf_stau(p.I) + thetac * one_over_24 * laplace_3d(gf_stau, p);
        });
  }
}

// "pointwise" (gpu4 E1, S6), pass 1 (AsterX_SourceDensity): the source density
// alpha sqrt(gamma) s(T, g, dg, K) from point values of T^{mu nu} and of the metric, at
// every cell, ghost layers included, so that the Laplacian of pass 2 (AsterX_SourceTerms)
// has its neighbours; in the outermost ghost layer, which pass 2 never reads, the metric
// operators fall back to 2nd order. FDORDER and MIO as for SourceTerms.
template <int FDORDER, int MIO> void SourceDensity(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_SourceDensity;

  const vec<GF3D2<const CCTK_REAL>, 3> gf_beta{betax, betay, betaz};
  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const smat<GF3D2<const CCTK_REAL>, 3> gf_k{kxx, kxy, kxz, kyy, kyz, kzz};

  const vec<GF3D2<const CCTK_REAL>, 3> gf_Tti{Ttx_pv, Tty_pv, Ttz_pv};
  const vec<GF3D2<const CCTK_REAL>, 3> gf_Tt_i{Tt_x_pv, Tt_y_pv, Tt_z_pv};
  const smat<GF3D2<const CCTK_REAL>, 3> gf_Tij{Txx_pv, Txy_pv, Txz_pv, Tyy_pv, Tyz_pv, Tzz_pv};

  const vec<GF3D2<CCTK_REAL>, 3> gf_smom{src_momx_pv, src_momy_pv, src_momz_pv};
  grid.loop_all_device<1, 1, 1>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const cc_geom G = (MIO == 4 || interp4_fits_v2c(alp, p))
                              ? geom_v2c<FDORDER, MIO>(alp, gf_beta, gf_g, gf_k, p)
                              : geom_v2c<2, 2>(alp, gf_beta, gf_g, gf_k, p);
        const CCTK_REAL sqrt_detg = sqrt(calc_det(G.g));
        const vec<CCTK_REAL, 3> t0([&](int i) ARITH_INLINE { return gf_Tti(i)(p.I); });
        const vec<CCTK_REAL, 3> t0low(
            [&](int i) ARITH_INLINE { return gf_Tt_i(i)(p.I); });
        const smat<CCTK_REAL, 3> t(
            [&](int i, int j) ARITH_INLINE { return gf_Tij(i, j)(p.I); });
        const geo_source S = calc_geo_source(G, Ttt_pv(p.I), t0, t0low, t);
        const CCTK_REAL w = G.alp * sqrt_detg;
        src_tau_pv(p.I) = w * S.tau;
        for (int k = 0; k < 3; ++k)
          gf_smom(k)(p.I) = w * S.mom(k);
      });
}

namespace {
template <int FDORDER> void SourceTerms_dispatch(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;
  const bool pw = CCTK_EQUALS(hofv_source_quadrature, "pointwise");
  if (metric_interp_order == 4)
    pw ? SourceTerms<FDORDER, 4, true>(CCTK_PASS_CTOC)
       : SourceTerms<FDORDER, 4, false>(CCTK_PASS_CTOC);
  else
    pw ? SourceTerms<FDORDER, 2, true>(CCTK_PASS_CTOC)
       : SourceTerms<FDORDER, 2, false>(CCTK_PASS_CTOC);
}
} // namespace

extern "C" void AsterX_SourceTerms(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_SourceTerms;
  DECLARE_CCTK_PARAMETERS;

  /* order of finite differencing */
  switch (local_spatial_order) {
  case 2:
    SourceTerms_dispatch<2>(cctkGH);
    break;
  case 4:
    SourceTerms_dispatch<4>(cctkGH);
    break;
  default:
    CCTK_VERROR("local_spatial_order must be set to 2 or 4.");
  }
}

namespace {
template <int FDORDER> void SourceDensity_dispatch(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;
  if (metric_interp_order == 4)
    SourceDensity<FDORDER, 4>(CCTK_PASS_CTOC);
  else
    SourceDensity<FDORDER, 2>(CCTK_PASS_CTOC);
}
} // namespace

// gpu4 E1 (S6): scheduled only for hofv_source_quadrature = "pointwise".
extern "C" void AsterX_SourceDensity(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_SourceDensity;
  DECLARE_CCTK_PARAMETERS;

  switch (local_spatial_order) {
  case 2:
    SourceDensity_dispatch<2>(cctkGH);
    break;
  case 4:
    SourceDensity_dispatch<4>(cctkGH);
    break;
  default:
    CCTK_VERROR("local_spatial_order must be set to 2 or 4.");
  }
}

} // namespace AsterX

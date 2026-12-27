// Right-hand side of the cell-centred variables of resistive runs (AsterX_RHS has the potentials):
//   AsterX_Resistive_SourceTerms  geometric sources and flux differences of the fluid and E
//   AsterX_Resistive_ChargeRHS    everything an evolved charge adds
//   AsterX_Resistive_Freeze*      zero right-hand sides under freeze_evolution

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <loop_device.hxx>

#include <array>
#include <cmath>

#include "../hofv_options.hxx"
#include "../sync.hxx"
#include "resistive_charge.hxx"
#include "resistive_em.hxx"
#include "resistive_grid.hxx"
#include "resistive_rhs.hxx"
#include "resistive_sources.hxx"

namespace AsterX {
using namespace Loop;
using namespace Arith;
using namespace AsterUtils;
using namespace Resistive;

namespace {

flux_difference make_flux_difference(const GFc &LOflag) {
  DECLARE_CCTK_PARAMETERS;
  const bool averaged = fluxes_are_face_averages();
  return {use_ho_fv && !averaged, averaged ? 2 : int(hydro_correction_order), LOflag};
}

// Metric, extrinsic curvature and gradients at a cell centre: d_beta(k)(i) = d_k beta^i,
// d_g(k)(i, j) = d_k g_ij.
struct geometry {
  metric3 m;
  vec<CCTK_REAL, 3> d_alp;
  vec<vec<CCTK_REAL, 3>, 3> d_beta;
  vec<smat<CCTK_REAL, 3>, 3> d_g;
  smat<CCTK_REAL, 3> K;
};

// Values from the nearest vertices, or fourth-order ones; two- or four-point differences.
enum class metric_stencil { second, second_fd4, fourth };

using grad = std::array<CCTK_REAL, 4>;

template <metric_stencil S, typename P>
CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline grad
value_grad(const GFc &gf, const P &p, const vect<CCTK_REAL, dim> &dx) {
  constexpr CCTK_REAL o = CCTK_REAL(1) / 16, f = CCTK_REAL(1) / 24;
  constexpr stencil_v2c<CCTK_REAL> s =
      S == metric_stencil::second       ? stencil_v2c<CCTK_REAL>{0.5, 0, 1, 0}
      : S == metric_stencil::second_fd4 ? stencil_v2c<CCTK_REAL>{0.5, 0, 27 * f, -f}
                                        : stencil_v2c<CCTK_REAL>{9 * o, -o, 27 * f, -f};
  return calc_value_grad_v2c<S == metric_stencil::second ? 2 : 4>(gf, p, dx, s);
}

template <metric_stencil S, typename P>
CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline smat<CCTK_REAL, 3>
curvature_v2c(const smat<GFc, 3> &K, const P &p, const vect<CCTK_REAL, dim> &dx) {
  return smat<CCTK_REAL, 3>(
      [&](int i, int j) ARITH_INLINE { return value_grad<S>(K(i, j), p, dx)[0]; });
}

template <metric_stencil S, typename P>
CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline geometry
geometry_v2c(const GFc &alp, const vec<GFc, 3> &beta, const smat<GFc, 3> &g,
             const smat<CCTK_REAL, 3> &K, const P &p, const vect<CCTK_REAL, dim> &dx) {
  const auto at = [&](const GFc &gf) ARITH_INLINE { return value_grad<S>(gf, p, dx); };
  const grad a = at(alp);
  const vec<grad, 3> b([&](int i) ARITH_INLINE { return at(beta(i)); });
  const smat<grad, 3> h([&](int i, int j) ARITH_INLINE { return at(g(i, j)); });
  const auto part_b = [&](int n) ARITH_INLINE {
    return vec<CCTK_REAL, 3>([&](int i) ARITH_INLINE { return b(i)[n]; });
  };
  const auto part_h = [&](int n) ARITH_INLINE {
    return smat<CCTK_REAL, 3>([&](int i, int j) ARITH_INLINE { return h(i, j)[n]; });
  };
  const smat<CCTK_REAL, 3> glo = part_h(0);
  const CCTK_REAL det = calc_det(glo);
  return {{a[0], part_b(0), part_h(0), calc_inv(glo, det), std::sqrt(det)},
          {a[1], a[2], a[3]},
          {part_b(1), part_b(2), part_b(3)},
          {part_h(1), part_h(2), part_h(3)},
          {K(0, 0), K(0, 1), K(0, 2), K(1, 1), K(1, 2), K(2, 2)}};
}

// Source densities at a point: tau, S_i, E^i.
using source_t = std::array<CCTK_REAL, 7>;

// 3+1 form with S^ij, S^i and U of fluid and field:
//   tau: alpha S^ij K_ij - S^i d_i alpha,
//   S_k: alpha S^ij d_k g_ij / 2 - U d_k alpha + S_i d_k beta^i  (both times sqrt(gamma)),
//   E^i: -dE^k d_k beta^i - alpha Q v^i  (a3; dE, Q densitized).
CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline source_t
source_density(const geometry &G, const CCTK_REAL HW2, const CCTK_REAL press,
               const vec<CCTK_REAL, 3> &v, const em_state &em, const vec<CCTK_REAL, 3> &dE,
               const vec<vec<CCTK_REAL, 3>, 3> &d_beta_E, const vec<CCTK_REAL, 3> &alpQv) {
  const metric3 &m = G.m;
  const CCTK_REAL u_em = CCTK_REAL(0.5) * (dot3(m, em.E, em.E) + dot3(m, em.B, em.B));
  const CCTK_REAL U = HW2 - press + u_em;
  const vec<CCTK_REAL, 3> S_up = HW2 * v + cross_up(m, em.E, em.B);
  const vec<CCTK_REAL, 3> S_lo = HW2 * lower3(m, v) + cross_lo(m, em.E, em.B);
  const smat<CCTK_REAL, 3> S([&](int i, int j) ARITH_INLINE {
    return HW2 * v(i) * v(j) + (press + u_em) * m.gup(i, j) - em.E(i) * em.E(j) -
           em.B(i) * em.B(j);
  });
  const auto trace = [&](const smat<CCTK_REAL, 3> &A) {
    return S(0, 0) * A(0, 0) + S(1, 1) * A(1, 1) + S(2, 2) * A(2, 2) +
           2 * (S(0, 1) * A(0, 1) + S(0, 2) * A(0, 2) + S(1, 2) * A(1, 2));
  };
  const auto dot = [](const vec<CCTK_REAL, 3> &a, const vec<CCTK_REAL, 3> &b) {
    return a(0) * b(0) + a(1) * b(1) + a(2) * b(2);
  };
  source_t r;
  r[0] = m.sqrtg * (m.alp * trace(G.K) - dot(S_up, G.d_alp));
  for (int k = 0; k < 3; ++k) {
    r[1 + k] = m.sqrtg * (m.alp / 2 * trace(G.d_g(k)) - U * G.d_alp(k) + dot(S_lo, G.d_beta(k)));
    r[4 + k] = -alpQv(k) - dE(0) * d_beta_E(0)(k) - dE(1) * d_beta_E(1)(k) -
               dE(2) * d_beta_E(2)(k);
  }
  return r;
}

template <metric_stencil S> void source_terms(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_SourceTerms;
  DECLARE_CCTK_PARAMETERS;
  constexpr bool ho = S == metric_stencil::fourth;
  const vec<GFc, 3> gf_beta{betax, betay, betaz};
  const smat<GFc, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const smat<GFc, 3> gf_K{kxx, kxy, kxz, kyy, kyz, kzz};
  const std::array<GF3D2<CCTK_REAL>, 10> rhs{densrhs, DEntrhs, DYe_rhs, taurhs, momxrhs,
                                             momyrhs, momzrhs, dExrhs,  dEyrhs, dEzrhs};
  const std::array<vec<GFc, 3>, 10> flux{
      {{fxdens, fydens, fzdens}, {fxDEnt, fyDEnt, fzDEnt}, {fxDYe, fyDYe, fzDYe},
       {fxtau, fytau, fztau}, {fxmomx, fymomx, fzmomx}, {fxmomy, fymomy, fzmomy},
       {fxmomz, fymomz, fzmomz}, {fxEx, fyEx, fzEx}, {fxEy, fyEy, fzEy}, {fxEz, fyEz, fzEz}}};
  const vec<GFc, 3> gf_dE = ho ? vec<GFc, 3>{cgf(dEx_pv), cgf(dEy_pv), cgf(dEz_pv)}
                               : vec<GFc, 3>{cgf(dEx), cgf(dEy), cgf(dEz)};
  const vec<GFc, 3> gf_low{Qface_low_x, Qface_low_y, Qface_low_z};
  // weight of the derived charge Q = D^c(dE) (a13); AsterX_Resistive_ChargeRHS adds an evolved Q
  const CCTK_REAL derived = !CCTK_EQUALS(resistive_charge_mode, "evolved");
  const vect<CCTK_REAL, dim> dx = grid.dx;

  // Point values of the source on the interior of the tile, at fourth order with one layer
  // around it.
  vect<int, dim> lo, hi;
  grid.box_int<1, 1, 1>(grid.nghostzones, lo, hi);
  lo = lo - int(ho);
  hi = hi + int(ho);
  const GF3D5layout layout(lo, hi);
  const GF3D5vector<CCTK_REAL> points(layout, S == metric_stencil::second ? 7 : 14);
  const std::array<GF3D5<CCTK_REAL>, 7> s{points(0), points(1), points(2), points(3),
                                          points(4), points(5), points(6)};
  // Curvature and least minor of the 3-metric, for the four-point stencils
  constexpr int more = S == metric_stencil::second ? 0 : 7;
  const auto extra = [&](const int n) { return points(more ? 7 + n : 0); };
  const std::array<GF3D5<CCTK_REAL>, 6> K_c{extra(0), extra(1), extra(2),
                                            extra(3), extra(4), extra(5)};
  const GF3D5<CCTK_REAL> minor = extra(6);
  const auto source = [=] CCTK_DEVICE(const row_point &p, const geometry &G,
                                      const vec<vec<CCTK_REAL, 3>, 3> &d_beta_E)
                          CCTK_ATTRIBUTE_ALWAYS_INLINE {
    const metric3 &m = G.m;
    const vec<CCTK_REAL, 3> z{zvec_x(p.I), zvec_y(p.I), zvec_z(p.I)};
    const CCTK_REAL W = std::sqrt(1 + dot3(m, z, z));
    const CCTK_REAL HW2 = (rho(p.I) * (1 + eps(p.I)) + press(p.I)) * W * W;
    const vec<CCTK_REAL, 3> dE{gf_dE(0)(p.I), gf_dE(1)(p.I), gf_dE(2)(p.I)};
    const auto dQ = [&](const int k) ARITH_INLINE {
      const auto X = [&](const int r) ARITH_INLINE { return gf_dE(k)(p.I + r * p.DI[k]); };
      const auto face = [&](const int r) ARITH_INLINE {
        const CCTK_REAL low = dc_face_2nd(X(r - 1), X(r));
        if constexpr (!ho)
          return low;
        else {
          const CCTK_REAL w = gf_low(k)(p.I + r * p.DI[k]); // 0 or 1
          return w * low + (1 - w) * dc_face_4th(X(r - 2), X(r - 1), X(r), X(r + 1));
        }
      };
      return (face(1) - face(0)) / dx[k];
    };
    const CCTK_REAL aQ = m.alp * derived * (dQ(0) + dQ(1) + dQ(2));
    const source_t r = source_density(
        G, HW2, press(p.I), z / W,
        {{Evecx(p.I), Evecy(p.I), Evecz(p.I)}, {Bvecx(p.I), Bvecy(p.I), Bvecz(p.I)}}, dE,
        d_beta_E, {aQ * velx(p.I), aQ * vely(p.I), aQ * velz(p.I)});
    s[0](layout, p.I) = r[0];
    s[1](layout, p.I) = r[1];
    s[2](layout, p.I) = r[2];
    s[3](layout, p.I) = r[3];
    s[4](layout, p.I) = r[4];
    s[5](layout, p.I) = r[5];
    s[6](layout, p.I) = r[6];
  };
  // A loop of its own: the compiler vectorizes no more than 1000 loads.
  if constexpr (more != 0)
    loop_rows(lo, hi, [=] CCTK_DEVICE(const row_point &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
      const smat<CCTK_REAL, 3> K = curvature_v2c<S>(gf_K, p, dx);
      K_c[0](layout, p.I) = K(0, 0);
      K_c[1](layout, p.I) = K(0, 1);
      K_c[2](layout, p.I) = K(0, 2);
      K_c[3](layout, p.I) = K(1, 1);
      K_c[4](layout, p.I) = K(1, 2);
      K_c[5](layout, p.I) = K(2, 2);
    });
  loop_rows(lo, hi, [=] CCTK_DEVICE(const row_point &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
    const auto K_at = [&](const int n) ARITH_INLINE { return K_c[n](layout, p.I); };
    smat<CCTK_REAL, 3> K;
    if constexpr (more != 0)
      K = {K_at(0), K_at(1), K_at(2), K_at(3), K_at(4), K_at(5)};
    else
      K = curvature_v2c<S>(gf_K, p, dx);
    const geometry G = geometry_v2c<S>(alp, gf_beta, gf_g, K, p, dx);
    if constexpr (S == metric_stencil::second_fd4) // the E equation ignores local_spatial_order
      source(p, G, geometry_v2c<metric_stencil::second>(alp, gf_beta, gf_g, K, p, dx).d_beta);
    else
      source(p, G, G.d_beta);
    if constexpr (ho)
      minor(layout, p.I) = interp4_detail::least_minor(G.m.glo);
  });
  // Nearest vertices where the fourth-order 3-metric is not positive definite, as
  // calc_metric_v2c<4>.
  if constexpr (ho)
    loop_rows(lo, hi, [=] CCTK_DEVICE(const row_point &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
      if (minor(layout, p.I) > 0)
        return;
      const geometry G = geometry_v2c<metric_stencil::second>(
          alp, gf_beta, gf_g, curvature_v2c<metric_stencil::second>(gf_K, p, dx), p, dx);
      source(p, G, G.d_beta);
    });

  // At fourth order the cell average s + laplace(s) / 24, plain point values where LOflag, 0 or
  // 1, is set. The flux difference is here if it is a two-point one, else below.
  const CCTK_REAL average_E = !shock_pv_fallback;
  const flux_difference flux_diff = make_flux_difference(LOflag);
  const bool two_point = !flux_diff.average && flux_diff.order == 2;
  const CCTK_REAL w2 = two_point;
  loop_rows(lo + int(ho), hi - int(ho), [=] CCTK_DEVICE(const row_point &p)
                                            CCTK_ATTRIBUTE_ALWAYS_INLINE {
    const CCTK_REAL w = 1 - LOflag(p.I);
    const auto mean = [&](const int n, const CCTK_REAL weight) ARITH_INLINE {
      const CCTK_REAL *const q = &s[n](layout, p.I);
      if constexpr (!ho)
        return *q;
      else
        return *q + weight / 24 * (q[-1] + q[1] + q[-layout.dj] + q[layout.dj] +
                                   q[-layout.dk] + q[layout.dk] - 6 * *q);
    };
    const auto div = [&](const int n) ARITH_INLINE {
      const auto &F = flux[n];
      return w2 * ((F(0)(p.I + p.DI[0]) - F(0)(p.I)) / dx[0] +
                   (F(1)(p.I + p.DI[1]) - F(1)(p.I)) / dx[1] +
                   (F(2)(p.I + p.DI[2]) - F(2)(p.I)) / dx[2]);
    };
    const CCTK_REAL w_E = std::fmax(w, average_E);
    densrhs(p.I) = -div(0);
    DEntrhs(p.I) = -div(1);
    DYe_rhs(p.I) = -div(2);
    taurhs(p.I) = mean(0, w) - div(3);
    momxrhs(p.I) = mean(1, w) - div(4);
    momyrhs(p.I) = mean(2, w) - div(5);
    momzrhs(p.I) = mean(3, w) - div(6);
    dExrhs(p.I) = mean(4, w_E) - div(7);
    dEyrhs(p.I) = mean(5, w_E) - div(8);
    dEzrhs(p.I) = mean(6, w_E) - div(9);
  });
  if (!two_point)
    grid.loop_int_device<1, 1, 1>(
        grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          for (int n = 0; n < 10; ++n)
            rhs[n](p.I) += flux_diff(flux[n], p);
        });
}

} // namespace

extern "C" void AsterX_Resistive_SourceTerms(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;
  if (use_ho_fv)
    source_terms<metric_stencil::fourth>(CCTK_PASS_CTOC);
  else if (local_spatial_order == 4)
    source_terms<metric_stencil::second_fd4>(CCTK_PASS_CTOC);
  else
    source_terms<metric_stencil::second>(CCTK_PASS_CTOC);
}

// Evolved charge (a14-e, a16-e), added to the dEvec_rhs of AsterX_Resistive_SourceTerms:
//   E:     -alpha v^i Q + S_glm,  S_glm = psi_E D_k M_f, M_f = alpha_f s_f gamma_f^{k.}
//   Q:     -D_k F_Q
//   Psi_E: alpha Q + dE^k d_k alpha - alpha (K + kappa_E) Psi_E - D_k F_PsiE, 0 where excised
// Ediag splits the E update, -Ediag_fluxdiv + Ediag_glm = -D_k F_E + S_glm.
extern "C" void AsterX_Resistive_ChargeRHS(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_ChargeRHS;
  DECLARE_CCTK_PARAMETERS;
  const vec<GFc, 3> gf_beta{betax, betay, betaz};
  const smat<GFc, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const smat<GFc, 3> gf_K{kxx, kxy, kxz, kyy, kyz, kzz};
  const vec<vec<GFc, 3>, 3> gf_fE{{fxEx, fyEx, fzEx}, {fxEy, fyEy, fzEy}, {fxEz, fyEz, fzEz}};
  const vec<GFc, 3> gf_fQ{fxQ, fyQ, fzQ};
  const vec<GFc, 3> gf_fPsi{fxPsiE, fyPsiE, fzPsiE};
  const vec<GFc, 3> gf_psihat{fxJ, fyJ, fzJ};
  const vec<GF3D2<CCTK_REAL>, 3> gf_dErhs{dExrhs, dEyrhs, dEzrhs};
  const vec<GF3D2<CCTK_REAL>, 3> gf_Efd{Ediag_fluxdivx, Ediag_fluxdivy, Ediag_fluxdivz};
  const vec<GF3D2<CCTK_REAL>, 3> gf_Eglm{Ediag_glmx, Ediag_glmy, Ediag_glmz};
  const bool ho = use_ho_fv, average_all = !shock_pv_fallback;
  const vec<GFc, 3> gf_dE = ho ? vec<GFc, 3>{cgf(dEx_pv), cgf(dEy_pv), cgf(dEz_pv)}
                               : vec<GFc, 3>{cgf(dEx), cgf(dEy), cgf(dEz)};
  const GFc gf_Q = ho ? cgf(Qcons_pv) : cgf(Qcons), gf_psi = ho ? cgf(psiE_pv) : cgf(psiE);
  const CCTK_REAL kappa_E = resistive_glm_kappa;
  const int order = metric_order();
  const flux_difference flux_diff = make_flux_difference(LOflag);

  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const auto at = [&](const vect<int, dim> &I) {
          PointDesc q = p;
          q.I = I;
          return q;
        };
        // The vertex test of CheckMeshBounds: a masked corner or one below alp_thresh.
        const auto excised = [&](const PointDesc &q) {
          if (!excise)
            return false;
          if (use_mask && calc_avg_v2c(aster_mask_vc, q) != CCTK_REAL(1))
            return true;
          bool r = false;
          for (int c = 0; c < 8 && alp_thresh > 0; ++c)
            r = r || alp(q.I + q.DI[0] * (c & 1) + q.DI[1] * (c >> 1 & 1) + q.DI[2] * (c >> 2)) <
                         alp_thresh;
          return r;
        };
        // Point sources: -alpha v^i Q and the Psi_E source.
        const auto source = [&](const PointDesc &q) {
          constexpr auto two = metric_stencil::second, four = metric_stencil::fourth;
          geometry G = geometry_v2c<two>(alp, gf_beta, gf_g, curvature_v2c<two>(gf_K, q, q.DX),
                                         q, q.DX);
          if (order == 4) {
            const geometry H = geometry_v2c<four>(
                alp, gf_beta, gf_g, curvature_v2c<four>(gf_K, q, q.DX), q, q.DX);
            if (interp4_detail::positive_definite(H.m.glo))
              G = H;
          }
          const vec<CCTK_REAL, 3> dE([&](int i) ARITH_INLINE { return gf_dE(i)(q.I); });
          const CCTK_REAL Q = gf_Q(q.I), aQ = G.m.alp * Q;
          return std::array<CCTK_REAL, 4>{
              -aQ * velx(q.I), -aQ * vely(q.I), -aQ * velz(q.I),
              excised(q) ? CCTK_REAL(0)
                         : explicit_source_psiE(G.m, dE, Q, gf_psi(q.I), G.d_alp, G.K, kappa_E)};
        };
        // M_f on the face k with base index I, with the transverse average and the low-order
        // flag of calc_FV_flux at fourth order.
        const auto face_row = [&](const int k, const vect<int, dim> &I) {
          const auto M = [&](const vect<int, dim> &J) {
            const PointDesc q = at(J);
            const auto metric = [&](const auto dir) {
              return order == 4 ? face_metric<dir.value, 4>(alp, gf_beta, gf_g, q)
                                : face_metric<dir.value, 2>(alp, gf_beta, gf_g, q);
            };
            return glm_face_metric(k, k == 0   ? metric(std::integral_constant<int, 0>())
                                      : k == 1 ? metric(std::integral_constant<int, 1>())
                                               : metric(std::integral_constant<int, 2>()));
          };
          if (!ho)
            return M(I);
          const vect<int, dim> dj = p.DI[(k + 1) % 3], dl = p.DI[(k + 2) % 3];
          return glm_face_metric_ho(M(I), M(I - dj), M(I + dj), M(I - dl), M(I + dl),
                                    !(LOflag(I - p.DI[k]) || LOflag(I)));
        };
        using rows = vec<vec<CCTK_REAL, 3>, 3>;
        const vec<CCTK_REAL, 3> dx{p.DX[0], p.DX[1], p.DX[2]};
        const auto glm = [&](const CCTK_REAL psi, const vect<int, dim> &I, rows &Mm, rows &Mp) {
          Mm = rows([&](int k) ARITH_INLINE { return face_row(k, I); });
          Mp = rows([&](int k) ARITH_INLINE { return face_row(k, I + p.DI[k]); });
          return glm_geom_source_E(psi, Mm, Mp, dx);
        };
        const auto psi_at = [&](const PointDesc &q) {
          return gf_psi(q.I) / cell_metric(alp, gf_beta, gf_g, q, order).sqrtg;
        };

        std::array<CCTK_REAL, 4> S = source(p);
        const CCTK_REAL psi_c = psi_at(p);
        rows Mm, Mp;
        vec<CCTK_REAL, 3> S_glm = glm(psi_c, p.I, Mm, Mp);
        if (ho && (LOflag(p.I) == 0 || average_all)) {
          // Cell averages: S + laplace(S)/24, and <psi D> = psi <D> + sum_n (psi_n - psi) <D>_n
          // / 24 over the face neighbours, which is exact for constant psi or metric.
          std::array<CCTK_REAL, 4> lap{};
          vec<CCTK_REAL, 3> corr{0, 0, 0};
          for (int n = 0; n < 6; ++n) {
            const PointDesc q = at(p.I + (n % 2 ? 1 : -1) * p.DI[n / 2]);
            const std::array<CCTK_REAL, 4> S_n = source(q);
            for (int c = 0; c < 4; ++c)
              lap[c] += S_n[c] - S[c];
            rows Mm_n, Mp_n;
            corr += glm(psi_at(q) - psi_c, q.I, Mm_n, Mp_n);
          }
          for (int c = 0; c < 4; ++c)
            S[c] += lap[c] / 24;
          S_glm += corr / CCTK_REAL(24);
        }
        vec<CCTK_REAL, 3> div_glm{0, 0, 0};
        for (int k = 0; k < 3; ++k)
          div_glm += (gf_psihat(k)(p.I + p.DI[k]) * Mp(k) - gf_psihat(k)(p.I) * Mm(k)) / p.DX[k];
        for (int i = 0; i < 3; ++i) {
          gf_dErhs(i)(p.I) += S[i] + S_glm(i);
          gf_Efd(i)(p.I) = -flux_diff(gf_fE(i), p) - div_glm(i);
          gf_Eglm(i)(p.I) = S_glm(i) - div_glm(i);
        }
        Qcons_rhs(p.I) = flux_diff(gf_fQ, p);
        psiE_rhs(p.I) = excised(p) ? CCTK_REAL(0) : S[3] + flux_diff(gf_fPsi, p);
      });
}

// Derived charge: Ediag_fluxdiv = D_k F_E, no GLM part.
extern "C" void AsterX_Resistive_EdiagRHS(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_EdiagRHS;
  const flux_difference flux_diff = make_flux_difference(LOflag);
  const vec<vec<GFc, 3>, 3> gf_fE{{fxEx, fyEx, fzEx}, {fxEy, fyEy, fzEy}, {fxEz, fyEz, fzEz}};
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        Ediag_fluxdivx(p.I) = -flux_diff(gf_fE(0), p);
        Ediag_fluxdivy(p.I) = -flux_diff(gf_fE(1), p);
        Ediag_fluxdivz(p.I) = -flux_diff(gf_fE(2), p);
        Ediag_glmx(p.I) = 0;
        Ediag_glmy(p.I) = 0;
        Ediag_glmz(p.I) = 0;
      });
}

extern "C" void AsterX_Resistive_FreezeRHS(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_FreezeRHS;
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        dExrhs(p.I) = 0;
        dEyrhs(p.I) = 0;
        dEzrhs(p.I) = 0;
      });
}

extern "C" void AsterX_Resistive_FreezeChargeRHS(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_FreezeChargeRHS;
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        Qcons_rhs(p.I) = 0;
        psiE_rhs(p.I) = 0;
      });
}

} // namespace AsterX

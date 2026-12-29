// Upwind-CT edge electric field of resistive runs (Cheong 2022 eq. 85; equation set (a12)) at
// both orders. Replaces the flux-CT Ex, Ey, Ez of AsterX_CalcAuxTermsForAvecPsiRHS. The
// quarter states of E^m at an edge are the mean of the two orders of 1D sweeps,
// (j then k + k then j) / 2, the staggered B takes the 1D reconstruction of the ideal upwind CT.

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <loop_device.hxx>

#include "../fluxes.hxx"
#include "../hofv_options.hxx"
#include "resistive_edge_emf.hxx"
#include "resistive_recon1d.hxx"
#include "resistive_rhs.hxx"

namespace AsterX {
using namespace Loop;
using namespace Arith;
using namespace Resistive;
using AsterUtils::calc_metric_v2e;
using ReconX::reconstruct;
using ReconX::reconstruct_params_t;
using ReconX::reconstruction_t;

namespace {

// First sweeps: states of E^m on both sides of the faces normal to d, for every d.
struct face_sweeps {
  GF3D5layout layout;
  GF3D5vector<CCTK_REAL> data;
  face_sweeps(const vect<int, dim> &lo, const vect<int, dim> &hi)
      : layout(lo, hi), data(layout, 18) {}
  GF3D5<CCTK_REAL> operator()(const int d, const int m, const int side) const {
    return data(6 * d + 2 * m + side);
  }
};

template <int d, int R>
void sweep_faces(CCTK_ARGUMENTS, const face_sweeps &faces, const vect<int, dim> &node_lo,
                 const vect<int, dim> &node_hi, const reconstruct_params_t rp) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_CalcEdgeEMF;
  const vec<GFc, 3> gf_E{Evecx, Evecy, Evecz};
  constexpr int h = half_width(reconstruction_t(R));
  vect<int, dim> lo = node_lo - h, hi = node_hi + h - 1;
  lo[d] = node_lo[d];
  hi[d] = node_hi[d];
  const GF3D5layout layout = faces.layout;
  for (int m = 0; m < 3; ++m) {
    const GFc E = gf_E(m);
    const GF3D5<CCTK_REAL> L = faces(d, m, 0), R_ = faces(d, m, 1);
    loop_rows(lo, hi, [=] CCTK_DEVICE(const row_point &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
      const auto r = sweep<R>(E, p.I, p.DI[d], rp);
      L(layout, p.I) = r[0];
      R_(layout, p.I) = r[1];
    });
  }
}

// R >= 0, a method of with_scheme: every edge at high order from the first sweeps.
// R = -1: zero outside the range that is read; edges next to a cell that the shock detector
// flagged, with both sweeps at low order; the others too, with any method, if `all`.
// ORDER: of the metric interpolation.
template <int i, int R, int ORDER>
void edge_field(CCTK_ARGUMENTS, const face_sweeps &faces, const vect<int, dim> &lo,
                const vect<int, dim> &hi, const bool all) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_CalcEdgeEMF;
  DECLARE_CCTK_PARAMETERS;
  constexpr int j = (i + 1) % 3, k = (i + 2) % 3;
  const vec<GFc, 3> gf_Ev{Evecx, Evecy, Evecz};
  const vec<GFc, 3> gf_vel{velx, vely, velz};
  const vec<GFc, 3> dB_stag{dBx_stag, dBy_stag, dBz_stag};
  const vec<GFc, 3> ap{amax_xface, amax_yface, amax_zface};
  const vec<GFc, 3> am{amin_xface, amin_yface, amin_zface};
  const vec<GFc, 3> gf_beta{betax, betay, betaz};
  const smat<GFc, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const GF3D2<CCTK_REAL> gf_E = vec<GF3D2<CCTK_REAL>, 3>{Ex, Ey, Ez}(i);
  const reconstruct_params_t rp = recon_params();
  const reconstruction_t method = recon_method(reconstruction_method);
  const reconstruction_t rec_LO = recon_method(loworder_method);
  const bool fallback = use_ho_fv && shock_recon_fallback;

  using sides = std::array<CCTK_REAL, 2>;
  const auto edge_emf = [=] CCTK_DEVICE(const row_point &p, const edge_E_quarters &E,
                                        const sides &Bj, const sides &Bk)
                            CCTK_ATTRIBUTE_ALWAYS_INLINE {
    const auto Ij = p.I - p.DI[j], Ik = p.I - p.DI[k];
    const auto a_k = uct_edge_speed_envelope(ap(k)(p.I), am(k)(p.I), ap(k)(Ij), am(k)(Ij));
    const auto a_j = uct_edge_speed_envelope(ap(j)(p.I), am(j)(p.I), ap(j)(Ik), am(j)(Ik));
    const auto g = calc_metric_v2e<i, ORDER>(alp, gf_beta, gf_g, p);
    const metric3 m{g.alp, g.beta, g.g, {}, 0};
    return cheong_edge_emf(i, m, E, Bk[0], Bk[1], Bj[0], Bj[1], a_j(0), a_j(1), a_k(0), a_k(1));
  };

  if constexpr (R >= 0) {
    const GF3D5layout layout = faces.layout;
    const auto states = [&](const int d) {
      return vec<vec<GF3D5<CCTK_REAL>, 2>, 3>(
          [&](int m) { return vec<GF3D5<CCTK_REAL>, 2>{faces(d, m, 0), faces(d, m, 1)}; });
    };
    const auto on_j = states(j), on_k = states(k);
    loop_rows(lo, hi, [=] CCTK_DEVICE(const row_point &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
      const auto second = [&](const GF3D5<CCTK_REAL> &f, const int d)
                              CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const auto at = [&](const vect<int, dim> &I)
                            CCTK_ATTRIBUTE_ALWAYS_INLINE { return f(layout, I); };
        return sweep<R>(at, p.I, p.DI[d], rp);
      };
      // states of E^m in the four quarters: LL, LR, RL, RR
      const auto quarters = [&](const int m) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const sides jk_L = second(on_j(m)(0), k), jk_R = second(on_j(m)(1), k);
        const sides kj_L = second(on_k(m)(0), j), kj_R = second(on_k(m)(1), j);
        return std::array<CCTK_REAL, 4>{(jk_L[0] + kj_L[0]) / 2, (jk_L[1] + kj_R[0]) / 2,
                                        (jk_R[0] + kj_L[1]) / 2, (jk_R[1] + kj_R[1]) / 2};
      };
      const auto x = quarters(0), y = quarters(1), z = quarters(2);
      const edge_E_quarters E{
          {x[0], y[0], z[0]}, {x[1], y[1], z[1]}, {x[2], y[2], z[2]}, {x[3], y[3], z[3]}};
      gf_E(p.I) = edge_emf(p, E, sweep<R>(dB_stag(j), p.I, p.DI[k], rp),
                           sweep<R>(dB_stag(k), p.I, p.DI[j], rp));
    });
    return;
  }

  grid.template loop_all_device<i == 0, i == 1, i == 2>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        if (any(p.I < lo) || any(p.I >= hi)) {
          gf_E(p.I) = 0;
          return;
        }
        const auto Ij = p.I - p.DI[j], Ik = p.I - p.DI[k];
        const bool low = fallback && (LOflag(p.I) > 0 || LOflag(Ij) > 0 || LOflag(Ik) > 0 ||
                                      LOflag(Ij - p.DI[k]) > 0);
        if (!(all || low))
          return;
        const reconstruction_t r = low ? rec_LO : method;
        edge_E_quarters E;
        for (int m = 0; m < 3; ++m) {
          std::array<std::array<CCTK_REAL, 6>, 6> s{};
          const int h = half_width(r);
          for (int a = 3 - h; a < 3 + h; ++a)
            for (int b = 3 - h; b < 3 + h; ++b)
              s[a][b] = gf_Ev(m)(p.I + (a - 3) * p.DI[j] + (b - 3) * p.DI[k]);
          const auto q = reconstruct_edge_2d_sym(s, r, p.DX[j], p.DX[k], rp);
          E.LL(m) = q[0];
          E.LR(m) = q[1];
          E.RL(m) = q[2];
          E.RR(m) = q[3];
        }
        gf_E(p.I) =
            edge_emf({{}, p.I}, E,
                     reconstruct(dB_stag(j), p, r, k, false, false, press, gf_vel(k), rp),
                     reconstruct(dB_stag(k), p, r, j, false, false, press, gf_vel(j), rp));
      });
}

template <int R, int ORDER> void edge_fields(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_CalcEdgeEMF;
  DECLARE_CCTK_PARAMETERS;
  // Interior nodes of this tile, and the edges that AsterX_RHS reads: along the edge the
  // interior cells and, at fourth order, one more on each side for the line average.
  vect<int, dim> all_min, all_max, node_min, node_max;
  grid.domain_boxes<0, 0, 0>(grid.nghostzones, all_min, all_max, node_min, node_max);
  const vect<int, dim> node_lo = max(node_min, grid.tmin);
  const vect<int, dim> node_hi = min(node_max, grid.tmax);
  std::array<vect<int, dim>, 3> lo, hi;
  for (int i = 0; i < 3; ++i) {
    lo[i] = node_lo;
    hi[i] = node_hi;
    lo[i][i] = std::max(node_min[i] - int(use_ho_fv), grid.tmin[i]);
    hi[i][i] = std::min(node_max[i] - 1 + int(use_ho_fv), grid.tmax[i]);
  }
  // Each tile sweeps every face around its own edges, those of neighbouring tiles included.
  constexpr int h = R < 0 ? 0 : half_width(reconstruction_t(R));
  const face_sweeps faces(node_lo - h, node_hi + h);
  if constexpr (R >= 0) {
    const reconstruct_params_t rp = recon_params();
    sweep_faces<0, R>(CCTK_PASS_CTOC, faces, node_lo, node_hi, rp);
    sweep_faces<1, R>(CCTK_PASS_CTOC, faces, node_lo, node_hi, rp);
    sweep_faces<2, R>(CCTK_PASS_CTOC, faces, node_lo, node_hi, rp);
  }
  const auto edges = [&](const auto dir) {
    constexpr int i = dir.value;
    if (R >= 0)
      edge_field<i, R, ORDER>(CCTK_PASS_CTOC, faces, lo[i], hi[i], false);
    edge_field<i, -1, ORDER>(CCTK_PASS_CTOC, faces, lo[i], hi[i], R < 0);
  };
  edges(std::integral_constant<int, 0>());
  edges(std::integral_constant<int, 1>());
  edges(std::integral_constant<int, 2>());
}

} // namespace

extern "C" void AsterX_Resistive_CalcEdgeEMF(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;
  // The schedule calls this routine only where upwind_edges() holds, but reconstruction_method
  // is steerable.
  if (!use_ho_fv && half_width(recon_method(reconstruction_method)) > 2)
    CCTK_VERROR("RESISTIVE-REFUSE-UPWIND-CT-2ND-RECON: reconstruction_method = \"%s\"",
                reconstruction_method);
  with_scheme(false, [&](const auto R, const auto order) {
    edge_fields<R.value, order.value>(CCTK_PASS_CTOC);
  });
}

} // namespace AsterX

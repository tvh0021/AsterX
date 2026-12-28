#ifndef ASTERX_RESISTIVE_RHS_HXX
#define ASTERX_RESISTIVE_RHS_HXX

// Helpers shared by the flux, edge-field and right-hand-side routines of the resistive mode.

#include <loop_device.hxx>

#include <cctk.h>
#include <cctk_Parameters.h>

#include <reconstruct.hxx>

#include <array>
#include <cmath>
#include <type_traits>
#include <utility>

#include "../hofv_options.hxx"
#include "aster_utils.hxx"
#include "resistive_recon1d.hxx"
#include "resistive_types.hxx"

namespace AsterX {
namespace Resistive {

using GFc = Loop::GF3D2<const CCTK_REAL>;

// True if the edges take the upwind-CT field (Cheong eq. 85): always at fourth order, and at
// second order with the reconstructions that read two cells on each side. Else flux-CT.
bool upwind_edges();

inline ReconX::reconstruction_t recon_method(const char *name) {
  const char *const names[] = {"Godunov", "minmod", "monocentral", "ppm",
                               "eppm",    "wenoz",  "wenozp",      "mp5"};
  for (int r = 0; r < 8; ++r)
    if (CCTK_Equals(name, names[r]))
      return ReconX::reconstruction_t(r);
  CCTK_VERROR("Unknown reconstruction method \"%s\"", name);
}

// f(R, ORDER) as integral constants. ORDER is metric_order(). R is the method for the two
// production schemes, minmod at second and WENO-Z at fourth order: their kernels are compiled
// for that method alone and vectorize. Else, or if `general`, R = -1: the method is chosen at
// run time, in the loops that also treat the faces and edges next to flagged cells.
template <typename F> void with_scheme(const bool general, const F &f) {
  DECLARE_CCTK_PARAMETERS;
  using ReconX::reconstruction_t;
  constexpr auto minmod = std::integral_constant<int, int(reconstruction_t::minmod)>();
  constexpr auto wenoz = std::integral_constant<int, int(reconstruction_t::wenoz)>();
  constexpr auto any = std::integral_constant<int, -1>();
  constexpr auto second = std::integral_constant<int, 2>();
  constexpr auto fourth = std::integral_constant<int, 4>();
  const int method = general ? -1 : int(recon_method(reconstruction_method));
  if (metric_order() == 4)
    method == wenoz ? f(wenoz, fourth) : f(any, fourth);
  else
    method == minmod ? f(minmod, second) : f(any, second);
}

inline ReconX::reconstruct_params_t recon_params() {
  DECLARE_CCTK_PARAMETERS;
  return {bool(ppm_shock_detection), bool(ppm_zone_flattening), poly_k, poly_gamma, ppm_eta1,
          ppm_eta2, ppm_eps, ppm_eps_shock, ppm_small, ppm_omega1, ppm_omega2, enhanced_ppm_C2,
          weno_eps, bool(weno_mp), mp5_alpha};
}

// Point of loop_rows: the part of PointDesc that costs nothing.
struct row_point {
  Loop::units_t<int, 3> DI;
  Arith::vect<int, 3> I;
  // element by element: the array behind a braced list {i, j, k} would block vectorization
  static CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline row_point at(const int i, const int j,
                                                                      const int k) {
    row_point p;
    p.I[0] = i;
    p.I[1] = j;
    p.I[2] = k;
    return p;
  }
};

// nvcc: a device lambda may not use a variable of the function around it for the first time inside
// an `if constexpr`, its condition included. This call is such a first use.
template <typename... T>
CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline void captured(const T &...) {}

// f(row_point) on lo <= I < hi. On the CPU the inner loop vectorizes if f has no branches,
// which the loops of PointDesc never do. f may not depend on the order of the points.
template <typename F>
CCTK_KERNEL void loop_rows(const Arith::vect<int, 3> &lo, const Arith::vect<int, 3> &hi,
                           const F &f) {
  if (any(hi <= lo))
    return;
#ifdef AMREX_USE_GPU
  const amrex::Box box(amrex::IntVect(lo[0], lo[1], lo[2]),
                       amrex::IntVect(hi[0] - 1, hi[1] - 1, hi[2] - 1));
  amrex::ParallelFor(box, [=] CCTK_DEVICE(const int i, const int j, const int k)
                              CCTK_ATTRIBUTE_ALWAYS_INLINE { f(row_point::at(i, j, k)); });
#else
  for (int k = lo[2]; k < hi[2]; ++k)
    for (int j = lo[1]; j < hi[1]; ++j)
#pragma GCC ivdep
      for (int i = lo[0]; i < hi[0]; ++i)
        f(row_point::at(i, j, k));
#endif
}

// {f(0), ..., f(N - 1)} without a loop
template <std::size_t... n, typename F>
CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline auto array_of(std::index_sequence<n...>,
                                                              const F &f) {
  return std::array{f(int(n))...};
}

// f(0); ...; f(N - 1) without a loop
template <std::size_t... n, typename F>
CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline void each(std::index_sequence<n...>, const F &f) {
  (f(int(n)), ...);
}

// States on both sides of the face between I - step and I with the method R. Only the cells
// that it reads are loaded.
template <int R, typename F>
CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline std::array<CCTK_REAL, 2>
sweep(const F &f, const Arith::vect<int, 3> &I, const Arith::vect<int, 3> &step,
      const ReconX::reconstruct_params_t &rp) {
  constexpr auto method = ReconX::reconstruction_t(R);
  constexpr int h = half_width(method);
  const CCTK_REAL zero = 0;
  return reconstruct_1d({h > 2 ? f(I - 3 * step) : zero, f(I - 2 * step), f(I - step), f(I),
                         f(I + step), h > 2 ? f(I + 2 * step) : zero},
                        method, 1, rp);
}

// Metric at the face normal to d with base index p.I
template <int d, int ORDER, typename P>
CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline metric3
face_metric(const GFc &alp, const vec<GFc, 3> &beta, const smat<GFc, 3> &g, const P &p) {
  const auto [a, b, h] = AsterUtils::calc_metric_v2f<d, ORDER>(alp, beta, g, p);
  const CCTK_REAL det = Arith::calc_det(h);
  // by component: a copied vec or smat keeps loops from vectorizing
  return {a,
          {b(0), b(1), b(2)},
          {h(0, 0), h(0, 1), h(0, 2), h(1, 1), h(1, 2), h(2, 2)},
          Arith::calc_inv(h, det),
          std::sqrt(det)};
}

// How AsterX_RHS turns face fluxes into a flux difference: fourth-order average (with the
// low-order flag) or plain differences of the given order.
struct flux_difference {
  bool average;
  int order;
  GFc flag;
  // -D_k F^k at the cell p.I
  CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
  operator()(const vec<GFc, 3> &F, const Loop::PointDesc &p) const {
    using namespace AsterUtils;
    if (average)
      return -(calc_FV_flux<0>(F(0), p, flag) + calc_FV_flux<1>(F(1), p, flag) +
               calc_FV_flux<2>(F(2), p, flag));
    return -(calc_fd_forward_midpoint<0>(F(0), p, order) +
             calc_fd_forward_midpoint<1>(F(1), p, order) +
             calc_fd_forward_midpoint<2>(F(2), p, order));
  }
};

} // namespace Resistive
} // namespace AsterX

#endif // ASTERX_RESISTIVE_RHS_HXX

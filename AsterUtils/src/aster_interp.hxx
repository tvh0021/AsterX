#ifndef ASTER_INTERP_HXX
#define ASTER_INTERP_HXX

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <mat.hxx>
#include <simd.hxx>
#include <sum.hxx>
#include <vec.hxx>

#include <algorithm>
#include <array>
#include <cmath>

namespace AsterUtils {
using namespace std;
using namespace Loop;
using namespace Arith;

// Second-order average of vertex-centered grid functions to cell center
template <typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T
calc_avg_v2c(const GF3D2<const T> &gf, const PointDesc &p) {
  T gf_avg = 0;
  for (int dk = 0; dk < 2; ++dk) {
    for (int dj = 0; dj < 2; ++dj) {
      for (int di = 0; di < 2; ++di) {
        gf_avg += gf(p.I + p.DI[0] * di + p.DI[1] * dj + p.DI[2] * dk);
      }
    }
  }
  return gf_avg * T(0.125);
}

template <typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T
calc_avg_v2c(const GF3D2<const T> &gf, const PointDesc &p,
             const vect<int, 3> idx) {
  T gf_avg = 0.0;

  for (int dk = 0; dk < 2; ++dk) {
    for (int dj = 0; dj < 2; ++dj) {
      for (int di = 0; di < 2; ++di) {
        gf_avg += gf(idx + p.DI[0] * di + p.DI[1] * dj + p.DI[2] * dk);
      }
    }
  }
  return gf_avg * T(0.125);
}

// Second-order average of edge-centered grid functions to vertex-centered
template <typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T
calc_avg_e2v(const GF3D2<const T> &gf, const PointDesc &p, const int dir) {
  T gf_avg = 0;
  for (int di = 0; di < 2; ++di) {
    gf_avg += gf(p.I - p.DI[dir] * di);
  }
  return gf_avg * T(0.5);
}

template <int dir, typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T
calc_avg_v2e(const GF3D2<const T> &gf, const PointDesc &p) {
  T gf_avg = 0;
  for (int di = 0; di < 2; ++di) {
    gf_avg += gf(p.I + p.DI[dir] * di);
  }
  return gf_avg * T(0.5);
}

template <int dir_i, int dir_j, typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T
calc_avg_e2e(const GF3D2<const T> &gf, const PointDesc &p) {
  T gf_avg = 0;
  for (int di = 0; di < 2; ++di) {   // vertex to edge
    for (int dj = 0; dj < 2; ++dj) { // edge to vertex
      gf_avg += gf(p.I - p.DI[dir_j] * dj + p.DI[dir_i] * di);
    }
  }
  return gf_avg * T(0.25);
}

// 1D average of face-centered grid functions to cell-centered
template <typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T
calc_avg_f2c(const GF3D2<const T> &gf, const PointDesc &p, const int dir,
             const int order) {
  // Fill stencil
  // This assumes a maximum order/stencil size of 6
  const vect<int, dim> Im = p.I;
  array<vect<int, dim>, 6> stencil = {Im, Im, Im,
                                      Im, Im, Im}; // dummy value for init
  const int nstencil = (order / 2) - 1;
  int offset = -nstencil;
  for (int ii = 2 - nstencil; ii <= 3 + nstencil; ii++) {
    stencil[ii] = Im + offset * p.DI[dir];
    offset += 1;
  }

  return (order == 2) * (0.5 * (gf(stencil[2]) + gf(stencil[3]))) +
         (order == 4) * (-(1.0 / 16.0) * (gf(stencil[1]) + gf(stencil[4])) +
                         (9.0 / 16.0) * (gf(stencil[2]) + gf(stencil[3]))) +
         (order == 6) * ((3.0 / 256.0) * (gf(stencil[0]) + gf(stencil[5])) -
                         (25.0 / 256.0) * (gf(stencil[1]) + gf(stencil[4])) +
                         (150.0 / 256.0) * (gf(stencil[2]) + gf(stencil[3])));
}

// Second-order average of edge-centered grid functions (along dir) to cell
// center
template <int dir, typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T
calc_avg_e2c(const GF3D2<const T> &gf, const PointDesc &p) {
  T gf_avg = 0;
  constexpr int j = (dir == 0) ? 1 : ((dir == 1) ? 2 : 0);
  constexpr int k = (dir == 0) ? 2 : ((dir == 1) ? 0 : 1);
  for (int dk = 0; dk < 2; ++dk) {
    for (int dj = 0; dj < 2; ++dj) {
      gf_avg += gf(p.I + p.DI[j] * dj + p.DI[k] * dk);
    }
  }
  return gf_avg * T(0.25);
}

// Second-order average of vertex-centered grid functionsto face
// center (perp to dir)
template <int dir, typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T
calc_avg_v2f(const GF3D2<const T> &gf, const PointDesc &p) {
  T gf_avg = 0;
  constexpr int j = (dir == 0) ? 1 : ((dir == 1) ? 2 : 0);
  constexpr int k = (dir == 0) ? 2 : ((dir == 1) ? 0 : 1);
  for (int dk = 0; dk < 2; ++dk) {
    for (int dj = 0; dj < 2; ++dj) {
      gf_avg += gf(p.I + p.DI[j] * dj + p.DI[k] * dk);
    }
  }
  return gf_avg * T(0.25);
}

// Second-order average of cell-centered grid functions to edge center
template <int dir, typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T
calc_avg_c2e(const GF3D2<const T> &gf, const PointDesc &p) {
  T gf_avg = 0;
  constexpr int j = (dir == 0) ? 1 : ((dir == 1) ? 2 : 0);
  constexpr int k = (dir == 0) ? 2 : ((dir == 1) ? 0 : 1);
  for (int dk = 0; dk < 2; ++dk) {
    for (int dj = 0; dj < 2; ++dj) {
      gf_avg += gf(p.I - p.DI[j] * dj - p.DI[k] * dk);
    }
  }
  return gf_avg * T(0.25);
}

template <int interp_order, typename T>
CCTK_DEVICE CCTK_HOST
    CCTK_ATTRIBUTE_ALWAYS_INLINE inline std::enable_if_t<interp_order == 2, T>
    calc_avg_c2v(const GF3D2<const T> &gf, const PointDesc &p) {
  T gf_avg = 0;
  for (int dk = 0; dk < 2; ++dk) {
    for (int dj = 0; dj < 2; ++dj) {
      for (int di = 0; di < 2; ++di) {
        gf_avg += gf(p.I - p.DI[0] * di - p.DI[1] * dj - p.DI[2] * dk);
      }
    }
  }
  return gf_avg * T(0.125);
}

template <int interp_order, typename T>
CCTK_DEVICE CCTK_HOST
    CCTK_ATTRIBUTE_ALWAYS_INLINE inline std::enable_if_t<interp_order == 4, T>
    calc_avg_c2v(const GF3D2<const T> &gf, const PointDesc &p) {
  T gf_avg = 0;
  const vect<T, 4> wt = {-1 / T(16), +9 / T(16), +9 / T(16), -1 / T(16)};
  for (int i = 0; i < dim; i++) {
    const int j = (i == 0) ? 1 : ((i == 1) ? 2 : 0);
    const int k = (i == 0) ? 2 : ((i == 1) ? 0 : 1);
    // interp in i-dir to get plane x_i = 0
    vect<vect<T, 4>, 4> gf_i = {
        {0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}};
    for (int dk = 0; dk < 4; ++dk) {
      for (int dj = 0; dj < 4; ++dj) {
        for (int di = 0; di < 4; ++di) {
          gf_i[dk][dj] += wt[di] * gf(p.I + p.DI[i] * (di - 2) +
                                      p.DI[j] * (dj - 2) + p.DI[k] * (dk - 2));
        }
      }
    }
    // interp in j-dir to get line x_i = x_j = 0
    vect<T, 4> gf_j = {0, 0, 0, 0};
    for (int dk = 0; dk < 4; ++dk) {
      for (int dj = 0; dj < 4; ++dj) {
        gf_j[dk] += wt[dj] * gf_i[dk][dj];
      }
    }
    // interp in k-dir to get point x_i = x_j = x_k = 0
    for (int dk = 0; dk < 4; ++dk) {
      gf_avg += wt[dk] * gf_j[dk];
    }
  }
  return gf_avg / T(3);
}

////////////////////////////////////////////////////////////////////////////////
// gpu4 E1 (DESIGN S3-S5, S7, S12; ledger K008, K014(1)): 4th-order interpolation
// of vertex-centred grid functions to cell centres, faces and edges.
//
// Tensor product of the 1D 4-point midpoint interpolant (-1, 9, 9, -1)/16 on the
// vertices I-1, I, I+1, I+2 in every direction that is not vertex-centred at the
// target. Error O(h^4) per direction. Evaluated separably: a 4-point pass along the
// first interpolated direction per line, then the line results are weighted by the
// product of the remaining 1D weights. The *_n forms take N grid functions with the
// same layout and do every component in one pass over the stencil (all ten metric
// components at a cell centre: 64 vertices, 64 + 16 multiply-adds per component).
//
// Fallback: where the 4-point stencil does not fit inside the grid function's
// array (the outermost ghost layer), the v1 2-point mean (calc_avg_v2c/v2f/v2e)
// is returned for every component. The check uses the array bounds of the grid
// function (GF3D2layout imin/imax), so it is exact on every component and patch.
//
// All functions are CCTK_DEVICE CCTK_HOST, branch only on the stencil fit, and
// allocate nothing; they are safe inside loop_*_device kernels.
////////////////////////////////////////////////////////////////////////////////

namespace interp4_detail {
// 1D weights of the midpoint interpolant at offsets -1, 0, 1, 2 (index a = 0..3)
template <typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T w4(const int a) {
  return (a == 0 || a == 3) ? T(-1) / T(16) : T(9) / T(16);
}

// 1D 4th-order derivative weights at the midpoint, times 24 dx: (1, -27, 27, -1)
template <typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T d4(const int a) {
  return a == 0 ? T(1) : a == 1 ? T(-27) : a == 2 ? T(27) : T(-1);
}

// True if the vertex stencil I-1 .. I+2 along d lies inside gf's array
template <typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline bool
fits(const GF3D2<const T> &gf, const vect<int, dim> &I, const int d) {
  return I[d] - 1 >= gf.layout.imin[d] && I[d] + 2 < gf.layout.imax[d];
}

// Weighted sum over the tensor stencil. IX/IY/IZ select the interpolated
// directions; a direction that is not interpolated stays at offset 0.
// get(n, J) returns component n at vertex J.
template <bool IX, bool IY, bool IZ, int N, typename T, typename G>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline array<T, N>
interp4_core(const G &get, const PointDesc &p) {
  array<T, N> acc;
  for (int n = 0; n < N; ++n)
    acc[n] = 0;
  constexpr int nb = IY ? 4 : 1, nc = IZ ? 4 : 1;
  for (int c = 0; c < nc; ++c) {
    for (int b = 0; b < nb; ++b) {
      const T wbc = (IY ? w4<T>(b) : T(1)) * (IZ ? w4<T>(c) : T(1));
      const vect<int, dim> J =
          p.I + p.DI[1] * (IY ? b - 1 : 0) + p.DI[2] * (IZ ? c - 1 : 0);
      for (int n = 0; n < N; ++n) {
        T line;
        if constexpr (IX)
          line = w4<T>(1) * (get(n, J) + get(n, J + p.DI[0])) +
                 w4<T>(0) * (get(n, J - p.DI[0]) + get(n, J + 2 * p.DI[0]));
        else
          line = get(n, J);
        acc[n] += wbc * line;
      }
    }
  }
  return acc;
}

// The v1 2-point mean over the same directions, in the summation order of
// calc_avg_v2c / calc_avg_v2f / calc_avg_v2e.
template <bool IX, bool IY, bool IZ, int N, typename T, typename G>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline array<T, N>
avg2_core(const G &get, const PointDesc &p) {
  array<T, N> acc;
  for (int n = 0; n < N; ++n)
    acc[n] = 0;
  constexpr int na = IX ? 2 : 1, nb = IY ? 2 : 1, nc = IZ ? 2 : 1;
  constexpr T scale = T(1) / T(na * nb * nc);
  for (int c = 0; c < nc; ++c)
    for (int b = 0; b < nb; ++b)
      for (int a = 0; a < na; ++a)
        for (int n = 0; n < N; ++n)
          acc[n] += get(n, p.I + p.DI[0] * a + p.DI[1] * b + p.DI[2] * c);
  for (int n = 0; n < N; ++n)
    acc[n] *= scale;
  return acc;
}

template <bool IX, bool IY, bool IZ, typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline bool
fits_dirs(const GF3D2<const T> &gf, const vect<int, dim> &I) {
  return (!IX || fits(gf, I, 0)) && (!IY || fits(gf, I, 1)) &&
         (!IZ || fits(gf, I, 2));
}

template <bool IX, bool IY, bool IZ, int N, typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline array<T, N>
interp4_n(const array<GF3D2<const T>, N> &gfs, const PointDesc &p) {
  const auto get = [&](const int n, const vect<int, dim> &J)
                       CCTK_ATTRIBUTE_ALWAYS_INLINE { return gfs[n](J); };
  return fits_dirs<IX, IY, IZ>(gfs[0], p.I)
             ? interp4_core<IX, IY, IZ, N, T>(get, p)
             : avg2_core<IX, IY, IZ, N, T>(get, p);
}

template <int dir> struct face_dirs {
  static constexpr bool x = dir != 0, y = dir != 1, z = dir != 2;
};
template <int dir> struct edge_dirs {
  static constexpr bool x = dir == 0, y = dir == 1, z = dir == 2;
};
} // namespace interp4_detail

// True if the 4th-order cell-centre stencil of a vertex-centred grid function
// fits at the cell p.I (false only in the outermost ghost layer).
template <typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline bool
interp4_fits_v2c(const GF3D2<const T> &gf, const PointDesc &p) {
  return interp4_detail::fits_dirs<true, true, true>(gf, p.I);
}

// One component, vertex to cell centre (64 vertices)
template <typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T
calc_interp4_v2c(const GF3D2<const T> &gf, const PointDesc &p) {
  return interp4_detail::interp4_n<true, true, true, 1, T>({gf}, p)[0];
}

// One component, vertex to the face normal to dir with base index p.I
// (same location as calc_avg_v2f<dir>; 16 vertices)
template <int dir, typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T
calc_interp4_v2f(const GF3D2<const T> &gf, const PointDesc &p) {
  using D = interp4_detail::face_dirs<dir>;
  return interp4_detail::interp4_n<D::x, D::y, D::z, 1, T>({gf}, p)[0];
}

// One component, vertex to the midpoint of the edge along dir with base index
// p.I (same location as calc_avg_v2e<dir>; 4 vertices)
template <int dir, typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T
calc_interp4_v2e(const GF3D2<const T> &gf, const PointDesc &p) {
  using D = interp4_detail::edge_dirs<dir>;
  return interp4_detail::interp4_n<D::x, D::y, D::z, 1, T>({gf}, p)[0];
}

// N components in one pass (all must share one layout, e.g. the ADM metric)
template <int N, typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline array<T, N>
calc_interp4_v2c(const array<GF3D2<const T>, N> &gfs, const PointDesc &p) {
  return interp4_detail::interp4_n<true, true, true, N, T>(gfs, p);
}
template <int dir, int N, typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline array<T, N>
calc_interp4_v2f(const array<GF3D2<const T>, N> &gfs, const PointDesc &p) {
  using D = interp4_detail::face_dirs<dir>;
  return interp4_detail::interp4_n<D::x, D::y, D::z, N, T>(gfs, p);
}
template <int dir, int N, typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline array<T, N>
calc_interp4_v2e(const array<GF3D2<const T>, N> &gfs, const PointDesc &p) {
  using D = interp4_detail::edge_dirs<dir>;
  return interp4_detail::interp4_n<D::x, D::y, D::z, N, T>(gfs, p);
}

// Lapse, shift and spatial metric at one location.
template <typename T> struct metric_pt {
  T alp;
  vec<T, 3> beta;
  smat<T, 3> g;
};

namespace interp4_detail {
template <typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline array<GF3D2<const T>, 10>
metric_gfs(const GF3D2<const T> &alp, const vec<GF3D2<const T>, 3> &beta,
           const smat<GF3D2<const T>, 3> &g) {
  return {alp,     beta(0), beta(1), beta(2), g(0, 0),
          g(0, 1), g(0, 2), g(1, 1), g(1, 2), g(2, 2)};
}
template <typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline metric_pt<T>
metric_from(const array<T, 10> &m) {
  return {m[0], {m[1], m[2], m[3]}, {m[4], m[5], m[6], m[7], m[8], m[9]}};
}

// True if the symmetric matrix (xx, xy, xz, yy, yz, zz) is positive definite
// (Sylvester's criterion; false for NaN).
template <typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline bool
positive_definite(const T xx, const T xy, const T xz, const T yy, const T yz,
                  const T zz) {
  return xx > 0 && xx * yy - xy * xy > 0 &&
         xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) +
                 xz * (xy * yz - yy * xz) >
             0;
}

// The ten metric components with the 4-point stencil. The stencil has negative
// weights, so next to a puncture or a coordinate singularity the interpolated
// 3-metric can lose positive definiteness and its determinant its sign. There
// (and in the outermost ghost layer) all ten components take the 2-point mean,
// a convex combination of the vertex metrics.
template <bool IX, bool IY, bool IZ, typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline metric_pt<T>
interp4_metric(const array<GF3D2<const T>, 10> &gfs, const PointDesc &p) {
  const auto get = [&](const int n, const vect<int, dim> &J)
                       CCTK_ATTRIBUTE_ALWAYS_INLINE { return gfs[n](J); };
  if (fits_dirs<IX, IY, IZ>(gfs[0], p.I)) {
    const array<T, 10> m = interp4_core<IX, IY, IZ, 10, T>(get, p);
    if (positive_definite(m[4], m[5], m[6], m[7], m[8], m[9]))
      return metric_from(m);
  }
  return metric_from(avg2_core<IX, IY, IZ, 10, T>(get, p));
}
} // namespace interp4_detail

// The ten metric components at the cell centre, interpolated at ORDER 2 (the v1
// calc_avg_v2c per component, bit for bit) or 4 (one pass, 2nd-order fallback in
// the outermost ghost layer and where the result is not positive definite).
template <int ORDER, typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline metric_pt<T>
calc_metric_v2c(const GF3D2<const T> &alp, const vec<GF3D2<const T>, 3> &beta,
                const smat<GF3D2<const T>, 3> &g, const PointDesc &p) {
  static_assert(ORDER == 2 || ORDER == 4, "ORDER must be 2 or 4");
  if constexpr (ORDER == 4) {
    return interp4_detail::interp4_metric<true, true, true, T>(
        interp4_detail::metric_gfs(alp, beta, g), p);
  } else {
    return {calc_avg_v2c(alp, p),
            vec<T, 3>([&](int i) ARITH_INLINE { return calc_avg_v2c(beta(i), p); }),
            smat<T, 3>([&](int i, int j) ARITH_INLINE {
              return calc_avg_v2c(g(i, j), p);
            })};
  }
}

// Face (normal dir) and edge (along dir) forms for the E2 call sites
template <int dir, typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline metric_pt<T>
calc_interp4_metric_v2f(const GF3D2<const T> &alp,
                        const vec<GF3D2<const T>, 3> &beta,
                        const smat<GF3D2<const T>, 3> &g, const PointDesc &p) {
  using D = interp4_detail::face_dirs<dir>;
  return interp4_detail::interp4_metric<D::x, D::y, D::z, T>(
      interp4_detail::metric_gfs(alp, beta, g), p);
}
template <int dir, typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline metric_pt<T>
calc_interp4_metric_v2e(const GF3D2<const T> &alp,
                        const vec<GF3D2<const T>, 3> &beta,
                        const smat<GF3D2<const T>, 3> &g, const PointDesc &p) {
  using D = interp4_detail::edge_dirs<dir>;
  return interp4_detail::interp4_metric<D::x, D::y, D::z, T>(
      interp4_detail::metric_gfs(alp, beta, g), p);
}

// A symmetric tensor (e.g. K_ij) at the cell centre, ORDER 2 (v1) or 4
template <int ORDER, typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline smat<T, 3>
calc_smat_v2c(const smat<GF3D2<const T>, 3> &gf, const PointDesc &p) {
  static_assert(ORDER == 2 || ORDER == 4, "ORDER must be 2 or 4");
  if constexpr (ORDER == 4) {
    const array<T, 6> k = calc_interp4_v2c<6, T>(
        {gf(0, 0), gf(0, 1), gf(0, 2), gf(1, 1), gf(1, 2), gf(2, 2)}, p);
    return {k[0], k[1], k[2], k[3], k[4], k[5]};
  } else {
    return smat<T, 3>(
        [&](int i, int j) ARITH_INLINE { return calc_avg_v2c(gf(i, j), p); });
  }
}

// The spatial metric at the cell centre, ORDER 2 (v1) or 4. Order 4 takes the
// 2-point mean at the same cells as calc_metric_v2c<4> (outermost ghost layer, or
// not positive definite), so both give the same sqrt(gamma).
template <int ORDER, typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline smat<T, 3>
calc_gamma_v2c(const smat<GF3D2<const T>, 3> &gf, const PointDesc &p) {
  const smat<T, 3> g = calc_smat_v2c<ORDER>(gf, p);
  if constexpr (ORDER == 4) {
    if (!interp4_detail::positive_definite(g(0, 0), g(0, 1), g(0, 2), g(1, 1),
                                           g(1, 2), g(2, 2)))
      return calc_smat_v2c<2>(gf, p);
  }
  return g;
}

// K_ij at the cell centre at order 4, or the 2-point mean at the cells where
// calc_metric_v2c<4> takes it, so that metric and curvature stay consistent.
template <typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline smat<T, 3>
calc_curv4_v2c(const smat<GF3D2<const T>, 3> &gf_g,
               const smat<GF3D2<const T>, 3> &gf_k, const PointDesc &p) {
  const smat<T, 3> g = calc_smat_v2c<4>(gf_g, p);
  return interp4_detail::positive_definite(g(0, 0), g(0, 1), g(0, 2), g(1, 1),
                                           g(1, 2), g(2, 2))
             ? calc_smat_v2c<4>(gf_k, p)
             : calc_smat_v2c<2>(gf_k, p);
}

// Value and gradient at the cell centre from one pass over the 64-vertex stencil:
// returns {f, d_x f, d_y f, d_z f}. Value: calc_interp4_v2c. Derivative along d:
// 4th-order midpoint difference (1, -27, 27, -1)/(24 dx) along d, interpolated with
// (-1, 9, 9, -1)/16 in the two other directions (the stencil of
// Resistive::calc_fd4_v2c_3d; fully 4th order, unlike calc_fd_v2c<4>, whose
// transverse 4-edge mean is 2nd order, ledger K014(1)). Fallback in the outermost
// ghost layer, and on request (order2): calc_avg_v2c and calc_fd_v2c<2>.
template <typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline array<T, 4>
calc_interp4_grad4_v2c(const GF3D2<const T> &gf, const PointDesc &p,
                       const bool order2 = false) {
  using namespace interp4_detail;
  if (order2 || !interp4_fits_v2c(gf, p)) {
    array<T, 4> r;
    r[0] = calc_avg_v2c(gf, p);
    for (int d = 0; d < dim; ++d) {
      const int j = (d == 0) ? 1 : ((d == 1) ? 2 : 0);
      const int k = (d == 0) ? 2 : ((d == 1) ? 0 : 1);
      const auto dI = p.DI[d], dJ = p.DI[j], dK = p.DI[k];
      const T num = (gf(p.I + dI) - gf(p.I)) + (gf(p.I + dJ + dI) - gf(p.I + dJ)) +
                    (gf(p.I + dK + dI) - gf(p.I + dK)) +
                    (gf(p.I + dJ + dK + dI) - gf(p.I + dJ + dK));
      r[d + 1] = num * (T(0.25) / p.DX[d]);
    }
    return r;
  }
  T val = 0, gx = 0, gy = 0, gz = 0;
  for (int c = 0; c < 4; ++c) {
    for (int b = 0; b < 4; ++b) {
      const vect<int, dim> J = p.I + p.DI[1] * (b - 1) + p.DI[2] * (c - 1);
      const T fm = gf(J - p.DI[0]), f0 = gf(J), f1 = gf(J + p.DI[0]),
              f2 = gf(J + 2 * p.DI[0]);
      const T lw = w4<T>(1) * (f0 + f1) + w4<T>(0) * (fm + f2);
      const T ld = (fm - f2) + T(27) * (f1 - f0);
      const T wb = w4<T>(b), wc = w4<T>(c);
      val += wb * wc * lw;
      gx += wb * wc * ld;
      gy += d4<T>(b) * wc * lw;
      gz += wb * d4<T>(c) * lw;
    }
  }
  return {val, gx / (24 * p.DX[0]), gy / (24 * p.DX[1]), gz / (24 * p.DX[2])};
}

} // namespace AsterUtils

#endif // ASTER_INTERP_HXX

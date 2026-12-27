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
// Fourth-order interpolation of vertex-centred grid functions to cell centres, faces and
// edges: the tensor product of the midpoint interpolant (-1, 9, 9, -1)/16 on the vertices
// I-1 .. I+2 along every direction that is not vertex-centred at the target.
////////////////////////////////////////////////////////////////////////////////

// Lapse, shift and spatial metric at one location.
template <typename T> struct metric_pt {
  T alp;
  vec<T, 3> beta;
  smat<T, 3> g;
};

namespace interp4_detail {
// Interpolation along the directions selected by IX, IY, IZ. P has the index I and the unit
// vectors DI of PointDesc.
template <bool IX, bool IY, bool IZ, typename T, typename P>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T
interp4(const GF3D2<const T> &gf, const P &p) {
  // Offsets instead of index calls, which the compiler would not all inline
  const T *const ptr = gf.ptr + gf.layout.linear(p.I[0], p.I[1], p.I[2]);
  const int di = gf.layout.di, dj = gf.layout.dj, dk = gf.layout.dk;
  const auto mid = [](const T a, const T b, const T c, const T d) ARITH_INLINE {
    return (9 * (b + c) - (a + d)) / 16;
  };
  const auto x = [&](const T *const q) ARITH_INLINE {
    if constexpr (IX)
      return mid(q[-di], q[0], q[di], q[2 * di]);
    else
      return q[0];
  };
  const auto xy = [&](const T *const q) ARITH_INLINE {
    if constexpr (IY)
      return mid(x(q - dj), x(q), x(q + dj), x(q + 2 * dj));
    else
      return x(q);
  };
  if constexpr (IZ)
    return mid(xy(ptr - dk), xy(ptr), xy(ptr + dk), xy(ptr + 2 * dk));
  else
    return xy(ptr);
}

// Mean of the nearest vertices, in the summation order of calc_avg_v2c.
template <bool IX, bool IY, bool IZ, typename T, typename P>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T
interp2(const GF3D2<const T> &gf, const P &p) {
  T sum = 0;
  for (int c = 0; c <= int(IZ); ++c)
    for (int b = 0; b <= int(IY); ++b)
      for (int a = 0; a <= int(IX); ++a)
        sum += gf(p.I + p.DI[0] * a + p.DI[1] * b + p.DI[2] * c);
  return sum * (T(1) / T((1 + IX) * (1 + IY) * (1 + IZ)));
}

// True if the four-point stencil lies inside gf's array (false only in the outermost
// ghost layer).
template <bool IX, bool IY, bool IZ, typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline bool
fits(const GF3D2<const T> &gf, const vect<int, dim> &I) {
  const auto in = [&](const int d) {
    return I[d] - 1 >= gf.layout.imin[d] && I[d] + 2 < gf.layout.imax[d];
  };
  return (!IX || in(0)) && (!IY || in(1)) && (!IZ || in(2));
}

// Smallest leading principal minor: positive for a positive definite matrix (Sylvester).
template <typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T
least_minor(const smat<T, 3> &g) {
  return fmin(fmin(g(0, 0), g(0, 0) * g(1, 1) - g(0, 1) * g(0, 1)), calc_det(g));
}

// Sylvester's criterion; false for NaN.
template <typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline bool
positive_definite(const smat<T, 3> &g) {
  return g(0, 0) > 0 && g(0, 0) * g(1, 1) - g(0, 1) * g(0, 1) > 0 && calc_det(g) > 0;
}

// The negative weights can cost the interpolated 3-metric its positive definiteness next to
// a puncture or a coordinate singularity. There all components take the mean of the nearest
// vertices. A computed weight, no comparison, so that loops over it vectorize.
template <bool IX, bool IY, bool IZ, int ORDER, typename T, typename P>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline metric_pt<T>
interp_metric(const GF3D2<const T> &alp, const vec<GF3D2<const T>, 3> &beta,
              const smat<GF3D2<const T>, 3> &g, const P &p) {
  smat<T, 3> g4;
  T w = 0; // weight of the fourth-order values, 0 or 1
  if constexpr (ORDER == 4) {
    g4 = smat<T, 3>([&](int i, int j)
                        ARITH_INLINE { return interp4<IX, IY, IZ>(g(i, j), p); });
    w = T(0.5) + copysign(T(0.5), least_minor(g4));
  }
  const auto blend = [&](const T high, const GF3D2<const T> &gf) ARITH_INLINE {
    return w * high + (1 - w) * interp2<IX, IY, IZ>(gf, p);
  };
  const auto value = [&](const GF3D2<const T> &gf) ARITH_INLINE {
    if constexpr (ORDER == 4)
      return blend(interp4<IX, IY, IZ>(gf, p), gf);
    else
      return interp2<IX, IY, IZ>(gf, p);
  };
  return {value(alp), vec<T, 3>([&](int i) ARITH_INLINE { return value(beta(i)); }),
          smat<T, 3>([&](int i, int j) ARITH_INLINE {
            if constexpr (ORDER == 4)
              return blend(g4(i, j), g(i, j));
            else
              return interp2<IX, IY, IZ>(g(i, j), p);
          })};
}
} // namespace interp4_detail

// Lapse, shift and 3-metric at the cell centre at ORDER 2 (calc_avg_v2c per component, bit
// for bit) or 4, at the face normal to dir and at the edge along dir with base index p.I.
// The cell form is second order in the outermost ghost layer, the others may not be used there.
template <int ORDER, typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline metric_pt<T>
calc_metric_v2c(const GF3D2<const T> &alp, const vec<GF3D2<const T>, 3> &beta,
                const smat<GF3D2<const T>, 3> &g, const PointDesc &p) {
  if (ORDER == 4 && !interp4_detail::fits<true, true, true>(alp, p.I))
    return interp4_detail::interp_metric<true, true, true, 2>(alp, beta, g, p);
  return interp4_detail::interp_metric<true, true, true, ORDER>(alp, beta, g, p);
}
template <int dir, int ORDER, typename T, typename P>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline metric_pt<T>
calc_metric_v2f(const GF3D2<const T> &alp, const vec<GF3D2<const T>, 3> &beta,
                const smat<GF3D2<const T>, 3> &g, const P &p) {
  return interp4_detail::interp_metric<dir != 0, dir != 1, dir != 2, ORDER>(alp, beta, g, p);
}
template <int dir, int ORDER, typename T, typename P>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline metric_pt<T>
calc_metric_v2e(const GF3D2<const T> &alp, const vec<GF3D2<const T>, 3> &beta,
                const smat<GF3D2<const T>, 3> &g, const P &p) {
  return interp4_detail::interp_metric<dir == 0, dir == 1, dir == 2, ORDER>(alp, beta, g, p);
}

// The spatial metric of calc_metric_v2c<ORDER>.
template <int ORDER, typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline smat<T, 3>
calc_gamma_v2c(const smat<GF3D2<const T>, 3> &gf, const PointDesc &p) {
  using namespace interp4_detail;
  if (ORDER == 4 && fits<true, true, true>(gf(0, 0), p.I)) {
    const smat<T, 3> g([&](int i, int j)
                           ARITH_INLINE { return interp4<true, true, true>(gf(i, j), p); });
    if (positive_definite(g))
      return g;
  }
  return smat<T, 3>([&](int i, int j) ARITH_INLINE { return calc_avg_v2c(gf(i, j), p); });
}

// Symmetric tensor stencil on the N = 2 or 4 vertices around the cell centre: weights of the
// inner and outer pair, w interpolates, d differentiates (times dx).
template <typename T> struct stencil_v2c {
  T w_in, w_out, d_in, d_out;
};

// {f, d_x f, d_y f, d_z f} at the cell centre, one pass over the stencil. No loops, so that
// loops over it vectorize.
template <int N, typename T, typename P>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline array<T, 4>
calc_value_grad_v2c(const GF3D2<const T> &gf, const P &p, const vect<T, dim> &dx,
                    const stencil_v2c<T> &s) {
  // q(-1), q(0), q(1), q(2) along one direction
  const auto value = [&](const T a, const T b, const T c, const T d) ARITH_INLINE {
    return N == 4 ? s.w_in * (b + c) + s.w_out * (a + d) : s.w_in * (b + c);
  };
  const auto slope = [&](const T a, const T b, const T c, const T d) ARITH_INLINE {
    return N == 4 ? s.d_in * (c - b) + s.d_out * (d - a) : s.d_in * (c - b);
  };
  // Offsets instead of 64 index calls, which the compiler would not all inline
  const T *const ptr = gf.ptr + gf.layout.linear(p.I[0], p.I[1], p.I[2]);
  const auto &g = gf.layout;
  const auto at = [&](const int a, const int b, const int c) ARITH_INLINE {
    const bool used = N == 4 || (a >= 0 && a < 2 && b >= 0 && b < 2 && c >= 0 && c < 2);
    return used ? ptr[a * g.di + b * g.dj + c * g.dk] : T(0);
  };
  const auto x = [&](const int b, const int c) ARITH_INLINE {
    const T q[4] = {at(-1, b, c), at(0, b, c), at(1, b, c), at(2, b, c)};
    return array<T, 2>{value(q[0], q[1], q[2], q[3]), slope(q[0], q[1], q[2], q[3])};
  };
  const auto xy = [&](const int c) ARITH_INLINE {
    const array<T, 2> q[4] = {x(-1, c), x(0, c), x(1, c), x(2, c)};
    return array<T, 3>{value(q[0][0], q[1][0], q[2][0], q[3][0]),
                       value(q[0][1], q[1][1], q[2][1], q[3][1]),
                       slope(q[0][0], q[1][0], q[2][0], q[3][0])};
  };
  const array<T, 3> q[4] = {xy(-1), xy(0), xy(1), xy(2)};
  return {value(q[0][0], q[1][0], q[2][0], q[3][0]),
          value(q[0][1], q[1][1], q[2][1], q[3][1]) / dx[0],
          value(q[0][2], q[1][2], q[2][2], q[3][2]) / dx[1],
          slope(q[0][0], q[1][0], q[2][0], q[3][0]) / dx[2]};
}

} // namespace AsterUtils

#endif // ASTER_INTERP_HXX

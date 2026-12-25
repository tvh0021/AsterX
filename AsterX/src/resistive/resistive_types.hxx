#ifndef ASTERX_RESISTIVE_TYPES_HXX
#define ASTERX_RESISTIVE_TYPES_HXX

// Shared types of the resistive pointwise headers (declarations only).
// Everything callable from a kernel is
// CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline.

#include <cctk.h>

#include <mat.hxx>
#include <vec.hxx>

#include <limits>

#include "atmo.hxx"
#include "cons.hxx"
#include "prims.hxx"

namespace AsterX {
namespace Resistive {

using Arith::smat;
using Arith::vec;
using Con2PrimFactory::atmosphere;
using Con2PrimFactory::cons_vars;
using Con2PrimFactory::prim_vars;

// The stubs return this. Evaluated by the compiler, no library call at run time.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL nan_real() {
  return std::numeric_limits<CCTK_REAL>::quiet_NaN();
}

CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline vec<CCTK_REAL, 3>
nan_vec3() {
  return vec<CCTK_REAL, 3>::pure(nan_real());
}

CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline smat<CCTK_REAL, 3>
nan_smat3() {
  return smat<CCTK_REAL, 3>::pure(nan_real());
}

// ADM metric at a point: lapse, contravariant shift, covariant and contravariant
// spatial metric, sqrt(det gamma).
struct metric3 {
  CCTK_REAL alp;
  vec<CCTK_REAL, 3> betaup;
  smat<CCTK_REAL, 3> glo, gup;
  CCTK_REAL sqrtg;
};

// (M a)_i = M_ij a^j for a symmetric 3x3 matrix.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline vec<CCTK_REAL, 3>
mat_vec3(const smat<CCTK_REAL, 3> &M, const vec<CCTK_REAL, 3> &a) {
  return vec<CCTK_REAL, 3>{M(0, 0) * a(0) + M(0, 1) * a(1) + M(0, 2) * a(2),
                           M(1, 0) * a(0) + M(1, 1) * a(1) + M(1, 2) * a(2),
                           M(2, 0) * a(0) + M(2, 1) * a(1) + M(2, 2) * a(2)};
}

// a_i = gamma_ij a^j.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline vec<CCTK_REAL, 3>
lower3(const metric3 &m, const vec<CCTK_REAL, 3> &a) {
  return mat_vec3(m.glo, a);
}

// a^i b_i = gamma_ij a^i b^j.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
dot3(const metric3 &m, const vec<CCTK_REAL, 3> &a, const vec<CCTK_REAL, 3> &b) {
  const vec<CCTK_REAL, 3> bl = lower3(m, b);
  return a(0) * bl(0) + a(1) * bl(1) + a(2) * bl(2);
}

// Plain [ijk] a_j b_k of two component triples, no metric factor.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline vec<CCTK_REAL, 3>
levi_civita(const vec<CCTK_REAL, 3> &a, const vec<CCTK_REAL, 3> &b) {
  return vec<CCTK_REAL, 3>{a(1) * b(2) - a(2) * b(1), a(2) * b(0) - a(0) * b(2),
                           a(0) * b(1) - a(1) * b(0)};
}

// (a x b)^i = [ijk] a_j b_k / s with lowered a_j, b_k (equation set sec. 0).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline vec<CCTK_REAL, 3>
cross_up(const metric3 &m, const vec<CCTK_REAL, 3> &a,
         const vec<CCTK_REAL, 3> &b) {
  return levi_civita(lower3(m, a), lower3(m, b)) / m.sqrtg;
}

// (a x b)_i = s [ijk] a^j b^k (equation set sec. 0).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline vec<CCTK_REAL, 3>
cross_lo(const metric3 &m, const vec<CCTK_REAL, 3> &a,
         const vec<CCTK_REAL, 3> &b) {
  return m.sqrtg * levi_civita(a, b);
}

// Physical (contravariant) electric and magnetic field.
struct em_state {
  vec<CCTK_REAL, 3> E, B;
};

// Stage base of the implicit solve.
struct stage_base {
  CCTK_REAL D, tau;
  vec<CCTK_REAL, 3> S_lo, Bcons, Econs_star;
};

// Iteration limit of the implicit stage solve. A cell that reaches it goes on to the next
// starting guess of the recovery chain.
constexpr int newton_max_iter = 50;

struct imp_params {
  CCTK_REAL tol = 1e-12;
  int max_iter = newton_max_iter;
  bool continuation = true;
  // The method takes the stiff source explicitly at stage 0 (a_imp[0][0] == 0: IMEX42L,
  // ARK436L2SA), so intermediate bases E_* carry a stage-0 term of size sigma dt |r|,
  // which cancels in the final stage base only if no earlier stage kept its base. false
  // (a_imp[0][0] != 0, e.g. IMEX32L) keeps the solve bit for bit; true changes the
  // pre-check and the last resort of stage_solve. See AsterX_Resistive_ImplicitStep_Solve.
  bool explicit_stiff_stage0 = false;
};

enum class stage_status : int { ok = 0, ok_fallback = 1, failed = 2 };

struct stage_result {
  vec<CCTK_REAL, 3> E;
  prim_vars pv;
  stage_status status;
  int iters;
  CCTK_REAL resid;
  int rung;
};

} // namespace Resistive
} // namespace AsterX

#endif // ASTERX_RESISTIVE_TYPES_HXX

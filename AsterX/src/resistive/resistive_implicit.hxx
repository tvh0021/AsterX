#ifndef ASTERX_RESISTIVE_IMPLICIT_HXX
#define ASTERX_RESISTIVE_IMPLICIT_HXX

// Implicit stage: equation set (c5)-(c8), (d4)-(d7), (d12).
// Version 1 closes on IdealGas.

#include <loop_device.hxx>

#include <cmath>
#include <limits>
#include <type_traits>

#include "resistive_c2p.hxx"
#include "resistive_charge.hxx"
#include "resistive_ohm.hxx"
#include "resistive_types.hxx"

namespace AsterX {
namespace Resistive {

// (c6) stable large-lambda form: E = a E_* - (1 - a) C + (b - a) E_*par with
// a = 1/(1 + lambda), b = 1/(1 + lambda/W^2), C = v x B, E_*par = v (E_*.v)/v^2;
// at v = 0 the last term is absent.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline vec<CCTK_REAL, 3>
efield_fixed_velocity(const metric3 &m, const vec<CCTK_REAL, 3> &v, CCTK_REAL W,
                      const vec<CCTK_REAL, 3> &B, const vec<CCTK_REAL, 3> &Estar,
                      CCTK_REAL lambda) {
  const CCTK_REAL a = 1 / (1 + lambda);
  vec<CCTK_REAL, 3> E = a * Estar - (lambda * a) * cross_up(m, v, B);
  const CCTK_REAL v2 = dot3(m, v, v);
  if (v2 > 0) {
    const CCTK_REAL b = 1 / (1 + lambda / (W * W));
    E += ((b - a) * dot3(m, Estar, v) / v2) * v;
  }
  return E;
}

// Solve A x = rhs by Gaussian elimination with partial pivoting (d6).
// Returns false on a zero or non-finite pivot.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline bool
solve3_pivoted(Arith::mat<CCTK_REAL, 3> A, vec<CCTK_REAL, 3> rhs,
               vec<CCTK_REAL, 3> &x) {
  for (int c = 0; c < 3; ++c) {
    int piv = c;
    for (int r = c + 1; r < 3; ++r)
      if (std::fabs(A(r, c)) > std::fabs(A(piv, c)))
        piv = r;
    if (!(std::fabs(A(piv, c)) > 0))
      return false;
    for (int k = 0; k < 3; ++k) {
      const CCTK_REAL t = A(c, k);
      A(c, k) = A(piv, k);
      A(piv, k) = t;
    }
    const CCTK_REAL t = rhs(c);
    rhs(c) = rhs(piv);
    rhs(piv) = t;
    for (int r = c + 1; r < 3; ++r) {
      const CCTK_REAL f = A(r, c) / A(c, c);
      for (int k = c; k < 3; ++k)
        A(r, k) -= f * A(c, k);
      rhs(r) -= f * rhs(c);
    }
  }
  for (int r = 2; r >= 0; --r) {
    CCTK_REAL t = rhs(r);
    for (int k = r + 1; k < 3; ++k)
      t -= A(r, k) * x(k);
    x(r) = t / A(r, r);
  }
  return std::isfinite(x(0)) && std::isfinite(x(1)) && std::isfinite(x(2));
}

// Undensitized stage problem (d1): D, U_tot = tau/s + D, S_i, B^i, E_*^i, K = h alpha
// sigma, k_g = (Gamma - 1)/Gamma (d5).
struct stage_problem {
  CCTK_REAL D, U_tot;
  vec<CCTK_REAL, 3> S, B, Es;
  CCTK_REAL K, kg;
};

// One trial point: w = W v (d4), E(w) by (c6), U_f at E(w), p and the residual
// f_i = Z w_i / W + eps_ijk E^j B^k - S_i (d5) with |F| = sqrt(gamma^ij f_i f_j) (d7).
struct stage_point {
  vec<CCTK_REAL, 3> w, v, E, F;
  CCTK_REAL W, U_f, p, Fnorm;
};

CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline stage_point
stage_eval(const metric3 &m, const stage_problem &pb, const vec<CCTK_REAL, 3> &w) {
  stage_point pt;
  pt.w = w;
  pt.W = std::sqrt(1 + dot3(m, w, w));
  pt.v = w / pt.W;
  pt.E = efield_fixed_velocity(m, pt.v, pt.W, pb.B, pb.Es, pb.K * pt.W);
  pt.U_f = pb.U_tot - 0.5 * (dot3(m, pt.E, pt.E) + dot3(m, pb.B, pb.B));
  // p = Z - U_f = k_g (U_f - D W)/(W^2 - k_g), without the subtraction Z - U_f.
  pt.p = pb.kg * (pt.U_f - pb.D * pt.W) / (pt.W * pt.W - pb.kg);
  const CCTK_REAL Z = pt.U_f + pt.p;
  pt.F = (Z / pt.W) * lower3(m, w) + cross_lo(m, pt.E, pb.B) - pb.S;
  pt.Fnorm = std::sqrt(dot3(m, mat_vec3(m.gup, pt.F), mat_vec3(m.gup, pt.F)));
  return pt;
}

// Analytic Jacobian J_ij = df_i/dw^j (d6) with A = Z/W and
// M_E dE/dw^j = -(dlambda/dw^j) r - lambda dC/dw^j + lambda[(E.dv) v + (E.v) dv],
// solved in closed form: M_E^-1 y = a [y + lambda b (y.v) v] (the (c6) inverse).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline Arith::mat<CCTK_REAL, 3>
stage_jacobian(const metric3 &m, const stage_problem &pb, const stage_point &pt) {
  const CCTK_REAL W = pt.W;
  const CCTK_REAL lambda = pb.K * W;
  const CCTK_REAL a = 1 / (1 + lambda);
  const CCTK_REAL b = 1 / (1 + lambda / (W * W));
  const CCTK_REAL den = W * W - pb.kg;
  const CCTK_REAL A = (pt.U_f + pt.p) / W;
  const CCTK_REAL Ev = dot3(m, pt.E, pt.v);
  const vec<CCTK_REAL, 3> wl = lower3(m, pt.w);
  const vec<CCTK_REAL, 3> r = ohm_bracket(m, pt.v, em_state{pt.E, pb.B});
  Arith::mat<CCTK_REAL, 3> J;
  for (int j = 0; j < 3; ++j) {
    const vec<CCTK_REAL, 3> dv = (vec<CCTK_REAL, 3>::unit(j) - (wl(j) / W) * pt.v) / W;
    const vec<CCTK_REAL, 3> y = -(pb.K * wl(j) / W) * r - lambda * cross_up(m, dv, pb.B) +
                                lambda * (dot3(m, pt.E, dv) * pt.v + Ev * dv);
    const vec<CCTK_REAL, 3> dE = a * (y + (lambda * b * dot3(m, y, pt.v)) * pt.v);
    const CCTK_REAL dA =
        (pt.U_f * wl(j) / W - W * dot3(m, pt.E, dE) - 2 * A * wl(j)) / den;
    const vec<CCTK_REAL, 3> col = dA * wl + cross_lo(m, dE, pb.B);
    for (int i = 0; i < 3; ++i)
      J(i, j) = A * m.glo(i, j) + col(i);
  }
  return J;
}

// (d7) acceptance: |F|/U_tot <= tol, p > 0, and the state at the stored E passes (d2).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline bool
stage_accept(const metric3 &m, const stage_problem &pb, const stage_point &pt,
             CCTK_REAL tol) {
  return pt.Fnorm <= tol * pb.U_tot && pt.p > 0 &&
         fixedE_admissible(m, pb.D, pt.U_f, pb.S - cross_lo(m, pt.E, pb.B));
}

struct newton_attempt {
  stage_point pt;
  int iters;
  bool ok;
};

// One safeguarded Newton attempt from w0 (d7): step cap 2(1 + |w|), halving line
// search until |F| decreases, stopped below 1e-3,
// at most ip.max_iter iterations.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline newton_attempt
stage_newton(const metric3 &m, const stage_problem &pb, const vec<CCTK_REAL, 3> &w0,
             const imp_params &ip) {
  newton_attempt at{stage_eval(m, pb, w0), 0, false};
  while (true) {
    if (stage_accept(m, pb, at.pt, ip.tol)) {
      at.ok = true;
      return at;
    }
    if (at.iters >= ip.max_iter || !std::isfinite(at.pt.Fnorm))
      return at;
    ++at.iters;
    vec<CCTK_REAL, 3> dw;
    if (!solve3_pivoted(stage_jacobian(m, pb, at.pt), -at.pt.F, dw))
      return at;
    const CCTK_REAL cap = 2 * (1 + std::sqrt(dot3(m, at.pt.w, at.pt.w)));
    const CCTK_REAL ndw = std::sqrt(dot3(m, dw, dw));
    if (ndw > cap)
      dw *= cap / ndw;
    CCTK_REAL step = 1;
    stage_point trial = stage_eval(m, pb, at.pt.w + dw);
    while (!(trial.Fnorm < at.pt.Fnorm) && step >= 1e-3) {
      step *= 0.5;
      trial = stage_eval(m, pb, at.pt.w + step * dw);
    }
    at.pt = trial;
  }
}

// Stiffness continuation in K: from the grid
// seed, lower K by decades j = 1..12 until a solve is accepted, then climb back in
// log10 K, halving the step on a failure until it falls below 1/64.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline newton_attempt
stage_continuation(const metric3 &m, stage_problem pb, const vec<CCTK_REAL, 3> &w0,
                   const imp_params &ip) {
  const CCTK_REAL K = pb.K;
  const CCTK_REAL lK = std::log10(K);
  newton_attempt at{stage_eval(m, pb, w0), 0, false};
  CCTK_REAL lk = lK;
  using std::max;
  for (int j = max(ip.first - 1, 1); j < ip.last && !at.ok; ++j) {
    lk = lK - j;
    pb.K = K * std::pow(CCTK_REAL(10), CCTK_REAL(-j));
    at = stage_newton(m, pb, w0, ip);
  }
  CCTK_REAL step = 1;
  while (at.ok && lk < lK && ip.last == 13) {
    const CCTK_REAL next = std::fmin(lK, lk + step);
    pb.K = next >= lK ? K : std::pow(CCTK_REAL(10), next);
    const newton_attempt up = stage_newton(m, pb, at.pt.w, ip);
    if (up.ok) {
      at = up;
      lk = next;
    } else {
      step *= 0.5;
      at.ok = step >= CCTK_REAL(1) / 64;
    }
  }
  return at;
}

// Pre-check of stage_solve: true if the fixed-E admissibility (d2) holds at the stage
// base E_*, or, under ip.explicit_stiff_stage0, at the (c6) field of the seed velocity
// (pt_seed, read only then). Shared with the RESISTIVE-STAGEDIAG diagnostic.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline bool
stage_base_admissible(const metric3 &m, const stage_problem &pb, const imp_params &ip,
                      const stage_point &pt_seed) {
  const CCTK_REAL Uf0 = pb.U_tot - 0.5 * (dot3(m, pb.Es, pb.Es) + dot3(m, pb.B, pb.B));
  return fixedE_admissible(m, pb.D, Uf0, pb.S - cross_lo(m, pb.Es, pb.B)) ||
         (ip.explicit_stiff_stage0 &&
          fixedE_admissible(m, pb.D, pt_seed.U_f, pb.S - cross_lo(m, pt_seed.E, pb.B)));
}

// Stage solve on the undensitized problem, chain of (d7): pre-check, grid seed,
// ideal-MHD seed, continuation (ip.continuation), last resort. The last resort is
// stage_status::failed with E = E_* and pv = seed (d12); with ip.explicit_stiff_stage0
// its E is the (c6) field at the seed velocity instead (see below). E is returned
// undensitized; the adapter writes calE = calE_* + s (E - E_*).
template <typename EOS>
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline stage_result
stage_solve(const metric3 &m, const stage_problem &pb, const imp_params &ip,
            const prim_vars &seed, const EOS &eos) {
  stage_result res;
  res.E = pb.Es;
  res.pv = seed;
  res.status = stage_status::failed;
  res.iters = 0;
  res.resid = nan_real();
  res.rung = -1;
  // Ideal-MHD seed: Palenzuela on the densitized totals with the real B; a seed is
  // never written, so its atmosphere cut is 0. Solved at most once, on demand.
  const CCTK_REAL s = m.sqrtg;
  prim_vars pv = seed;
  cons_vars cv(s * pb.D, s * pb.S, s * (pb.U_tot - pb.D), s * pb.D * seed.Ye, 0,
               s * pb.B);
  const atmosphere no_atmo(0, 0, seed.Ye, 0, 0, 0, 0);
  bool ideal_tried = false;
  bool ideal_ok = false;
  const vec<CCTK_REAL, 3> w_grid = seed.w_lor * seed.vel;
  // With ip.explicit_stiff_stage0 (a_imp[0][0] == 0: IMEX42L, ARK436L2SA) intermediate
  // stage bases E_* carry a stage-0 term of size sigma dt |r| (see
  // AsterX_Resistive_ImplicitStep_Solve). The solved E (c6) weights the part of E_*
  // perpendicular to v by 1/(1 + K W) and the part along v by 1/(1 + K/W). The pre-check
  // and the last resort then use the (c6) field at the seed velocity, E_seed, in which
  // the term carries those weights:
  // - pre-check: E_* is also tested at E_seed, closer to the solution than E_* is;
  // - last resort: E = E_seed (frozen-velocity implicit field). Keeping E_* would give
  //   this stage a zero implicit source, so the stage-0 term would not cancel in the
  //   later stages, and the next step's stage 0 would multiply what is left by about
  //   sigma dt.
  // The cell is still reported as failed.
  stage_point pt_seed;
  if (ip.explicit_stiff_stage0) {
    pt_seed = stage_eval(m, pb, w_grid);
    res.E = pt_seed.E;
  }
  // Pre-check: an inadmissible stage base with no ideal-MHD root goes straight
  // to the last resort; with an ideal root it runs the full chain.
  if (!stage_base_admissible(m, pb, ip, pt_seed)) {
    if (!ip.ideal)
      return res;
    ideal_ok = ideal_solver_call(0, eos, no_atmo, ip.max_iter, ip.tol, m, pv, cv);
    ideal_tried = true;
    if (!ideal_ok)
      return res;
  }
  const bool climbs = ip.continuation && pb.K > 0;
  const int first = climbs ? ip.first : 0;
  newton_attempt at{};
  if (first == 0) {
    at = stage_newton(m, pb, w_grid, ip);
    res.rung = 0;
  }
  if (!at.ok && first <= 1 && ip.last >= 1) {
    if (!ideal_tried)
      ideal_ok = ideal_solver_call(0, eos, no_atmo, ip.max_iter, ip.tol, m, pv, cv);
    if (ideal_ok) {
      at = stage_newton(m, pb, pv.w_lor * pv.vel, ip);
      res.rung = 1;
    }
  }
  if (!at.ok && climbs && ip.last >= 2) {
    at = stage_continuation(m, pb, w_grid, ip);
    res.rung = 2;
  }
  // Iterations of the attempt returned here only. An earlier start that ran into max_iter and
  // was replaced leaves no trace, so cap_hits = 0 means that no returned attempt of an
  // interior cell reached the limit, not that no attempt did.
  res.iters = at.iters;
  res.resid = at.pt.Fnorm / pb.U_tot;
  if (!at.ok) {
    res.rung = -1;
    return res;
  }
  const stage_point &pt = at.pt;
  res.status = res.rung == 0 ? stage_status::ok : stage_status::ok_fallback;
  res.E = pt.E;
  res.pv.rho = pb.D / pt.W;
  res.pv.press = pt.p;
  res.pv.eps = eos.eps_from_rho_press_ye(res.pv.rho, pt.p, seed.Ye);
  res.pv.temperature = eos.temp_from_rho_eps_ye(res.pv.rho, res.pv.eps, seed.Ye);
  res.pv.entropy = eos.kappa_from_rho_eps_ye(res.pv.rho, res.pv.eps, seed.Ye);
  res.pv.vel = pt.v;
  res.pv.w_lor = pt.W;
  res.pv.Bvec = pb.B;
  res.pv.E = pt.E;
  return res;
}

// Hook entry point: densitized stage base, K = h alpha sigma (c5).
template <typename EOS>
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline stage_result
implicit_stage_solve(const metric3 &m, const stage_base &base, CCTK_REAL K,
                     const imp_params &ip, const prim_vars &seed, const EOS &eos) {
  const CCTK_REAL s = m.sqrtg;
  const stage_problem pb{base.D / s,
                         (base.tau + base.D) / s,
                         base.S_lo / s,
                         base.Bcons / s,
                         base.Econs_star / s,
                         K,
                         (eos.gamma - 1) / eos.gamma};
  return stage_solve(m, pb, ip, seed, eos);
}

// (c8) source of the densitized field at a stage with a_imp[m][m] = 0 (the first,
// explicit stage of IMEX42L and ARK436L2SA): -alpha s sigma W r.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline vec<CCTK_REAL, 3>
implicit_rhs_E(const metric3 &m, const vec<CCTK_REAL, 3> &v, CCTK_REAL W,
               CCTK_REAL sigma, const em_state &em) {
  return (-m.alp * m.sqrtg) * conduction_current(m, v, W, sigma, em);
}

// Stage-0 evolved-path charge and GLM outputs (a14-e, e8).
struct stage0_charge_glm_rhs {
  CCTK_REAL Qcons_rhs;
  CCTK_REAL psiE_rhs;
};

// Masked HOFV point-to-cell-average operator A_d at cell index I (e1, e8, e10):
//   A_d(gf)_I = gf(I) + (theta_c / 24) * sum_{j=0}^2 (gf(I+e_j) - 2 gf(I) + gf(I-e_j)).
template <typename T>
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline std::remove_const_t<T>
hofv_cell_avg_Ad(const Loop::GF3D2<T> &gf, const Loop::PointDesc &p,
                 const Arith::vect<int, Loop::dim> &I, bool theta_c) {
  const std::remove_const_t<T> c0 = gf(I);
  if (!theta_c)
    return c0;
  std::remove_const_t<T> lap = 0;
  for (int j = 0; j < 3; ++j)
    lap += gf(I + p.DI[j]) - 2 * c0 + gf(I - p.DI[j]);
  return c0 + lap / 24; // (e1): 1/24
}

template <typename T>
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline std::remove_const_t<T>
hofv_cell_avg_Ad(const Loop::GF3D2<T> &gf, const Loop::PointDesc &p,
                 bool theta_c) {
  return hofv_cell_avg_Ad(gf, p, p.I, theta_c);
}

// Stage-0 evolved-path Qcons_rhs = D^c_i(dEvec_rhs)^i and psi_E_rhs == 0 (a14-e, e8).
// When apply_Ad is true (HOFV on point-value R_E with >= 3 synced ghosts), evaluates
// hofv_cell_avg_Ad at each stencil cell before taking D^c; when apply_Ad is false, applies
// D^c directly to Rx, Ry, Rz. Always returns psiE_rhs = 0.0 bit-for-bit.
template <typename T>
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline stage0_charge_glm_rhs
implicit_rhs_stage0_Q_psiE(const Loop::GF3D2<T> &Rx, const Loop::GF3D2<T> &Ry,
                           const Loop::GF3D2<T> &Rz, const Loop::PointDesc &p,
                           bool use_ho_fv, bool apply_Ad, bool theta_c,
                           const vec<bool, 3> &low_m, const vec<bool, 3> &low_p) {
  const Loop::GF3D2<T> *R[3] = {&Rx, &Ry, &Rz};
  CCTK_REAL Q = 0;
  for (int k = 0; k < 3; ++k) {
    CCTK_REAL u[5] = {0, 0, 0, 0, 0}; // cells I - 2 e_k .. I + 2 e_k
    const int reach = use_ho_fv ? 2 : 1;
    for (int q = 2 - reach; q <= 2 + reach; ++q) {
      const Arith::vect<int, Loop::dim> Iq = p.I + (q - 2) * p.DI[k];
      u[q] = apply_Ad ? hofv_cell_avg_Ad(*R[k], p, Iq, theta_c) : (*R[k])(Iq);
    }
    const CCTK_REAL fm = use_ho_fv ? dc_face_masked(u[0], u[1], u[2], u[3], low_m(k))
                                   : dc_face_2nd(u[1], u[2]);
    const CCTK_REAL fp = use_ho_fv ? dc_face_masked(u[1], u[2], u[3], u[4], low_p(k))
                                   : dc_face_2nd(u[2], u[3]);
    Q += (fp - fm) / p.DX[k];
  }
  return stage0_charge_glm_rhs{Q, +0.0};
}

} // namespace Resistive
} // namespace AsterX

#endif // ASTERX_RESISTIVE_IMPLICIT_HXX

#ifndef ASTERX_RESISTIVE_EM_HXX
#define ASTERX_RESISTIVE_EM_HXX

// Electromagnetic and total stress-energy (equation set (a7), (a10)).

#include "resistive_types.hxx"

namespace AsterX {
namespace Resistive {

struct em_split {
  CCTK_REAL u;
  vec<CCTK_REAL, 3> S_lo;
  smat<CCTK_REAL, 3> M_lo;
};

// Contravariant T^{mu nu} and mixed T^0_i = S_i / alpha (a10), written by
// AsterX_Resistive_TmunuSource to Tmunu_src_pv / Tt_i_pv for AsterX_SourceTerms.
struct tmunu_up_mixed {
  smat<CCTK_REAL, 4> T_up;
  vec<CCTK_REAL, 3> Tt_lo;
};

CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline tmunu_up_mixed
nan_tmunu_up_mixed() {
  return tmunu_up_mixed{smat<CCTK_REAL, 4>::pure(nan_real()), nan_vec3()};
}

// Maxwell U, S_i, M_ij of (a7): U = (E^2 + B^2)/2, S = s E x B,
// M_ij = U gamma_ij - E_i E_j - B_i B_j.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline em_split
em_stress_energy(const metric3 &m, const em_state &em) {
  const vec<CCTK_REAL, 3> El = lower3(m, em.E);
  const vec<CCTK_REAL, 3> Bl = lower3(m, em.B);
  const CCTK_REAL u = 0.5 * (dot3(m, em.E, em.E) + dot3(m, em.B, em.B));
  return em_split{u, cross_lo(m, em.E, em.B),
                  smat<CCTK_REAL, 3>([&](int i, int j) {
                    return u * m.glo(i, j) - El(i) * El(j) - Bl(i) * Bl(j);
                  })};
}

// Comoving b^2 = b_mu b^mu of the stored E and B: b^mu = (W B.v) n^mu + W (B - v x E)^mu,
// so b^2 = W^2 [|B - v x E|^2 - (B.v)^2]. For E = -v x B it is the ideal
// (B^2 + W^2 (B.v)^2) / W^2.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
comoving_b2(const metric3 &m, const CCTK_REAL W, const vec<CCTK_REAL, 3> &v,
            const em_state &em) {
  const vec<CCTK_REAL, 3> b = em.B - cross_up(m, v, em.E);
  const CCTK_REAL Bv = dot3(m, em.B, v);
  return W * W * (dot3(m, b, b) - Bv * Bv);
}

// Covariant T_ij = M_ij, T_0i = -alpha S_i + beta^j M_ij,
// T_00 = alpha^2 U - 2 alpha beta^i S_i + beta^i beta^j M_ij (a10).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline smat<CCTK_REAL, 4>
tmunu_lo_from_split(const metric3 &m, const em_split &sp) {
  const vec<CCTK_REAL, 3> Mb = mat_vec3(sp.M_lo, m.betaup);
  const CCTK_REAL bS = m.betaup(0) * sp.S_lo(0) + m.betaup(1) * sp.S_lo(1) +
                       m.betaup(2) * sp.S_lo(2);
  const CCTK_REAL bMb =
      m.betaup(0) * Mb(0) + m.betaup(1) * Mb(1) + m.betaup(2) * Mb(2);
  return smat<CCTK_REAL, 4>([&](int a, int b) {
    if (a == 0 && b == 0)
      return m.alp * m.alp * sp.u - 2 * m.alp * bS + bMb;
    if (a == 0)
      return -m.alp * sp.S_lo(b - 1) + Mb(b - 1);
    return sp.M_lo(a - 1, b - 1);
  });
}

// Covariant 4D T_{mu nu} of the field, for TmunuBaseX eT*.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline smat<CCTK_REAL, 4>
em_tmunu_lo(const metric3 &m, const em_state &em) {
  return tmunu_lo_from_split(m, em_stress_energy(m, em));
}

// Assemble contravariant T^{mu nu} and mixed T^0_i from 3+1 projections (U, S_i, M_{ij}) (a10).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline tmunu_up_mixed
tmunu_up_mixed_from_split(const metric3 &m, const em_split &sp) {
  const CCTK_REAL a2 = m.alp * m.alp;
  const vec<CCTK_REAL, 3> Su = mat_vec3(m.gup, sp.S_lo);
  // M^{ij} = gamma^{ik} gamma^{jl} M_kl.
  const smat<CCTK_REAL, 3> Mu([&](int i, int j) {
    CCTK_REAL r = 0;
    for (int k = 0; k < 3; ++k)
      for (int l = 0; l < 3; ++l)
        r += m.gup(i, k) * m.gup(j, l) * sp.M_lo(k, l);
    return r;
  });
  const smat<CCTK_REAL, 4> T([&](int a, int b) {
    if (a == 0 && b == 0)
      return sp.u / a2;
    if (a == 0)
      return Su(b - 1) / m.alp - m.betaup(b - 1) * sp.u / a2;
    const int i = a - 1, j = b - 1;
    return Mu(i, j) - (m.betaup(i) * Su(j) + m.betaup(j) * Su(i)) / m.alp +
           m.betaup(i) * m.betaup(j) * sp.u / a2;
  });
  return tmunu_up_mixed{T, sp.S_lo / m.alp};
}

// Maxwell-only contravariant T^{mu nu}_EM and mixed T^0_{EM,i} (a10).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline tmunu_up_mixed
em_tmunu_up_mixed(const metric3 &m, const em_state &em) {
  return tmunu_up_mixed_from_split(m, em_stress_energy(m, em));
}

// Total (fluid + EM) 3+1 projections (a7): U, S_i, M_{ij}.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline em_split
total_stress_energy(const metric3 &m, const prim_vars &pv, const em_state &em) {
  const em_split f = em_stress_energy(m, em);
  const CCTK_REAL HW2 =
      (pv.rho * (1 + pv.eps) + pv.press) * pv.w_lor * pv.w_lor;
  const vec<CCTK_REAL, 3> vl = lower3(m, pv.vel);
  return em_split{HW2 - pv.press + f.u, HW2 * vl + f.S_lo,
                  smat<CCTK_REAL, 3>([&](int i, int j) {
                    return HW2 * vl(i) * vl(j) + pv.press * m.glo(i, j) +
                           f.M_lo(i, j);
                  })};
}

// Total (fluid + EM) contravariant T^{mu nu} and mixed T^0_i (a7, a10).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline tmunu_up_mixed
total_tmunu_up_mixed(const metric3 &m, const prim_vars &pv,
                     const em_state &em) {
  return tmunu_up_mixed_from_split(m, total_stress_energy(m, pv, em));
}

// Total (fluid + EM) covariant 4D T_{mu nu} (a7, a10).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline smat<CCTK_REAL, 4>
total_tmunu_lo(const metric3 &m, const prim_vars &pv, const em_state &em) {
  return tmunu_lo_from_split(m, total_stress_energy(m, pv, em));
}

} // namespace Resistive
} // namespace AsterX

#endif // ASTERX_RESISTIVE_EM_HXX

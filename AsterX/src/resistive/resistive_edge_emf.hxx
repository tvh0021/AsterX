#ifndef ASTERX_RESISTIVE_EDGE_EMF_HXX
#define ASTERX_RESISTIVE_EDGE_EMF_HXX

// General-metric Cheong 2022 eq. 85 upwind-CT edge EMF (equation set (a12)).

#include "resistive_types.hxx"

namespace AsterX {
namespace Resistive {

// Four quarter-state contravariant E^m vectors at an i-edge with cyclic (i, j, k):
// first letter a in {L, R} is the j-side, second letter b in {L, R} is the k-side.
struct edge_E_quarters {
  vec<CCTK_REAL, 3> LL, LR, RL, RR;
};

// One quarter state (a12): Ehat_i^{ab} = alp gamma_{im} E^{m,ab} + beta^j Bk_a - beta^k Bj_b.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
edge_quarter_emf(int i, const metric3 &m, const vec<CCTK_REAL, 3> &E,
                 CCTK_REAL Bk_a, CCTK_REAL Bj_b) {
  const int j = (i + 1) % 3;
  const int k = (i + 2) % 3;
  return m.alp * lower3(m, E)(i) + m.betaup(j) * Bk_a - m.betaup(k) * Bj_b;
}

// General-metric Cheong eq. 85 edge EMF for edge_dir = i in {0, 1, 2}, cyclic (i, j, k):
//   Ehat_i^{ab} = alp * gamma_{im} E^{m,ab} + beta^j Bcons^{k,a} - beta^k Bcons^{j,b},
//   Ehat_i = [a_j+ a_k+ Ehat_i^{LL} + a_j+ a_k- Ehat_i^{LR}
//           + a_j- a_k+ Ehat_i^{RL} + a_j- a_k- Ehat_i^{RR}]
//            / ((a_j+ + a_j-)(a_k+ + a_k-))
//          + d_j (Bk_jR - Bk_jL) - d_k (Bj_kR - Bj_kL),  d_l = a_l+ a_l- / (a_l+ + a_l-).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
cheong_edge_emf(int edge_dir, const metric3 &m_edge,
                const edge_E_quarters &E_q, CCTK_REAL Bk_jL, CCTK_REAL Bk_jR,
                CCTK_REAL Bj_kL, CCTK_REAL Bj_kR, CCTK_REAL aj_p, CCTK_REAL aj_m,
                CCTK_REAL ak_p, CCTK_REAL ak_m) {
  const CCTK_REAL LL = edge_quarter_emf(edge_dir, m_edge, E_q.LL, Bk_jL, Bj_kL);
  const CCTK_REAL LR = edge_quarter_emf(edge_dir, m_edge, E_q.LR, Bk_jL, Bj_kR);
  const CCTK_REAL RL = edge_quarter_emf(edge_dir, m_edge, E_q.RL, Bk_jR, Bj_kL);
  const CCTK_REAL RR = edge_quarter_emf(edge_dir, m_edge, E_q.RR, Bk_jR, Bj_kR);
  const CCTK_REAL sj = aj_p + aj_m;
  const CCTK_REAL sk = ak_p + ak_m;
  const CCTK_REAL avg = (aj_p * ak_p * LL + aj_p * ak_m * LR +
                         aj_m * ak_p * RL + aj_m * ak_m * RR) /
                        (sj * sk);
  const CCTK_REAL dj = aj_p * aj_m / sj;
  const CCTK_REAL dk = ak_p * ak_m / sk;
  return avg + dj * (Bk_jR - Bk_jL) - dk * (Bj_kR - Bj_kL);
}

} // namespace Resistive
} // namespace AsterX

#endif // ASTERX_RESISTIVE_EDGE_EMF_HXX

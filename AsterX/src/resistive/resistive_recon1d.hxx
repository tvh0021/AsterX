#ifndef ASTERX_RESISTIVE_RECON1D_HXX
#define ASTERX_RESISTIVE_RECON1D_HXX

// One-dimensional pure-scalar reconstruction and symmetrized 2D edge reconstruction
// for Cheong eq. 85 (equation set (a12)).

#include <array>

#include <reconstruct.hxx>

#include "resistive_types.hxx"

namespace AsterX {
namespace Resistive {

// Pure-scalar 1D reconstruction on 6-point stencil q = {q_{i-3}, ..., q_{i+2}}
// returning {q_L, q_R} at the interface between q[2] and q[3]. Every method of
// ReconX::reconstruct except eppm, which needs gradient-field arrays and is refused with
// use_ho_fv at startup; it returns NaN here. PPM runs with shock detection and zone
// flattening off, so its pressure and velocity inputs are unused.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline std::array<CCTK_REAL, 2>
reconstruct_1d(const std::array<CCTK_REAL, 6> &q,
               ReconX::reconstruction_t method, CCTK_REAL dx,
               const ReconX::reconstruct_params_t &params) {
  using ReconX::reconstruction_t;
  switch (method) {
  case reconstruction_t::Godunov:
    return {q[2], q[3]};
  case reconstruction_t::minmod:
    return ReconX::minmod_reconstruct(q[1], q[2], q[3], q[4]);
  case reconstruction_t::monocentral:
    return ReconX::monocentral_reconstruct(q[1], q[2], q[3], q[4]);
  case reconstruction_t::ppm: {
    ReconX::reconstruct_params_t pp = params;
    pp.ppm_shock_detection = false;
    pp.ppm_zone_flattening = false;
    const CCTK_REAL z = 0;
    return ReconX::ppm_reconstruct(q[0], q[1], q[2], q[3], q[4], q[5], z, z, z,
                                   z, z, z, z, z, z, z, false, pp);
  }
  case reconstruction_t::wenoz:
    return ReconX::wenoz_reconstruct(q[0], q[1], q[2], q[3], q[4], q[5],
                                     params.weno_eps);
  case reconstruction_t::wenozp:
    return ReconX::wenozp_reconstruct(q[0], q[1], q[2], q[3], q[4], q[5], dx,
                                      params.weno_eps, params.weno_mp);
  case reconstruction_t::mp5:
    return ReconX::mp5_reconstruct(q[0], q[1], q[2], q[3], q[4], q[5],
                                   params.mp5_alpha);
  default:
    return {nan_real(), nan_real()};
  }
}

// Symmetrized 2D edge reconstruction on a 6x6 stencil s[pj][qk] (edge between 2 and 3
// along both transverse directions j and k). Returns {LL, LR, RL, RR} (first letter the
// j side, second the k side) = 0.5 * (sweep_{j->k} + sweep_{k->j}) (a12).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline std::array<CCTK_REAL, 4>
reconstruct_edge_2d_sym(const std::array<std::array<CCTK_REAL, 6>, 6> &s,
                        ReconX::reconstruction_t method, CCTK_REAL dx_j,
                        CCTK_REAL dx_k,
                        const ReconX::reconstruct_params_t &params) {
  // jL[c], jR[c]: reconstruction along j of the k-column c. kL[c], kR[c]: along k of the
  // j-row c.
  std::array<CCTK_REAL, 6> jL, jR, kL, kR;
  for (int c = 0; c < 6; ++c) {
    const std::array<CCTK_REAL, 6> col{s[0][c], s[1][c], s[2][c],
                                       s[3][c], s[4][c], s[5][c]};
    const std::array<CCTK_REAL, 2> rj = reconstruct_1d(col, method, dx_j, params);
    jL[c] = rj[0];
    jR[c] = rj[1];
    const std::array<CCTK_REAL, 2> rk = reconstruct_1d(s[c], method, dx_k, params);
    kL[c] = rk[0];
    kR[c] = rk[1];
  }
  // Sweep j then k, and sweep k then j.
  const std::array<CCTK_REAL, 2> jk_L = reconstruct_1d(jL, method, dx_k, params);
  const std::array<CCTK_REAL, 2> jk_R = reconstruct_1d(jR, method, dx_k, params);
  const std::array<CCTK_REAL, 2> kj_L = reconstruct_1d(kL, method, dx_j, params);
  const std::array<CCTK_REAL, 2> kj_R = reconstruct_1d(kR, method, dx_j, params);
  return {(jk_L[0] + kj_L[0]) / 2, (jk_L[1] + kj_R[0]) / 2,
          (jk_R[0] + kj_L[1]) / 2, (jk_R[1] + kj_R[1]) / 2};
}

// Second-order pure-scalar 1D reconstruction on the 4-point stencil q = {q_{i-2}, ..., q_{i+1}}
// returning {q_L, q_R} at the interface between q[1] and q[2]. Only Godunov, minmod and
// monocentral, the methods that read at most two cells on each side; NaN for any other
// method (RESISTIVE-REFUSE-UPWIND-CT-2ND-RECON refuses them).
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline std::array<CCTK_REAL, 2>
reconstruct_1d_2nd(const std::array<CCTK_REAL, 4> &q, ReconX::reconstruction_t method) {
  using ReconX::reconstruction_t;
  switch (method) {
  case reconstruction_t::Godunov:
    return {q[1], q[2]};
  case reconstruction_t::minmod:
    return ReconX::minmod_reconstruct(q[0], q[1], q[2], q[3]);
  case reconstruction_t::monocentral:
    return ReconX::monocentral_reconstruct(q[0], q[1], q[2], q[3]);
  default:
    return {nan_real(), nan_real()};
  }
}

// reconstruct_edge_2d_sym for the methods of reconstruct_1d_2nd, on the 4x4 stencil s[pj][qk]
// (edge between 1 and 2 along j and k). Those methods read only s[1..4][1..4] of the 6x6
// stencil, and this is the same arithmetic on that block, so the two agree bit for bit.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline std::array<CCTK_REAL, 4>
reconstruct_edge_2d_sym_2nd(const std::array<std::array<CCTK_REAL, 4>, 4> &s,
                            ReconX::reconstruction_t method) {
  std::array<CCTK_REAL, 4> jL, jR, kL, kR;
  for (int c = 0; c < 4; ++c) {
    const std::array<CCTK_REAL, 4> col{s[0][c], s[1][c], s[2][c], s[3][c]};
    const std::array<CCTK_REAL, 2> rj = reconstruct_1d_2nd(col, method);
    jL[c] = rj[0];
    jR[c] = rj[1];
    const std::array<CCTK_REAL, 2> rk = reconstruct_1d_2nd(s[c], method);
    kL[c] = rk[0];
    kR[c] = rk[1];
  }
  const std::array<CCTK_REAL, 2> jk_L = reconstruct_1d_2nd(jL, method);
  const std::array<CCTK_REAL, 2> jk_R = reconstruct_1d_2nd(jR, method);
  const std::array<CCTK_REAL, 2> kj_L = reconstruct_1d_2nd(kL, method);
  const std::array<CCTK_REAL, 2> kj_R = reconstruct_1d_2nd(kR, method);
  return {(jk_L[0] + kj_L[0]) / 2, (jk_L[1] + kj_R[0]) / 2,
          (jk_R[0] + kj_L[1]) / 2, (jk_R[1] + kj_R[1]) / 2};
}

} // namespace Resistive
} // namespace AsterX

#endif // ASTERX_RESISTIVE_RECON1D_HXX

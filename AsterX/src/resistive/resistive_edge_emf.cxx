// HOFV upwind-CT edge EMF (Cheong 2022 eq. 85; equation set (a12)).
// Overwrites the interior Ex, Ey, Ez that the shared AsterX_CalcAuxTermsForAvecPsiRHS left
// on its flux-CT path. E^m is reconstructed to each edge with the symmetrized 2D sweep, the
// staggered B with the ideal 1D reconstruction, and the metric is edge-interpolated.
// AsterX_Resistive_CalcEdgeEMF2nd (second order, opt-in) applies the same EMF on every
// interior edge with the second-order 4x4 edge reconstruction.

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <loop_device.hxx>

#include "aster_interp.hxx"
#include "reconstruct.hxx"
#include "../fluxes.hxx"
#include "resistive_edge_emf.hxx"
#include "resistive_recon1d.hxx"

namespace AsterX {
using namespace Loop;
using namespace Arith;
using namespace Resistive;
using AsterUtils::calc_avg_v2e;
using ReconX::reconstruct;
using ReconX::reconstruct_params_t;
using ReconX::reconstruction_t;

namespace {

reconstruction_t recon_of(const char *name) {
  const char *names[] = {"Godunov", "minmod", "monocentral", "ppm",
                         "eppm",    "wenoz",  "wenozp",      "mp5"};
  for (int r = 0; r < 8; ++r)
    if (CCTK_Equals(name, names[r]))
      return reconstruction_t(r);
  CCTK_VERROR("Unknown reconstruction method \"%s\"", name);
}

template <int i>
void edge_emf(CCTK_ARGUMENTS, const reconstruction_t rec_HO, const reconstruction_t rec_LO,
              const reconstruct_params_t rp) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_CalcEdgeEMF;
  DECLARE_CCTK_PARAMETERS;
  constexpr int j = (i + 1) % 3, k = (i + 2) % 3;
  const int mio = metric_interp_order; // gpu4 E2 (S5)
  const vec<GF3D2<const CCTK_REAL>, 3> gf_Ev{Evecx, Evecy, Evecz};
  const vec<GF3D2<const CCTK_REAL>, 3> gf_vel{velx, vely, velz};
  const vec<GF3D2<const CCTK_REAL>, 3> dB_stag{dBx_stag, dBy_stag, dBz_stag};
  const vec<GF3D2<const CCTK_REAL>, 3> ap_face{amax_xface, amax_yface, amax_zface};
  const vec<GF3D2<const CCTK_REAL>, 3> am_face{amin_xface, amin_yface, amin_zface};
  const vec<GF3D2<const CCTK_REAL>, 3> gf_beta{betax, betay, betaz};
  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const vec<GF3D2<CCTK_REAL>, 3> gf_E{Ex, Ey, Ez};
  const bool fallback = shock_recon_fallback;

  grid.loop_all_device<i == 0, i == 1, i == 2>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE { gf_E(i)(p.I) = 0; });
  grid.loop_mix_device<i == 0, i == 1, i == 2>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const auto Ij = p.I - p.DI[j], Ik = p.I - p.DI[k];
        const bool lo = fallback && (LOflag(p.I) > 0 || LOflag(Ij) > 0 ||
                                     LOflag(Ik) > 0 || LOflag(Ij - p.DI[k]) > 0);
        const reconstruction_t rec = lo ? rec_LO : rec_HO;
        // Quarter states {LL, LR, RL, RR} of each E^m; s[a][b] = cell (a-3) along j,
        // (b-3) along k.
        std::array<std::array<CCTK_REAL, 4>, 3> Eq;
        for (int m = 0; m < 3; ++m) {
          std::array<std::array<CCTK_REAL, 6>, 6> s;
          for (int a = 0; a < 6; ++a)
            for (int b = 0; b < 6; ++b)
              s[a][b] = gf_Ev(m)(p.I + (a - 3) * p.DI[j] + (b - 3) * p.DI[k]);
          Eq[m] = reconstruct_edge_2d_sym(s, rec, p.DX[j], p.DX[k], rp);
        }
        const auto quarter = [&](int q) { return vec<CCTK_REAL, 3>{Eq[0][q], Eq[1][q], Eq[2][q]}; };
        const edge_E_quarters E_q{quarter(0), quarter(1), quarter(2), quarter(3)};
        const auto Bj_k = reconstruct(dB_stag(j), p, rec, k, false, false, press,
                                      gf_vel(k), rp);
        const auto Bk_j = reconstruct(dB_stag(k), p, rec, j, false, false, press,
                                      gf_vel(j), rp);
        const auto a_k = uct_edge_speed_envelope(ap_face(k)(p.I), am_face(k)(p.I),
                                                 ap_face(k)(Ij), am_face(k)(Ij));
        const auto a_j = uct_edge_speed_envelope(ap_face(j)(p.I), am_face(j)(p.I),
                                                 ap_face(j)(Ik), am_face(j)(Ik));
        metric3 m;
        if (mio == 4) {
          // S5 (gpu4 E2): 4-point interpolation along the edge (2nd order in the
          // outermost ghost layer).
          const auto me = AsterUtils::calc_interp4_metric_v2e<i>(alp, gf_beta, gf_g, p);
          m.alp = me.alp;
          m.betaup = me.beta;
          m.glo = me.g;
        } else {
          m.alp = calc_avg_v2e<i>(alp, p);
          m.betaup = vec<CCTK_REAL, 3>([&](int c) { return calc_avg_v2e<i>(gf_beta(c), p); });
          m.glo = smat<CCTK_REAL, 3>([&](int c, int d) { return calc_avg_v2e<i>(gf_g(c, d), p); });
        }
        gf_E(i)(p.I) = cheong_edge_emf(i, m, E_q, Bk_j[0], Bk_j[1], Bj_k[0], Bj_k[1],
                                       a_j(0), a_j(1), a_k(0), a_k(1));
      });
}

// Second order (Godunov, minmod, monocentral): the Cheong eq. 85 EMF on every interior i-edge,
// the index set of the flux-CT loop of AsterX_CalcAuxTermsForAvecPsiRHS, so that no face
// mixes flux-CT and upwind-CT edges. E^m comes from reconstruct_edge_2d_sym_2nd on the 4x4
// block of cells p.I - 2 .. p.I + 1 along j and k, the staggered B from the 1D reconstruction
// of the ideal upwind CT (cells p.I - 2 .. p.I + 1), and the speeds from the envelope of the
// two faces of each direction, as in edge_emf<i>. With 2 or more ghost zones every read is
// inside the component.
template <int i>
void edge_emf_2nd(CCTK_ARGUMENTS, const reconstruction_t rec, const reconstruct_params_t rp) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_CalcEdgeEMF2nd;
  DECLARE_CCTK_PARAMETERS;
  constexpr int j = (i + 1) % 3, k = (i + 2) % 3;
  const vec<GF3D2<const CCTK_REAL>, 3> gf_Ev{Evecx, Evecy, Evecz};
  const vec<GF3D2<const CCTK_REAL>, 3> gf_vel{velx, vely, velz};
  const vec<GF3D2<const CCTK_REAL>, 3> dB_stag{dBx_stag, dBy_stag, dBz_stag};
  const vec<GF3D2<const CCTK_REAL>, 3> ap_face{amax_xface, amax_yface, amax_zface};
  const vec<GF3D2<const CCTK_REAL>, 3> am_face{amin_xface, amin_yface, amin_zface};
  const vec<GF3D2<const CCTK_REAL>, 3> gf_beta{betax, betay, betaz};
  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const vec<GF3D2<CCTK_REAL>, 3> gf_E{Ex, Ey, Ez};

  grid.loop_int_device<i == 0, i == 1, i == 2>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const auto Ij = p.I - p.DI[j], Ik = p.I - p.DI[k];
        const auto a_k = uct_edge_speed_envelope(ap_face(k)(p.I), am_face(k)(p.I),
                                                 ap_face(k)(Ij), am_face(k)(Ij));
        const auto a_j = uct_edge_speed_envelope(ap_face(j)(p.I), am_face(j)(p.I),
                                                 ap_face(j)(Ik), am_face(j)(Ik));
        // The light-cone fan never collapses (a+ + a- >= 2 alp sqrt(gamma^kk)); keep flux-CT
        // rather than divide by zero if a face was left unset.
        if (!(a_j(0) + a_j(1) > 0 && a_k(0) + a_k(1) > 0))
          return;
        // Quarter states {LL, LR, RL, RR} of each E^m; s[a][b] = cell (a-2) along j,
        // (b-2) along k.
        std::array<std::array<CCTK_REAL, 4>, 3> Eq;
        for (int m = 0; m < 3; ++m) {
          std::array<std::array<CCTK_REAL, 4>, 4> s;
          for (int a = 0; a < 4; ++a)
            for (int b = 0; b < 4; ++b)
              s[a][b] = gf_Ev(m)(p.I + (a - 2) * p.DI[j] + (b - 2) * p.DI[k]);
          Eq[m] = reconstruct_edge_2d_sym_2nd(s, rec);
        }
        const auto quarter = [&](int q) { return vec<CCTK_REAL, 3>{Eq[0][q], Eq[1][q], Eq[2][q]}; };
        const edge_E_quarters E_q{quarter(0), quarter(1), quarter(2), quarter(3)};
        const auto Bj_k = reconstruct(dB_stag(j), p, rec, k, false, false, press,
                                      gf_vel(k), rp);
        const auto Bk_j = reconstruct(dB_stag(k), p, rec, j, false, false, press,
                                      gf_vel(j), rp);
        metric3 m;
        m.alp = calc_avg_v2e<i>(alp, p);
        m.betaup = vec<CCTK_REAL, 3>([&](int c) { return calc_avg_v2e<i>(gf_beta(c), p); });
        m.glo = smat<CCTK_REAL, 3>([&](int c, int d) { return calc_avg_v2e<i>(gf_g(c, d), p); });
        gf_E(i)(p.I) = cheong_edge_emf(i, m, E_q, Bk_j[0], Bk_j[1], Bj_k[0], Bj_k[1],
                                       a_j(0), a_j(1), a_k(0), a_k(1));
      });
}

} // namespace

extern "C" void AsterX_Resistive_CalcEdgeEMF2nd(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_CalcEdgeEMF2nd;
  DECLARE_CCTK_PARAMETERS;
  const reconstruct_params_t rp{
      bool(ppm_shock_detection), bool(ppm_zone_flattening), poly_k, poly_gamma, ppm_eta1,
      ppm_eta2, ppm_eps, ppm_eps_shock, ppm_small, ppm_omega1, ppm_omega2, enhanced_ppm_C2,
      weno_eps, bool(weno_mp), mp5_alpha};
  const reconstruction_t rec = recon_of(reconstruction_method);
  // reconstruction_method is steerable; AsterX_CheckResistiveRuntimeParams refuses the
  // methods that reach three cells (RESISTIVE-REFUSE-UPWIND-CT-2ND-RECON) before this runs.
  if (rec != reconstruction_t::Godunov && rec != reconstruction_t::minmod &&
      rec != reconstruction_t::monocentral)
    CCTK_VERROR("RESISTIVE-REFUSE-UPWIND-CT-2ND-RECON: reconstruction_method = \"%s\"",
                reconstruction_method);
  edge_emf_2nd<0>(CCTK_PASS_CTOC, rec, rp);
  edge_emf_2nd<1>(CCTK_PASS_CTOC, rec, rp);
  edge_emf_2nd<2>(CCTK_PASS_CTOC, rec, rp);
}

extern "C" void AsterX_Resistive_CalcEdgeEMF(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_CalcEdgeEMF;
  DECLARE_CCTK_PARAMETERS;
  const reconstruct_params_t rp{
      bool(ppm_shock_detection), bool(ppm_zone_flattening), poly_k, poly_gamma, ppm_eta1,
      ppm_eta2, ppm_eps, ppm_eps_shock, ppm_small, ppm_omega1, ppm_omega2, enhanced_ppm_C2,
      weno_eps, bool(weno_mp), mp5_alpha};
  const reconstruction_t rec_HO = recon_of(reconstruction_method);
  const reconstruction_t rec_LO = recon_of(loworder_method);
  edge_emf<0>(CCTK_PASS_CTOC, rec_HO, rec_LO, rp);
  edge_emf<1>(CCTK_PASS_CTOC, rec_HO, rec_LO, rp);
  edge_emf<2>(CCTK_PASS_CTOC, rec_HO, rec_LO, rp);
}

} // namespace AsterX

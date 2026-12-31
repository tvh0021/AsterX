#include "calcflux.hxx"
#include "resistive/resistive_rhs.hxx"

#define ASTERX_CALCFLUX_EXTERN(GAS)                                            \
  extern ASTERX_CALCFLUX(0, GAS);                                              \
  extern ASTERX_CALCFLUX(1, GAS);                                              \
  extern ASTERX_CALCFLUX(2, GAS)
ASTERX_CALCFLUX_EXTERN(eos_3p_idealgas);
ASTERX_CALCFLUX_EXTERN(eos_3p_hybrid<EOSX::eos_1p_polytropic>);
ASTERX_CALCFLUX_EXTERN(eos_3p_tabulated3d);

namespace AsterX {

enum class eos_3param { IdealGas, Hybrid, Tabulated };

// Any face can fall back to the low-order method, so the grid needs the ghost zones of both
// methods; ideal runs check only the first, as before resistive mode. The face-flux correction of
// hydro_correction_order, which use_ho_fv does not use, reads the point fluxes of (order - 2) / 2
// more faces on each side.
void check_ghost_zones(const cGH *const cctkGH) {
  DECLARE_CCTK_PARAMETERS;
  for (const char *const method :
       {reconstruction_method, use_resistive ? loworder_method : reconstruction_method}) {
    const int need = Resistive::half_width(Resistive::recon_method(method)) +
                     (use_ho_fv ? 0 : (hydro_correction_order - 2) / 2);
    for (int d = 0; d < dim; ++d)
      if (cctkGH->cctk_nghostzones[d] < need)
        CCTK_VERROR("AsterX: ReconX method \"%s\" with hydro_correction_order = %d needs %d ghost "
                    "zones in direction %d, but the grid has %d. Increase CarpetX::ghost_size, "
                    "lower hydro_correction_order or choose a method that needs fewer.",
                    method, int(hydro_correction_order), need, d, cctkGH->cctk_nghostzones[d]);
  }
}

extern "C" void AsterX_Fluxes(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS_AsterX_Fluxes;
  DECLARE_CCTK_PARAMETERS;
  check_ghost_zones(cctkGH);

  eos_3param eos_3p_type;

  if (CCTK_EQUALS(evolution_eos, "IdealGas")) {
    eos_3p_type = eos_3param::IdealGas;
  } else if (CCTK_EQUALS(evolution_eos, "Hybrid")) {
    eos_3p_type = eos_3param::Hybrid;
  } else if (CCTK_EQUALS(evolution_eos, "Tabulated3d")) {
    eos_3p_type = eos_3param::Tabulated;
  } else {
    CCTK_ERROR("Unknown value for parameter \"evolution_eos\"");
  }

  rec_var_t rec_var;
  if (CCTK_EQUALS(recon_type, "v_vec")) {
    rec_var = rec_var_t::v_vec;
  } else if (CCTK_EQUALS(recon_type, "z_vec")) {
    rec_var = rec_var_t::z_vec;
  } else if (CCTK_EQUALS(recon_type, "s_vec")) {
    rec_var = rec_var_t::s_vec;
  } else {
    CCTK_ERROR("Unknown value for parameter \"recon_type\"");
  }

  // Primary reconstruction method
  reconstruction_t reconstruction;
  if (CCTK_EQUALS(reconstruction_method, "Godunov"))
    reconstruction = reconstruction_t::Godunov;
  else if (CCTK_EQUALS(reconstruction_method, "minmod"))
    reconstruction = reconstruction_t::minmod;
  else if (CCTK_EQUALS(reconstruction_method, "monocentral"))
    reconstruction = reconstruction_t::monocentral;
  else if (CCTK_EQUALS(reconstruction_method, "ppm"))
    reconstruction = reconstruction_t::ppm;
  else if (CCTK_EQUALS(reconstruction_method, "eppm"))
    reconstruction = reconstruction_t::eppm;
  else if (CCTK_EQUALS(reconstruction_method, "wenoz"))
    reconstruction = reconstruction_t::wenoz;
  else if (CCTK_EQUALS(reconstruction_method, "wenozp"))
    reconstruction = reconstruction_t::wenozp;
  else if (CCTK_EQUALS(reconstruction_method, "mp5"))
    reconstruction = reconstruction_t::mp5;
  else
    CCTK_ERROR("Unknown value for parameter \"reconstruction_method\"");

  // Lower-order fallback for negative values
  reconstruction_t reconstruction_LO;
  if (CCTK_EQUALS(loworder_method, "Godunov"))
    reconstruction_LO = reconstruction_t::Godunov;
  else if (CCTK_EQUALS(loworder_method, "minmod"))
    reconstruction_LO = reconstruction_t::minmod;
  else if (CCTK_EQUALS(loworder_method, "monocentral"))
    reconstruction_LO = reconstruction_t::monocentral;
  else if (CCTK_EQUALS(loworder_method, "ppm"))
    reconstruction_LO = reconstruction_t::ppm;
  else
    CCTK_ERROR("Unknown value for parameter \"loworder_method\"");

  // reconstruction parameters struct
  reconstruct_params_t reconstruct_params;

  // ppm parameters
  reconstruct_params.ppm_shock_detection = ppm_shock_detection;
  reconstruct_params.ppm_zone_flattening = ppm_zone_flattening;
  reconstruct_params.poly_k = poly_k;
  reconstruct_params.poly_gamma = poly_gamma;
  reconstruct_params.ppm_eta1 = ppm_eta1;
  reconstruct_params.ppm_eta2 = ppm_eta2;
  reconstruct_params.ppm_eps = ppm_eps;
  reconstruct_params.ppm_eps_shock = ppm_eps_shock;
  reconstruct_params.ppm_small = ppm_small;
  reconstruct_params.ppm_omega1 = ppm_omega1;
  reconstruct_params.ppm_omega2 = ppm_omega2;
  reconstruct_params.enhanced_ppm_C2 = enhanced_ppm_C2;
  // wenoz parameters
  reconstruct_params.weno_eps = weno_eps;
  reconstruct_params.weno_mp = weno_mp;
  // mp5 parameters
  reconstruct_params.mp5_alpha = mp5_alpha;

  flux_t fluxtype;
  if (CCTK_EQUALS(flux_type, "LxF")) {
    fluxtype = flux_t::LxF;
  } else if (CCTK_EQUALS(flux_type, "HLLE")) {
    fluxtype = flux_t::HLLE;
  } else {
    CCTK_ERROR("Unknown value for parameter \"flux_type\"");
  }

  switch (eos_3p_type) {
  case eos_3param::IdealGas: {
    // Get local eos object
    auto eos_3p_ig = global_eos_3p_ig;

    CalcFlux<0>(cctkGH, eos_3p_ig, rec_var, reconstruction, reconstruction_LO,
                reconstruct_params, fluxtype);
    CalcFlux<1>(cctkGH, eos_3p_ig, rec_var, reconstruction, reconstruction_LO,
                reconstruct_params, fluxtype);
    CalcFlux<2>(cctkGH, eos_3p_ig, rec_var, reconstruction, reconstruction_LO,
                reconstruct_params, fluxtype);
    break;
  }
  case eos_3param::Hybrid: {
    // Note: the nested if conditions below could be inefficient.
    // This needs to be tested, and restructured, if required.
    if (global_eos_3p_hyb_pwpoly) {
      auto eos_3p_hyb = global_eos_3p_hyb_pwpoly;

      CalcFlux<0>(cctkGH, eos_3p_hyb, rec_var, reconstruction,
                  reconstruction_LO, reconstruct_params, fluxtype);
      CalcFlux<1>(cctkGH, eos_3p_hyb, rec_var, reconstruction,
                  reconstruction_LO, reconstruct_params, fluxtype);
      CalcFlux<2>(cctkGH, eos_3p_hyb, rec_var, reconstruction,
                  reconstruction_LO, reconstruct_params, fluxtype);

    } else if (global_eos_3p_hyb_poly) {
      auto eos_3p_hyb = global_eos_3p_hyb_poly;

      CalcFlux<0>(cctkGH, eos_3p_hyb, rec_var, reconstruction,
                  reconstruction_LO, reconstruct_params, fluxtype);
      CalcFlux<1>(cctkGH, eos_3p_hyb, rec_var, reconstruction,
                  reconstruction_LO, reconstruct_params, fluxtype);
      CalcFlux<2>(cctkGH, eos_3p_hyb, rec_var, reconstruction,
                  reconstruction_LO, reconstruct_params, fluxtype);

    } else {
      CCTK_ERROR(
          "Hybrid EOS selected but no hybrid EOS object was initialized");
    }

    break;
  }
  case eos_3param::Tabulated: {
    // Get local eos object
    auto eos_3p_tab3d = global_eos_3p_tab3d;

    CalcFlux<0>(cctkGH, eos_3p_tab3d, rec_var, reconstruction,
                reconstruction_LO, reconstruct_params, fluxtype);
    CalcFlux<1>(cctkGH, eos_3p_tab3d, rec_var, reconstruction,
                reconstruction_LO, reconstruct_params, fluxtype);
    CalcFlux<2>(cctkGH, eos_3p_tab3d, rec_var, reconstruction,
                reconstruction_LO, reconstruct_params, fluxtype);
    break;
  }
  default:
    assert(0);
  }
}

template <int i, bool use_uct_flag>
void CalcE_impl(CCTK_ARGUMENTS, const reconstruction_t reconstruction,
                const reconstruct_params_t reconstruct_params) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_CalcAuxTermsForAvecPsiRHS;
  DECLARE_CCTK_PARAMETERS;

  // the other two directions
  constexpr int j = (i == 0) ? 1 : ((i == 1) ? 2 : 0);
  constexpr int k = (i == 0) ? 2 : ((i == 1) ? 0 : 1);

  // flux-CT
  const vec<vec<GF3D2<const CCTK_REAL>, dim>, dim> gf_fBs{
      {fxBx, fyBx, fzBx}, {fxBy, fyBy, fzBy}, {fxBz, fyBz, fzBz}};

  // upwind-CT
  const vec<GF3D2<const CCTK_REAL>, dim> gf_vels{velx, vely, velz};
  const vec<GF3D2<const CCTK_REAL>, dim> dB_stag{dBx_stag, dBy_stag, dBz_stag};
  const vec<GF3D2<const CCTK_REAL>, dim> ap_face{amax_xface, amax_yface,
                                                 amax_zface};
  const vec<GF3D2<const CCTK_REAL>, dim> am_face{amin_xface, amin_yface,
                                                 amin_zface};
  const vec<vec<GF3D2<const CCTK_REAL>, 2>, dim> vbars{
      {vbar_x_yface, vbar_x_zface},
      {vbar_y_zface, vbar_y_xface},
      {vbar_z_xface, vbar_z_yface}};
  // mapping from 3d to 2d, since we don't need iface
  constexpr int jface = 1;
  constexpr int kface = 0;

  const vec<GF3D2<CCTK_REAL>, dim> gf_E{Ex, Ey, Ez};

  // edge centered loop
  if constexpr (use_uct_flag) { // upwind-CT
    if (use_ho_fv && use_subcycling) {
      // Under subcycling, AsterX_SyncE uses same-level ghost exchange only
      // (preserving UCT's stage-local longitudinal refinement ghosts instead
      // of prolongating stale parent E). Zero unused transverse ghosts first
      // so CarpetX poison checks never see NaN in transverse coarse-fine halos
      // that laplace_1d<i> never reads.
      grid.loop_all_device<i == 0, i == 1, i == 2>(
          grid.nghostzones,
          [=] CCTK_DEVICE(const PointDesc &p)
              CCTK_ATTRIBUTE_ALWAYS_INLINE { gf_E(i)(p.I) = 0.0; });
    }
    grid.loop_mix_device<i == 0, i == 1, i == 2>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          // reconstruct in k-dir
          const vec<CCTK_REAL, 2> dBstag_jface_krc{
              reconstruct(dB_stag(j), p, reconstruction, k, false, false, press,
                          gf_vels(k), reconstruct_params)};
          const vec<CCTK_REAL, 2> vbar_k_jface_krc{
              reconstruct(vbars(k)(jface), p, reconstruction, k, false, false,
                          press, gf_vels(k), reconstruct_params)};
          // reconstruct in j-dir
          const vec<CCTK_REAL, 2> dBstag_kface_jrc{
              reconstruct(dB_stag(k), p, reconstruction, j, false, false, press,
                          gf_vels(j), reconstruct_params)};
          const vec<CCTK_REAL, 2> vbar_j_kface_jrc{
              reconstruct(vbars(j)(kface), p, reconstruction, j, false, false,
                          press, gf_vels(j), reconstruct_params)};

          const CCTK_REAL BjL = dBstag_jface_krc(0);
          const CCTK_REAL BjR = dBstag_jface_krc(1);
          const CCTK_REAL vkL = vbar_k_jface_krc(0);
          const CCTK_REAL vkR = vbar_k_jface_krc(1);

          const CCTK_REAL BkL = dBstag_kface_jrc(0);
          const CCTK_REAL BkR = dBstag_kface_jrc(1);
          const CCTK_REAL vjL = vbar_j_kface_jrc(0);
          const CCTK_REAL vjR = vbar_j_kface_jrc(1);

          // Each edge is shared by two k-faces separated in the j direction
          // and two j-faces separated in the k direction. Use the fastest
          // one-sided signal speed from both adjacent faces in each HLL solve.
          const auto a_k = uct_edge_speed_envelope(
              ap_face(k)(p.I), am_face(k)(p.I),
              ap_face(k)(p.I - p.DI[j]), am_face(k)(p.I - p.DI[j]));
          const auto a_j = uct_edge_speed_envelope(
              ap_face(j)(p.I), am_face(j)(p.I),
              ap_face(j)(p.I - p.DI[k]), am_face(j)(p.I - p.DI[k]));

          gf_E(i)(p.I) =
              hll_upwind(BjL, BjR, vkL * BjL, vkR * BjR, a_k(0), a_k(1)) -
              hll_upwind(BkL, BkR, vjL * BkL, vjR * BkR, a_j(0), a_j(1));
        });
  } else { // flux-CT
    grid.loop_int_device<i == 0, i == 1, i == 2>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const CCTK_REAL Fjk = gf_fBs(j)(k)(p.I);
          const CCTK_REAL Fjk_m = gf_fBs(j)(k)(p.I - p.DI[j]);
          const CCTK_REAL Fkj = gf_fBs(k)(j)(p.I);
          const CCTK_REAL Fkj_m = gf_fBs(k)(j)(p.I - p.DI[k]);
          gf_E(i)(p.I) = CCTK_REAL(0.25) * ((Fjk + Fjk_m) - (Fkj + Fkj_m));
        });
  }
}

template <int i>
void CalcE(CCTK_ARGUMENTS, const bool use_uct,
           const reconstruction_t reconstruction,
           const reconstruct_params_t reconstruct_params) {
  if (use_uct) {
    CalcE_impl<i, true>(CCTK_PASS_CTOC, reconstruction, reconstruct_params);
  } else {
    CalcE_impl<i, false>(CCTK_PASS_CTOC, reconstruction, reconstruct_params);
  }
}

template <int i> void CalcFstag(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_CalcAuxTermsForAvecPsiRHS;
  DECLARE_CCTK_PARAMETERS;

  // the other two directions
  constexpr int j = (i == 0) ? 1 : ((i == 1) ? 2 : 0);
  constexpr int k = (i == 0) ? 2 : ((i == 1) ? 0 : 1);

  const vec<GF3D2<CCTK_REAL>, dim> gf_Fstag{Fx_stag, Fy_stag, Fz_stag};
  const vec<GF3D2<const CCTK_REAL>, dim> gf_Avecs{Avec_x, Avec_y, Avec_z};
  const smat<GF3D2<const CCTK_REAL>, dim> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};

  // initialize to zero: loop_mix below skips the transverse ghost edges
  grid.loop_all_device<i == 0, i == 1, i == 2>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p)
          CCTK_ATTRIBUTE_ALWAYS_INLINE { gf_Fstag(i)(p.I) = 0; });

  grid.loop_mix_device<i == 0, i == 1, i == 2>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const CCTK_REAL alp_e = calc_avg_v2e<i>(alp, p);
        const smat<CCTK_REAL, 3> g_e([&](int m, int n) ARITH_INLINE {
          return calc_avg_v2e<i>(gf_g(m, n), p);
        });
        const CCTK_REAL detg_e = calc_det(g_e);
        const CCTK_REAL sqrtg_e = sqrt(detg_e);
        const smat<CCTK_REAL, 3> ug_e = calc_inv(g_e, detg_e);

        vec<CCTK_REAL, 3> A_e;
        A_e(i) = gf_Avecs(i)(p.I);
        A_e(j) = calc_avg_e2e<i, j>(gf_Avecs(j), p);
        A_e(k) = calc_avg_e2e<i, k>(gf_Avecs(k), p);

        const vec<CCTK_REAL, 3> Aup_e = calc_contraction(ug_e, A_e);

        gf_Fstag(i)(p.I) = alp_e * sqrtg_e * Aup_e(i);
      });
}

extern "C" void AsterX_CalcAuxTermsForAvecPsiRHS(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_CalcAuxTermsForAvecPsiRHS;
  DECLARE_CCTK_PARAMETERS;

  reconstruction_t reconstruction;
  if (CCTK_EQUALS(reconstruction_method, "Godunov"))
    reconstruction = reconstruction_t::Godunov;
  else if (CCTK_EQUALS(reconstruction_method, "minmod"))
    reconstruction = reconstruction_t::minmod;
  else if (CCTK_EQUALS(reconstruction_method, "monocentral"))
    reconstruction = reconstruction_t::monocentral;
  else if (CCTK_EQUALS(reconstruction_method, "ppm"))
    reconstruction = reconstruction_t::ppm;
  else if (CCTK_EQUALS(reconstruction_method, "eppm"))
    reconstruction = reconstruction_t::eppm;
  else if (CCTK_EQUALS(reconstruction_method, "wenoz"))
    reconstruction = reconstruction_t::wenoz;
  else if (CCTK_EQUALS(reconstruction_method, "wenozp"))
    reconstruction = reconstruction_t::wenozp;
  else if (CCTK_EQUALS(reconstruction_method, "mp5"))
    reconstruction = reconstruction_t::mp5;
  else
    CCTK_ERROR("Unknown value for parameter \"reconstruction_method\"");

  // reconstruction parameters struct
  reconstruct_params_t reconstruct_params;

  // ppm parameters
  reconstruct_params.ppm_shock_detection = ppm_shock_detection;
  reconstruct_params.ppm_zone_flattening = ppm_zone_flattening;
  reconstruct_params.poly_k = poly_k;
  reconstruct_params.poly_gamma = poly_gamma;
  reconstruct_params.ppm_eta1 = ppm_eta1;
  reconstruct_params.ppm_eta2 = ppm_eta2;
  reconstruct_params.ppm_eps = ppm_eps;
  reconstruct_params.ppm_eps_shock = ppm_eps_shock;
  reconstruct_params.ppm_small = ppm_small;
  reconstruct_params.ppm_omega1 = ppm_omega1;
  reconstruct_params.ppm_omega2 = ppm_omega2;
  reconstruct_params.enhanced_ppm_C2 = enhanced_ppm_C2;
  // wenoz parameters
  reconstruct_params.weno_eps = weno_eps;
  reconstruct_params.weno_mp = weno_mp;
  // mp5 parameters
  reconstruct_params.mp5_alpha = mp5_alpha;

  const vec<GF3D2<const CCTK_REAL>, dim> gf_Avecs{Avec_x, Avec_y, Avec_z};
  const smat<GF3D2<const CCTK_REAL>, dim> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const vec<GF3D2<const CCTK_REAL>, dim> gf_beta{betax, betay, betaz};

  // Resistive runs take flux-CT here; AsterX_Resistive_CalcEdgeEMF may overwrite it.
  const bool uct = use_uct && !use_resistive;
  CalcE<0>(CCTK_PASS_CTOC, uct, reconstruction, reconstruct_params);
  CalcE<1>(CCTK_PASS_CTOC, uct, reconstruction, reconstruct_params);
  CalcE<2>(CCTK_PASS_CTOC, uct, reconstruction, reconstruct_params);

  grid.loop_all_device<0, 0, 0>(grid.nghostzones,
                                [=] CCTK_DEVICE(const PointDesc &p)
                                    CCTK_ATTRIBUTE_ALWAYS_INLINE {
                                      Fbetax(p.I) = betax(p.I) * Psi(p.I);
                                      Fbetay(p.I) = betay(p.I) * Psi(p.I);
                                      Fbetaz(p.I) = betaz(p.I) * Psi(p.I);

                                      // Init G
                                      G(p.I) = 0.0;
                                    });

  CalcFstag<0>(CCTK_PASS_CTOC);
  CalcFstag<1>(CCTK_PASS_CTOC);
  CalcFstag<2>(CCTK_PASS_CTOC);

  const int minghosts =
      min(cctk_nghostzones[0], min(cctk_nghostzones[1], cctk_nghostzones[2]));
  // Under HOFV, CalcRHSofAvec_impl uses the 2-point edge-averaged gradient
  // (G_{i+1} - G_i)/h so curl(grad G) vanishes identically.
  const int g_order = use_ho_fv ? 2 : mag_correction_order;
  const int offset = minghosts + 1 - (g_order / 2);
  grid.loop_allmn_device<0, 0, 0>(
      grid.nghostzones, offset,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const vec<CCTK_REAL, 3> A_vert([&](int i) ARITH_INLINE {
          return calc_avg_e2v(gf_Avecs(i), p, i);
        });
        const smat<CCTK_REAL, 3> g(
            [&](int i, int j) ARITH_INLINE { return gf_g(i, j)(p.I); });
        const vec<CCTK_REAL, 3> betas(
            [&](int i) ARITH_INLINE { return gf_beta(i)(p.I); });
        const CCTK_REAL detg = calc_det(g);
        const CCTK_REAL sqrtg = sqrt(detg);

        G(p.I) = alp(p.I) * Psi(p.I) / sqrtg - calc_contraction(betas, A_vert);
      });
}

} // namespace AsterX

#include "con2prim.hxx"

extern ASTERX_CON2PRIM(eos_1p_polytropic, eos_3p_idealgas);
extern ASTERX_CON2PRIM(eos_1p_polytropic,
                       eos_3p_hybrid<EOSX::eos_1p_polytropic>);
extern ASTERX_CON2PRIM(eos_1p_piecewise_polytropic,
                       eos_3p_hybrid<EOSX::eos_1p_piecewise_polytropic>);
extern ASTERX_CON2PRIM(eos_1p_polytropic, eos_3p_tabulated3d);

namespace AsterX {

enum class eos_3param { IdealGas, Hybrid, Tabulated };

extern "C" void AsterX_Con2Prim(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS_AsterX_Con2Prim;
  DECLARE_CCTK_PARAMETERS;

  if (CCTK_EQUALS(evolution_eos, "Hybrid") && thermal_eos_atmo) {
    CCTK_ERROR("Hybrid EOS does not implement *_from_rho_temp_ye; set "
               "Con2PrimFactory::thermal_eos_atmo = no.");
  }
  if (CCTK_EQUALS(evolution_eos, "Tabulated3d") && !use_temperature) {
    CCTK_ERROR("Tabulated3d requires Con2PrimFactory::use_temperature = yes.");
  }
  if (CCTK_EQUALS(evolution_eos, "Tabulated3d") && use_press_atmo) {
    CCTK_ERROR("Tabulated3d does not support eps_from_rho_press_ye; set "
               "Con2PrimFactory::use_press_atmo = no.");
  }

  // defining EOS objects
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

  switch (eos_3p_type) {
  case eos_3param::IdealGas: {
    // Get local eos objects
    auto eos_1p_poly = global_eos_1p_poly;
    auto eos_3p_ig = global_eos_3p_ig;

    AsterX_Con2Prim_typeEoS(CCTK_PASS_CTOC, eos_1p_poly, eos_3p_ig);
    break;
  }
  case eos_3param::Hybrid: {
    if (global_eos_3p_hyb_pwpoly) {
      // pwpoly cold + pwpoly-hybrid
      auto eos_cold = global_eos_1p_pwpoly;
      auto eos_3p_hyb = global_eos_3p_hyb_pwpoly;

      if (!eos_cold) {
        CCTK_ERROR("Hybrid(PWPolytropic) selected but no pwpoly cold EOS was "
                   "initialized");
      }
      AsterX_Con2Prim_typeEoS(CCTK_PASS_CTOC, eos_cold, eos_3p_hyb);

    } else if (global_eos_3p_hyb_poly) {
      // poly cold + poly-hybrid
      auto eos_cold = global_eos_1p_poly;
      auto eos_3p_hyb = global_eos_3p_hyb_poly;

      if (!eos_cold) {
        CCTK_ERROR("Hybrid(Polytropic) selected but no polytropic cold EOS was "
                   "initialized");
      }
      AsterX_Con2Prim_typeEoS(CCTK_PASS_CTOC, eos_cold, eos_3p_hyb);

    } else {
      CCTK_ERROR(
          "Hybrid EOS selected but no hybrid EOS object was initialized");
    }

    break;
  }
  case eos_3param::Tabulated: {
    // Get local eos objects
    auto eos_1p_poly = global_eos_1p_poly;
    auto eos_3p_tab3d = global_eos_3p_tab3d;

    AsterX_Con2Prim_typeEoS(CCTK_PASS_CTOC, eos_1p_poly, eos_3p_tab3d);
    break;
  }
  default:
    assert(0);
  }
}

extern "C" void AsterX_Con2Prim_Interpolate_Failed(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Con2Prim_Interpolate_Failed;
  DECLARE_CCTK_PARAMETERS;

  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const vec<GF3D2<CCTK_REAL>, 6> gf_prims{rho, velx, vely, velz, eps, press};
  const vec<GF3D2<CCTK_REAL>, 5> gf_cons{dens, momx, momy, momz, tau};

  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        if (con2prim_flag(p.I) == C2P_FAIL) {

          const vec<CCTK_REAL, 6> flag_nbs = get_neighbors(con2prim_flag, p);
          const vec<CCTK_REAL, 6> rho_nbs = get_neighbors(rho, p);
          const vec<CCTK_REAL, 6> velx_nbs = get_neighbors(velx, p);
          const vec<CCTK_REAL, 6> vely_nbs = get_neighbors(vely, p);
          const vec<CCTK_REAL, 6> velz_nbs = get_neighbors(velz, p);
          const vec<CCTK_REAL, 6> eps_nbs = get_neighbors(eps, p);
          const vec<CCTK_REAL, 6> press_nbs = get_neighbors(press, p);
          const vec<CCTK_REAL, 6> saved_rho_nbs = get_neighbors(saved_rho, p);
          const vec<CCTK_REAL, 6> saved_velx_nbs = get_neighbors(saved_velx, p);
          const vec<CCTK_REAL, 6> saved_vely_nbs = get_neighbors(saved_vely, p);
          const vec<CCTK_REAL, 6> saved_velz_nbs = get_neighbors(saved_velz, p);
          const vec<CCTK_REAL, 6> saved_eps_nbs = get_neighbors(saved_eps, p);

          const auto good_nb = [&](int i) ARITH_INLINE -> CCTK_REAL {
            const CCTK_INT flag_i = CCTK_INT(flag_nbs(i));
            return ((flag_i != C2P_FAIL) && (flag_i != C2P_INIT))
                       ? CCTK_REAL(1)
                       : CCTK_REAL(0);
          };

          const CCTK_REAL sum_nbs =
              sum<6>([&](int i) ARITH_INLINE { return good_nb(i); });
          if (sum_nbs <= CCTK_REAL(0)) {
            return;
          }

          rho(p.I) = sum<6>([&](int i) ARITH_INLINE {
                       return good_nb(i) * rho_nbs(i);
                     }) /
                     sum_nbs;
          velx(p.I) = sum<6>([&](int i) ARITH_INLINE {
                        return good_nb(i) * velx_nbs(i);
                      }) /
                      sum_nbs;
          vely(p.I) = sum<6>([&](int i) ARITH_INLINE {
                        return good_nb(i) * vely_nbs(i);
                      }) /
                      sum_nbs;
          velz(p.I) = sum<6>([&](int i) ARITH_INLINE {
                        return good_nb(i) * velz_nbs(i);
                      }) /
                      sum_nbs;
          eps(p.I) = sum<6>([&](int i) ARITH_INLINE {
                       return good_nb(i) * eps_nbs(i);
                     }) /
                     sum_nbs;
          press(p.I) = sum<6>([&](int i) ARITH_INLINE {
                         return good_nb(i) * press_nbs(i);
                       }) /
                       sum_nbs;

          /* reset flag */
          con2prim_flag(p.I) = C2P_AVG;

          // set to atmos
          /*
          if (rho(p.I) <= rho_abs_min * (1 + atmo_tol))
          {
            const smat<CCTK_REAL, 3> g3_avg([&](int i, int j) ARITH_INLINE
                                            { return calc_avg_v2c(gf_g(i, j),
          p); }); const CCTK_REAL sqrtg = sqrt(calc_det(g3_avg)); const
          vec<CCTK_REAL, 3> Bup{Bvecx(p.I), Bvecy(p.I), Bvecz(p.I)}; const
          vec<CCTK_REAL, 3> Blow = calc_contraction(g3_avg, Bup); const
          CCTK_REAL Bsq = calc_contraction(Bup, Blow);

            set_to_atmosphere(rho_abs_min, poly_K, gamma, sqrtg, Bsq, gf_prims,
                              gf_cons, p);
          };
          */
          saved_rho(p.I) = rho(p.I);
          saved_velx(p.I) = velx(p.I);
          saved_vely(p.I) = vely(p.I);
          saved_velz(p.I) = velz(p.I);
          saved_eps(p.I) = eps(p.I);
        }
      });
}

} // namespace AsterX

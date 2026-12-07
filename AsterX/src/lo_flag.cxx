#include <loop_device.hxx>

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include "setup_eos.hxx"
#include "aster_utils.hxx"

namespace AsterX {
using namespace std;
using namespace Loop;
using namespace Arith;
using namespace AsterUtils;
using namespace EOSX;

enum class eos_3param { IdealGas, Hybrid, Tabulated };

// Calculate low-order flag for a particular gridfunction
CCTK_DEVICE CCTK_HOST inline CCTK_REAL
LOFlagVar(const GF3D2<const CCTK_REAL> &gf, const CCTK_REAL ref,
          const PointDesc &p) {
  CCTK_REAL etac_sq = 0.0;
  const CCTK_REAL epslo = 1e-22;

  // Calculate derivatives, indicator func in each direction
  for (int dir = 0; dir < 3; dir++) {
    const CCTK_REAL qimm = gf(p.I - 2 * p.DI[dir]);
    const CCTK_REAL qim = gf(p.I - p.DI[dir]);
    const CCTK_REAL qi = gf(p.I);
    const CCTK_REAL qip = gf(p.I + p.DI[dir]);
    const CCTK_REAL qipp = gf(p.I + 2 * p.DI[dir]);

    const CCTK_REAL d0Q = abs(ref);
    const CCTK_REAL d1Q = abs(0.5 * (qip - qim));
    const CCTK_REAL d2Q = abs(qip - 2.0 * qi + qim);
    const CCTK_REAL d3Q = abs(0.5 * (qipp - 2.0 * qip + 2.0 * qim - qimm));
    // Scale 4th difference by 1/4 so its O(1) step response matches d3Q and
    // small odd-even post-shock ripples are not amplified 16x.
    const CCTK_REAL d4Q =
        0.25 * abs(qipp - 4.0 * qip + 6.0 * qi - 4.0 * qim + qimm);

    const CCTK_REAL eta_o = d3Q / (d0Q + d1Q + d3Q + epslo);
    const CCTK_REAL eta_e = d4Q / (d0Q + d2Q + d4Q + epslo);
    const CCTK_REAL eta_ci = max(eta_o, eta_e);

    etac_sq += eta_ci * eta_ci;
  }

  return sqrt(etac_sq);
}

template <typename EOSType> void CalcLOFlag(CCTK_ARGUMENTS, EOSType *eos_3p) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_SetLOeta;
  DECLARE_CCTK_PARAMETERS;

  const vec<GF3D2<const CCTK_REAL>, dim> gf_vels{velx, vely, velz};
  // const vec<GF3D2<const CCTK_REAL>, dim> gf_Bvecs{Bvecx, Bvecy, Bvecz};
  // const smat<GF3D2<const CCTK_REAL>, dim> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};

  constexpr CCTK_REAL one_over_24 = CCTK_REAL(1) / CCTK_REAL(24);
  const int iter = cctk_iteration;
  const CCTK_REAL flag_etac = (eta_thresh > 0.0) ? (eta_thresh * 1.001) : 1.0;

  grid.loop_allmn_device<1, 1, 1>(
      grid.nghostzones, 2,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {

        // Auto flag in atmosphere
        const CCTK_REAL radial_distance = sqrt(p.x * p.x + p.y * p.y + p.z * p.z);
        CCTK_REAL rho_atm = (radial_distance > r_atmo)
                ? (rho_abs_min * pow((r_atmo / radial_distance), n_rho_atmo))
                : rho_abs_min;
        rho_atm = std::max(eos_3p->rgrho.min, rho_atm);
        if (rho(p.I) <= rho_atm * (1.0 + atmo_tol)) {
          etac(p.I) = flag_etac;
          return;
        }

        // Check for steep gradients in the EOS
        if (use_temperature) {
          const CCTK_REAL Drho = one_over_24 * laplace_3d(rho, p);
          const CCTK_REAL Deps = one_over_24 * laplace_3d(eps, p);
          CCTK_REAL epsPVp = eps(p.I) - Deps;
          CCTK_REAL epsCA = eps(p.I) + Deps;
          const CCTK_REAL DYe = one_over_24 * laplace_3d(Ye, p);

          const CCTK_REAL temp_PVprimeL = eos_3p->temp_from_rho_eps_ye(rho(p.I) - Drho, epsPVp, Ye(p.I) - DYe);
          const CCTK_REAL temp_CAreavgL = eos_3p->temp_from_rho_eps_ye(rho(p.I) + Drho, epsCA, Ye(p.I) + DYe);
          const CCTK_REAL itemp = 1.0 / temperature(p.I);

          const CCTK_REAL dtemp_PVprime = itemp * abs(temperature(p.I) - temp_PVprimeL);
          const CCTK_REAL dtemp_CAreavg = itemp * abs(temperature(p.I) - temp_CAreavgL);
          if ((dtemp_PVprime > dtemp_thresh) || (dtemp_CAreavg > dtemp_thresh)) {
            etac(p.I) = flag_etac;
            return;
          }
        }

        // Store largest etac as diagnostic. Note that this is only truly the
        // largest if all checks pass.
        CCTK_REAL etac_tot = 0.0;

        // Check density unconditionally (catches shocks, contacts, and surfaces)
        CCTK_REAL etacL = LOFlagVar(rho, rho(p.I), p);
        if (etacL > etac_tot) {
          etac_tot = etacL;
          if (etac_tot > eta_thresh) {
            etac(p.I) = etac_tot;
            return;
          }
        }

        // Gate velocity and non-steep pressure shock triggers on local
        // compression (-div v_undiv > eta_thresh * c_s) so smooth shear/Alfven
        // waves and hydrostatic stellar cores stay 4th-order. Still check
        // pressure when there is a steep relative jump (e.g., uniform-density
        // blast with v = 0) or at iteration 0.
        const CCTK_REAL cs =
            eos_3p->csnd_from_rho_temp_ye(rho(p.I), temperature(p.I), Ye(p.I));
        CCTK_REAL div_v_undiv = 0.0;
        CCTK_REAL max_dp_rel = 0.0;
        constexpr CCTK_REAL eps_p = 1e-22;
        for (int dir = 0; dir < 3; dir++) {
          div_v_undiv += 0.5 * (gf_vels(dir)(p.I + p.DI[dir]) -
                                gf_vels(dir)(p.I - p.DI[dir]));
          const CCTK_REAL pm = press(p.I - p.DI[dir]);
          const CCTK_REAL pp = press(p.I + p.DI[dir]);
          const CCTK_REAL dp_rel = abs(pp - pm) / (abs(pp) + abs(pm) + eps_p);
          max_dp_rel = max(max_dp_rel, dp_rel);
        }
        const bool compressive = (-div_v_undiv > eta_thresh * cs);
        const bool steep_press = (max_dp_rel > 0.1);

        if (compressive || steep_press || iter == 0) {
          // Check pressure
          etacL = LOFlagVar(press, press(p.I), p);
          if (etacL > etac_tot) {
            etac_tot = etacL;
            if (etac_tot > eta_thresh) {
              etac(p.I) = etac_tot;
              return;
            }
          }
        }

        if (compressive) {
          // Check velocity
          for (int dir = 0; dir < 3; dir++) {
            etacL = LOFlagVar(gf_vels(dir), cs, p);
            if (etacL > etac_tot) {
              etac_tot = etacL;
              if (etac_tot > eta_thresh) {
                etac(p.I) = etac_tot;
                return;
              }
            }
          }
        }

        /* Disable this for now
        // Calculate |B|
        const vec<CCTK_REAL, 3> BvecsL{Bvecx(p.I), Bvecy(p.I), Bvecz(p.I)};
        const smat<CCTK_REAL, 3> g_avg([&](int i, int j) ARITH_INLINE {
          return calc_avg_v2c(gf_g(i, j), p);
        });
        const CCTK_REAL normBL = calc_norm(BvecsL, g_avg);

        // Check B^i's
        for (int dir=0; dir<3; dir++) {
          etacL = LOFlagVar(gf_Bvecs(dir), normBL, p);
          if (etacL > etac_tot)
            etac_tot = etacL;
            if (etac_tot > eta_thresh) {
              etac(p.I) = etac_tot;
              return;
            }
        }
        */

        // All checks pass
        etac(p.I) = etac_tot;
      });

    grid.loop_outer_n_device<1, 1, 1>(
        grid.nghostzones, 2,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        etac(p.I) = 0.0; // set eta_c = 0 here to mark as valid
      });
}

extern "C" void AsterX_SetLOeta(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_SetLOeta;
  DECLARE_CCTK_PARAMETERS;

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
    // Get local eos object
    auto eos_3p_ig = global_eos_3p_ig;
    CalcLOFlag(cctkGH, eos_3p_ig);
    break;
  }
  case eos_3param::Hybrid: {
    if (global_eos_3p_hyb_pwpoly) {
      // Get local eos object
      auto eos_3p_hyb = global_eos_3p_hyb_pwpoly;
      CalcLOFlag(cctkGH, eos_3p_hyb);

    } else if (global_eos_3p_hyb_poly) {
      // Get local eos object
      auto eos_3p_hyb = global_eos_3p_hyb_poly;
      CalcLOFlag(cctkGH, eos_3p_hyb);

    } else {
      CCTK_ERROR(
          "Hybrid EOS selected but no hybrid EOS object was initialized");
    }

    break;
  }
  case eos_3param::Tabulated: {
    auto eos_3p_tab3d = global_eos_3p_tab3d;
    CalcLOFlag(cctkGH, eos_3p_tab3d);
    break;
  }
  default:
    assert(0);
  }
}

extern "C" void AsterX_SetLOFlag(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_SetLOFlag;
  DECLARE_CCTK_PARAMETERS;

  // Loop over the grid
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p)
          CCTK_ATTRIBUTE_ALWAYS_INLINE { 
        if (rho(p.I) < loworder_rho_thresh) {
          LOflag(p.I) = 1.0;
          return;
        }
        // Check self, 6 face-adjacent, and 12 edge-adjacent neighbors
        // (|di| + |dj| + |dk| <= 2). This matches the 19-cell footprint of
        // laplace_3d and calc_FV_flux (whose transverse laplace_perp reads
        // faces bordering edge-adjacent cells), omitting only the 8 corners.
        bool flag = false;
        for (int dk = -1; dk <= 1 && !flag; ++dk) {
          for (int dj = -1; dj <= 1 && !flag; ++dj) {
            for (int di = -1; di <= 1 && !flag; ++di) {
              if (abs(di) + abs(dj) + abs(dk) <= 2) {
                if (etac(p.I + di * p.DI[0] + dj * p.DI[1] + dk * p.DI[2]) >
                    eta_thresh) {
                  flag = true;
                }
              }
            }
          }
        }
        LOflag(p.I) = flag;
  });
}

extern "C" void AsterX_InitLOFlag(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_InitLOFlag;
  DECLARE_CCTK_PARAMETERS;

  grid.loop_all_device<1, 1, 1>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p)
          CCTK_ATTRIBUTE_ALWAYS_INLINE { LOflag(p.I) = 0.0; });
}

extern "C" void AsterX_LOFlagCopyTLs(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_LOFlagCopyTLs;
  DECLARE_CCTK_PARAMETERS;

  grid.loop_all_device<1, 1, 1>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p)
          CCTK_ATTRIBUTE_ALWAYS_INLINE { LOflag_p(p.I) = LOflag(p.I); });
}

} // namespace AsterX

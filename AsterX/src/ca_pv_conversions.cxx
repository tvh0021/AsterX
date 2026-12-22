#include <loop_device.hxx>

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include "aster_utils.hxx"
#include "hofv_ghost.hxx"
#include "hofv_ghost_sync.hxx"
#include "prim2con.hxx"
#include "setup_eos.hxx"

#include "../../../CarpetX/CarpetX/src/schedule.hxx"

namespace AsterX {
using namespace Loop;
using namespace EOSX;
using namespace Arith;
using namespace AsterUtils;

extern "C" void AsterX_SetCellAverage(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_SetCellAverage;
  DECLARE_CCTK_PARAMETERS;

  if (!use_ho_fv)
    return;

  constexpr CCTK_REAL one_over_24 = CCTK_REAL(1) / CCTK_REAL(24);

  grid.loop_allmn_device<1, 1, 1>(
      grid.nghostzones, 1,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const CCTK_REAL densL = dens(p.I);
        const CCTK_REAL momxL = momx(p.I);
        const CCTK_REAL momyL = momy(p.I);
        const CCTK_REAL momzL = momz(p.I);
        const CCTK_REAL tauL = tau(p.I);
        const CCTK_REAL DYeL = DYe(p.I);
        const CCTK_REAL DEntL = DEnt(p.I);

        const bool c2pflag_stencil = (con2prim_flag(p.I) >= 6) ||
                                     (con2prim_flag(p.I + p.DI[0]) >= 6) ||
                                     (con2prim_flag(p.I - p.DI[0]) >= 6) ||
                                     (con2prim_flag(p.I + p.DI[1]) >= 6) ||
                                     (con2prim_flag(p.I - p.DI[1]) >= 6) ||
                                     (con2prim_flag(p.I + p.DI[2]) >= 6) ||
                                     (con2prim_flag(p.I - p.DI[2]) >= 6);
        if ((con2prim_flag(p.I) >= 6) &&
            ((LOflag(p.I) > 0.0) && shock_pv_fallback)) {
          dens(p.I) = dens_pv(p.I);
          momx(p.I) = momx_pv(p.I);
          momy(p.I) = momy_pv(p.I);
          momz(p.I) = momz_pv(p.I);
          tau(p.I) = tau_pv(p.I);
          DYe(p.I) = DYe_pv(p.I);
          DEnt(p.I) = DEnt_pv(p.I);
        } else if (c2pflag_stencil || (cctk_iteration == 0)) {
          // Eq. (17) from https://arxiv.org/pdf/2310.11831
          bool thetac = ((LOflag(p.I) == 0.0) || !shock_pv_fallback);
          dens(p.I) =
              dens_pv(p.I) + thetac * one_over_24 * laplace_3d(dens_pv, p);
          momx(p.I) =
              momx_pv(p.I) + thetac * one_over_24 * laplace_3d(momx_pv, p);
          momy(p.I) =
              momy_pv(p.I) + thetac * one_over_24 * laplace_3d(momy_pv, p);
          momz(p.I) =
              momz_pv(p.I) + thetac * one_over_24 * laplace_3d(momz_pv, p);
          tau(p.I) = tau_pv(p.I) + thetac * one_over_24 * laplace_3d(tau_pv, p);
          DYe(p.I) = DYe_pv(p.I) + thetac * one_over_24 * laplace_3d(DYe_pv, p);
          DEnt(p.I) =
              DEnt_pv(p.I) + thetac * one_over_24 * laplace_3d(DEnt_pv, p);
        } else {
          dens(p.I) = densL;
          momx(p.I) = momxL;
          momy(p.I) = momyL;
          momz(p.I) = momzL;
          tau(p.I) = tauL;
          DYe(p.I) = DYeL;
          DEnt(p.I) = DEntL;
        }
      });

  // gpu4 C2: one-sided conversion at physical outer ghosts, else v1.
  const bool onesided = CCTK_EQUALS(hofv_ghost_conversion, "onesided");
  const vect<bool, dim> per = HofvGhost::periodic_dirs();
  const vect<int, dim> lsh = grid.lsh;
  grid.loop_outer_n_device<1, 1, 1>(grid.nghostzones, 1,
      [=] CCTK_DEVICE(const PointDesc &p)
          CCTK_ATTRIBUTE_ALWAYS_INLINE {
            vect<int, dim> side;
            if (onesided && HofvGhost::outer_stencil(p, lsh, per, side)) {
              // Same cases as the loop above, with the one-sided stencil
              if ((con2prim_flag(p.I) >= 6) &&
                  ((LOflag(p.I) > 0.0) && shock_pv_fallback)) {
                dens(p.I) = dens_pv(p.I);
                momx(p.I) = momx_pv(p.I);
                momy(p.I) = momy_pv(p.I);
                momz(p.I) = momz_pv(p.I);
                tau(p.I) = tau_pv(p.I);
                DYe(p.I) = DYe_pv(p.I);
                DEnt(p.I) = DEnt_pv(p.I);
              } else if (HofvGhost::outer_flagged(con2prim_flag, p, side, 6) ||
                         (cctk_iteration == 0)) {
                const bool thetac =
                    ((LOflag(p.I) == 0.0) || !shock_pv_fallback);
                const CCTK_REAL c = thetac * one_over_24;
                dens(p.I) = dens_pv(p.I) + c * HofvGhost::outer_laplace(dens_pv, p, side);
                momx(p.I) = momx_pv(p.I) + c * HofvGhost::outer_laplace(momx_pv, p, side);
                momy(p.I) = momy_pv(p.I) + c * HofvGhost::outer_laplace(momy_pv, p, side);
                momz(p.I) = momz_pv(p.I) + c * HofvGhost::outer_laplace(momz_pv, p, side);
                tau(p.I) = tau_pv(p.I) + c * HofvGhost::outer_laplace(tau_pv, p, side);
                DYe(p.I) = DYe_pv(p.I) + c * HofvGhost::outer_laplace(DYe_pv, p, side);
                DEnt(p.I) = DEnt_pv(p.I) + c * HofvGhost::outer_laplace(DEnt_pv, p, side);
              }
              // else: the average is unchanged, as in the loop above
              return;
            }
            // Use 2nd order accurate conversion
            // at boundary
            dens(p.I) = dens_pv(p.I);
            momx(p.I) = momx_pv(p.I);
            momy(p.I) = momy_pv(p.I);
            momz(p.I) = momz_pv(p.I);
            tau(p.I) = tau_pv(p.I);
            DYe(p.I) = DYe_pv(p.I);
            DEnt(p.I) = DEnt_pv(p.I);
      });
}

// Unconditional point-value -> cell-average conversion used at initial data
// and delayed magnetic seeding (where cctk_iteration > 0, so AsterX_SetCellAverage
// would skip smooth cells without C2P repairs).
extern "C" void AsterX_SetCellAverage_Initial(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_SetCellAverage_Initial;
  DECLARE_CCTK_PARAMETERS;

  if (!use_ho_fv)
    return;

  constexpr CCTK_REAL one_over_24 = CCTK_REAL(1) / CCTK_REAL(24);

  grid.loop_allmn_device<1, 1, 1>(
      grid.nghostzones, 1,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const bool thetac = ((LOflag(p.I) == 0.0) || !shock_pv_fallback);
        dens(p.I) =
            dens_pv(p.I) + thetac * one_over_24 * laplace_3d(dens_pv, p);
        momx(p.I) =
            momx_pv(p.I) + thetac * one_over_24 * laplace_3d(momx_pv, p);
        momy(p.I) =
            momy_pv(p.I) + thetac * one_over_24 * laplace_3d(momy_pv, p);
        momz(p.I) =
            momz_pv(p.I) + thetac * one_over_24 * laplace_3d(momz_pv, p);
        tau(p.I) = tau_pv(p.I) + thetac * one_over_24 * laplace_3d(tau_pv, p);
        DYe(p.I) = DYe_pv(p.I) + thetac * one_over_24 * laplace_3d(DYe_pv, p);
        DEnt(p.I) =
            DEnt_pv(p.I) + thetac * one_over_24 * laplace_3d(DEnt_pv, p);
      });

  // gpu4 C2: one-sided conversion at physical outer ghosts, else v1.
  const bool onesided = CCTK_EQUALS(hofv_ghost_conversion, "onesided");
  const vect<bool, dim> per = HofvGhost::periodic_dirs();
  const vect<int, dim> lsh = grid.lsh;
  grid.loop_outer_n_device<1, 1, 1>(
      grid.nghostzones, 1,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        vect<int, dim> side;
        if (onesided && HofvGhost::outer_stencil(p, lsh, per, side)) {
          const bool thetac = ((LOflag(p.I) == 0.0) || !shock_pv_fallback);
          const CCTK_REAL c = thetac * one_over_24;
          dens(p.I) = dens_pv(p.I) + c * HofvGhost::outer_laplace(dens_pv, p, side);
          momx(p.I) = momx_pv(p.I) + c * HofvGhost::outer_laplace(momx_pv, p, side);
          momy(p.I) = momy_pv(p.I) + c * HofvGhost::outer_laplace(momy_pv, p, side);
          momz(p.I) = momz_pv(p.I) + c * HofvGhost::outer_laplace(momz_pv, p, side);
          tau(p.I) = tau_pv(p.I) + c * HofvGhost::outer_laplace(tau_pv, p, side);
          DYe(p.I) = DYe_pv(p.I) + c * HofvGhost::outer_laplace(DYe_pv, p, side);
          DEnt(p.I) = DEnt_pv(p.I) + c * HofvGhost::outer_laplace(DEnt_pv, p, side);
          return;
        }
        dens(p.I) = dens_pv(p.I);
        momx(p.I) = momx_pv(p.I);
        momy(p.I) = momy_pv(p.I);
        momz(p.I) = momz_pv(p.I);
        tau(p.I) = tau_pv(p.I);
        DYe(p.I) = DYe_pv(p.I);
        DEnt(p.I) = DEnt_pv(p.I);
      });
}

extern "C" void AsterX_InitPointValues(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_InitPointValues;
  DECLARE_CCTK_PARAMETERS;

  grid.loop_all_device<1, 1, 1>(grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p)
          CCTK_ATTRIBUTE_ALWAYS_INLINE {
            dens_pv(p.I) = 0.0;
            momx_pv(p.I) = 0.0;
            momy_pv(p.I) = 0.0;
            momz_pv(p.I) = 0.0;
            tau_pv(p.I) = 0.0;
            DYe_pv(p.I) = 0.0;
            DEnt_pv(p.I) = 0.0;
      });
}

extern "C" void AsterX_AdjustPV(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_AdjustPV;
  DECLARE_CCTK_PARAMETERS;

  if (cctk_iteration > 0) {
    constexpr CCTK_REAL one_over_24 = CCTK_REAL(1) / CCTK_REAL(24);

    grid.loop_int_device<1, 1, 1>(grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p)
            CCTK_ATTRIBUTE_ALWAYS_INLINE {
          if (LOflag(p.I) > LOflag_p(p.I)) {
            dens_pv(p.I) = dens(p.I);
            momx_pv(p.I) = momx(p.I);
            momy_pv(p.I) = momy(p.I);
            momz_pv(p.I) = momz(p.I);
            tau_pv(p.I) = tau(p.I);
            DYe_pv(p.I) = DYe(p.I);
            DEnt_pv(p.I) = DEnt(p.I);
          }
          else if (LOflag(p.I) < LOflag_p(p.I)) {
            dens_pv(p.I) = dens(p.I) - one_over_24 * laplace_3d(dens, p);
            momx_pv(p.I) = momx(p.I) - one_over_24 * laplace_3d(momx, p);
            momy_pv(p.I) = momy(p.I) - one_over_24 * laplace_3d(momy, p);
            momz_pv(p.I) = momz(p.I) - one_over_24 * laplace_3d(momz, p);
            tau_pv(p.I) = tau(p.I) - one_over_24 * laplace_3d(tau, p);
            DYe_pv(p.I) = DYe(p.I) - one_over_24 * laplace_3d(DYe, p);
            DEnt_pv(p.I) = DEnt(p.I) - one_over_24 * laplace_3d(DEnt, p);
          }
        });
  }
}

/* BEGIN ITERATIVE POINT VALUED CONSERVATIVES CALCULATION */
extern "C" void AsterX_SetConsIter(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_SetConsIter;
  DECLARE_CCTK_PARAMETERS;

  *cons_pv_iter = n_conspv_iters;

  // gpu4 S-ghost: the cell averages seed every pass, so their physical ghosts
  // must not depend on the box layout either.
  if (CCTK_EQUALS(hofv_ghost_conversion, "onesided") &&
      HofvGhost::has_boundary_strip()) {
    static const std::vector<int> averages = [&] {
      std::vector<int> g{CCTK_GroupIndex("AsterX::cons_vector")};
      if (use_resistive)
        g.push_back(CCTK_GroupIndex("AsterX::dEvec"));
      if (use_resistive && CCTK_EQUALS(resistive_charge_mode, "evolved"))
        for (const char *n : {"AsterX::Qcons", "AsterX::psi_E"})
          g.push_back(CCTK_GroupIndex(n));
      return g;
    }();
    HofvGhost::exchange_boundary_strip(averages);
  }
}

extern "C" void AsterX_SetPVConsnMinus1(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_SetPVConsnMinus1;
  DECLARE_CCTK_PARAMETERS;

  if (*cons_pv_iter == n_conspv_iters) {
    grid.loop_all_device<1, 1, 1>(grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p)
            CCTK_ATTRIBUTE_ALWAYS_INLINE {
              // Use RHS GFs as temporary
              // helper
              densrhs(p.I) = dens(p.I);
              momxrhs(p.I) = momx(p.I);
              momyrhs(p.I) = momy(p.I);
              momzrhs(p.I) = momz(p.I);
              taurhs(p.I) = tau(p.I);
              DYe_rhs(p.I) = DYe(p.I);
              DEntrhs(p.I) = DEnt(p.I);
        });
  } else {
    grid.loop_all_device<1, 1, 1>(grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p)
            CCTK_ATTRIBUTE_ALWAYS_INLINE {
              densrhs(p.I) = dens_pv(p.I);
              momxrhs(p.I) = momx_pv(p.I);
              momyrhs(p.I) = momy_pv(p.I);
              momzrhs(p.I) = momz_pv(p.I);
              taurhs(p.I) = tau_pv(p.I);
              DYe_rhs(p.I) = DYe_pv(p.I);
              DEntrhs(p.I) = DEnt_pv(p.I);
        });
  }
}

extern "C" void AsterX_SetPointValues(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_SetPointValues;
  DECLARE_CCTK_PARAMETERS;

  constexpr CCTK_REAL one_over_24 = CCTK_REAL(1) / CCTK_REAL(24);

  grid.loop_allmn_device<1, 1, 1>(
      grid.nghostzones, 1,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        bool thetac = ((LOflag(p.I) == 0.0) || !shock_pv_fallback);
        // Use RHS GFs as temporary helper
        dens_pv(p.I) = dens(p.I) - thetac * one_over_24 * laplace_3d(densrhs, p);
        momx_pv(p.I) = momx(p.I) - thetac * one_over_24 * laplace_3d(momxrhs, p);
        momy_pv(p.I) = momy(p.I) - thetac * one_over_24 * laplace_3d(momyrhs, p);
        momz_pv(p.I) = momz(p.I) - thetac * one_over_24 * laplace_3d(momzrhs, p);
        tau_pv(p.I) = tau(p.I) - thetac * one_over_24 * laplace_3d(taurhs, p);
        DYe_pv(p.I) = DYe(p.I) - thetac * one_over_24 * laplace_3d(DYe_rhs, p);
        DEnt_pv(p.I) =
            DEnt(p.I) - thetac * one_over_24 * laplace_3d(DEntrhs, p);
      });

  // gpu4 C2: one-sided deconvolution at physical outer ghosts, else v1.
  const bool onesided = CCTK_EQUALS(hofv_ghost_conversion, "onesided");
  const vect<bool, dim> per = HofvGhost::periodic_dirs();
  const vect<int, dim> lsh = grid.lsh;
  grid.loop_outer_n_device<1, 1, 1>(grid.nghostzones, 1,
      [=] CCTK_DEVICE(const PointDesc &p)
          CCTK_ATTRIBUTE_ALWAYS_INLINE {
            vect<int, dim> side;
            if (onesided && HofvGhost::outer_stencil(p, lsh, per, side)) {
              const bool thetac = ((LOflag(p.I) == 0.0) || !shock_pv_fallback);
              const CCTK_REAL c = thetac * one_over_24;
              dens_pv(p.I) = dens(p.I) - c * HofvGhost::outer_laplace(densrhs, p, side);
              momx_pv(p.I) = momx(p.I) - c * HofvGhost::outer_laplace(momxrhs, p, side);
              momy_pv(p.I) = momy(p.I) - c * HofvGhost::outer_laplace(momyrhs, p, side);
              momz_pv(p.I) = momz(p.I) - c * HofvGhost::outer_laplace(momzrhs, p, side);
              tau_pv(p.I) = tau(p.I) - c * HofvGhost::outer_laplace(taurhs, p, side);
              DYe_pv(p.I) = DYe(p.I) - c * HofvGhost::outer_laplace(DYe_rhs, p, side);
              DEnt_pv(p.I) = DEnt(p.I) - c * HofvGhost::outer_laplace(DEntrhs, p, side);
              return;
            }
            // Use 2nd order accurate conversion at boundary
            dens_pv(p.I) = dens(p.I);
            momx_pv(p.I) = momx(p.I);
            momy_pv(p.I) = momy(p.I);
            momz_pv(p.I) = momz(p.I);
            tau_pv(p.I) = tau(p.I);
            DYe_pv(p.I) = DYe(p.I);
            DEnt_pv(p.I) = DEnt(p.I);
      });
}

extern "C" void AsterX_DecConsIter(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_DecConsIter;
  DECLARE_CCTK_PARAMETERS;

  *cons_pv_iter -= 1;

  // Resistive runs deconvolve E (evolved: Q, Psi_E) in the same loop.
  static const std::vector<int> groups = [&] {
    std::vector<int> g{CCTK_GroupIndex("AsterX::cons_vector_pv")};
    if (use_resistive)
      g.push_back(CCTK_GroupIndex("AsterX::dEvec_pv"));
    if (use_resistive && CCTK_EQUALS(resistive_charge_mode, "evolved"))
      for (const char *n : {"AsterX::Qcons_pv", "AsterX::psi_E_pv"})
        g.push_back(CCTK_GroupIndex(n));
    return g;
  }();

  int minghosts =
      min(cctk_nghostzones[0], min(cctk_nghostzones[1], cctk_nghostzones[2]));
  if (*cons_pv_iter == 0 ||
      ((n_conspv_iters - *cons_pv_iter) % minghosts == 0)) {

    // Under subcycling, exchange same-level and physical-boundary ghosts only
    // so stage-accurate coarse-fine refinement ghosts deconvolved from
    // cons_vector in AsterX_SetPointValues are not overwritten by end-of-step
    // parent values.
    if (use_subcycling)
      SyncGroupsByDirIGhostOnly(cctkGH, groups.size(), groups.data(), nullptr);
    else
      SyncGroupsByDirI(cctkGH, groups.size(), groups.data(), nullptr);
  }

  // gpu4 S-ghost: after every pass, including the last one, which con2prim
  // reads, give each physical ghost the value of its owning box. The next pass
  // then reads the same physical ghosts for every box layout.
  if (CCTK_EQUALS(hofv_ghost_conversion, "onesided") &&
      HofvGhost::has_boundary_strip())
    HofvGhost::exchange_boundary_strip(groups);
}
/* END ITERATIVE POINT VALUED CONSERVATIVE VECTOR CALCULATION */

} // namespace AsterX

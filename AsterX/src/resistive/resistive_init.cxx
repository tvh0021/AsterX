// AsterX_InitElectricField: runs in CCTK_INITIAL, AsterX_InitialGroup,
// AFTER AsterX_CheckPrims BEFORE AsterX_Resistive_Prim2Con_Initial.
//

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <loop_device.hxx>

#include "../hofv_options.hxx"
#include "../hofv_ghost.hxx"
#include "resistive_grid.hxx"
#include "resistive_implicit.hxx"

namespace AsterX {
using namespace Loop;
using namespace Resistive;

extern "C" void AsterX_InitElectricField(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_InitElectricField;
  DECLARE_CCTK_PARAMETERS;

  // 0: ideal, E = -v x B; 1: zero; 2: test_specific, Evec as written by the initial data.
  const int type = CCTK_EQUALS(initial_E_type, "ideal")  ? 0
                   : CCTK_EQUALS(initial_E_type, "zero") ? 1
                                                         : 2;
  *resistive_imex_stage = 0;
  *resistive_nflag_stage = 0;
  *resistive_nflag_after_repair = 0;
  const vec<GF3D2<const CCTK_REAL>, 3> gf_beta{betax, betay, betaz};
  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const int mio = metric_order(); // gpu4 E2 (S3)

  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const metric3 m = cell_metric(alp, gf_beta, gf_g, p, mio);
        const vec<CCTK_REAL, 3> v{velx(p.I), vely(p.I), velz(p.I)};
        const vec<CCTK_REAL, 3> B{Bvecx(p.I), Bvecy(p.I), Bvecz(p.I)};
        const vec<CCTK_REAL, 3> E =
            type == 0   ? -cross_up(m, v, B)
            : type == 1 ? vec<CCTK_REAL, 3>{0, 0, 0}
                        : vec<CCTK_REAL, 3>{Evecx(p.I), Evecy(p.I), Evecz(p.I)};
        Evecx(p.I) = E(0);
        Evecy(p.I) = E(1);
        Evecz(p.I) = E(2);
        dEx(p.I) = dEx_pv(p.I) = m.sqrtg * E(0);
        dEy(p.I) = dEy_pv(p.I) = m.sqrtg * E(1);
        dEz(p.I) = dEz_pv(p.I) = m.sqrtg * E(2);
      });

  grid.loop_all_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        Jbar_condx(p.I) = 0;
        Jbar_condy(p.I) = 0;
        Jbar_condz(p.I) = 0;
        resistive_fail_streak(p.I) = 0;
        resistive_step_flagged(p.I) = 0;
      });
}

// Without HOFV the point values and the charge mask stay zero, so the
// shared blocks that read them under use_ho_fv see valid data (cons_vector_pv idiom).
extern "C" void AsterX_Resistive_InitPointValues(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_InitPointValues;
  grid.loop_all_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        dEx_pv(p.I) = dEy_pv(p.I) = dEz_pv(p.I) = Qcons_pv(p.I) = psiE_pv(p.I) = 0;
      });
  grid.loop_all_device<0, 1, 1>(grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p)
                                    CCTK_ATTRIBUTE_ALWAYS_INLINE { Qface_low_x(p.I) = 0; });
  grid.loop_all_device<1, 0, 1>(grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p)
                                    CCTK_ATTRIBUTE_ALWAYS_INLINE { Qface_low_y(p.I) = 0; });
  grid.loop_all_device<1, 1, 0>(grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p)
                                    CCTK_ATTRIBUTE_ALWAYS_INLINE { Qface_low_z(p.I) = 0; });
}

// a2, (e1): initial cell averages of the densitized E from its point values (HOFV).
extern "C" void AsterX_Resistive_SetCellAverage_Initial(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_SetCellAverage_Initial;
  DECLARE_CCTK_PARAMETERS;
  const vec<GF3D2<const CCTK_REAL>, 3> pv{dEx_pv, dEy_pv, dEz_pv};
  const vec<GF3D2<CCTK_REAL>, 3> avg{dEx, dEy, dEz};
  const bool fb = shock_pv_fallback;
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const bool theta_c = LOflag(p.I) == 0 || !fb;
        for (int d = 0; d < 3; ++d)
          avg(d)(p.I) = hofv_cell_avg_Ad(pv(d), p, theta_c);
      });
}

// (e2): copy previous iterate (first pass: average) into _rhs scratch
// in a separate LOCAL routine so SetPointValues never stencil-reads across tile boundaries.
extern "C" void AsterX_Resistive_SetPVnMinus1(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_SetPVnMinus1;
  DECLARE_CCTK_PARAMETERS;
  const int n = CCTK_EQUALS(resistive_charge_mode, "evolved") ? 5 : 3;
  const bool first = *cons_pv_iter == n_conspv_iters;
  const vec<GF3D2<const CCTK_REAL>, 5> avg{dEx, dEy, dEz, Qcons, psiE};
  const vec<GF3D2<CCTK_REAL>, 5> scr{dExrhs, dEyrhs, dEzrhs, Qcons_rhs, psiE_rhs};
  const vec<GF3D2<const CCTK_REAL>, 5> pv{cgf(dEx_pv), cgf(dEy_pv), cgf(dEz_pv), cgf(Qcons_pv), cgf(psiE_pv)};
  grid.loop_all_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        for (int d = 0; d < n; ++d)
          scr(d)(p.I) = first ? avg(d)(p.I) : pv(d)(p.I);
        if (n == 3)
          Qcons_pv(p.I) = psiE_pv(p.I) = 0;
      });
}

// (e2): one pass of the PV solve for dEvec (evolved: also Qcons, psi_E),
// pv = avg - theta_c L(scratch)/24, with the one-sided form in the
// physical outer ghosts (gpu4 C2). Fourth-order runs only.
extern "C" void AsterX_Resistive_SetPointValues(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_SetPointValues;
  DECLARE_CCTK_PARAMETERS;
  const int n = CCTK_EQUALS(resistive_charge_mode, "evolved") ? 5 : 3;
  const bool fb = shock_pv_fallback;
  const vec<GF3D2<const CCTK_REAL>, 5> avg{dEx, dEy, dEz, Qcons, psiE};
  const vec<GF3D2<const CCTK_REAL>, 5> scr{dExrhs, dEyrhs, dEzrhs, Qcons_rhs, psiE_rhs};
  const vec<GF3D2<CCTK_REAL>, 5> pv{dEx_pv, dEy_pv, dEz_pv, Qcons_pv, psiE_pv};
  constexpr CCTK_REAL one_over_24 = CCTK_REAL(1) / CCTK_REAL(24);
  grid.loop_allmn_device<1, 1, 1>(
      grid.nghostzones, 1, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const bool thetac = LOflag(p.I) == 0.0 || !fb;
        for (int d = 0; d < n; ++d)
          pv(d)(p.I) = avg(d)(p.I) - thetac * one_over_24 * AsterUtils::laplace_3d(scr(d), p);
      });
  // gpu4 C2: one-sided deconvolution at physical outer ghosts; a copy across inter-process
  // and periodic faces, which the group sync then overwrites.
  const vect<bool, dim> per = HofvGhost::periodic_dirs();
  const vect<int, dim> lsh = grid.lsh;
  grid.loop_outer_n_device<1, 1, 1>(
      grid.nghostzones, 1, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        vect<int, dim> side;
        if (HofvGhost::outer_stencil(p, lsh, per, side)) {
          const bool thetac = LOflag(p.I) == 0.0 || !fb;
          for (int d = 0; d < n; ++d)
            pv(d)(p.I) = avg(d)(p.I) -
                         thetac * one_over_24 * HofvGhost::outer_laplace(scr(d), p, side);
          return;
        }
        for (int d = 0; d < n; ++d)
          pv(d)(p.I) = avg(d)(p.I);
      });
}

} // namespace AsterX

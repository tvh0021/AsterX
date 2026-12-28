// Initial data of a resistive run, and the conversions of dEvec between cell averages and point
// values.

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <driver.hxx>
#include <loop_device.hxx>
#include <schedule.hxx>

#include <cassert>

#include "../hofv_options.hxx"
#include "../hofv_ghost.hxx"
#include "../sync.hxx"
#include "resistive_grid.hxx"
#include "resistive_implicit.hxx"

namespace AsterX {
using namespace Loop;
using namespace Resistive;

namespace {
// (e11): Qface_low_k = 1 on a shock face (LOflag > 0 on either side); faces whose four-point
// stencil I-2..I+1 leaves the box keep the second-order value. The box is [0, lsh), not the CPU
// tile that clips p.loop_min/max (a tile seam is not a box edge).
template <int k, typename Grid>
void qface_low(const Grid &grid, const GF3D2<CCTK_REAL> &Lk, const GF3D2<const CCTK_REAL> &LO) {
  const int nk = grid.lsh[k];
  grid.template loop_all_device<k != 0, k != 1, k != 2>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        Lk(p.I) = p.I[k] - 2 < 0 || p.I[k] + 1 > nk - 2 || LO(p.I - p.DI[k]) > 0 ||
                  LO(p.I) > 0;
      });
}

// Refill same-level and periodic ghosts after schedule SYNC when any face lacks both a
// symmetry and a BC (SyncGroupsByDirI leaves valid_outer false and poisons periodic faces
// via CarpetX/src/schedule.cxx:267). No-op when every face is covered.
void refill_uncovered_ghosts(const cGH *const cctkGH, const int gi) {
  assert(gi >= 0);
  assert(CarpetX::active_levels);
  using LevelData = CarpetX::GHExt::PatchData::LevelData;
  bool all_covered = true;
  CarpetX::active_levels->loop_serially([&](const LevelData &leveldata) {
    const auto &gd = *leveldata.groupdata.at(gi);
    if (!gd.mfab.empty() && !gd.all_faces_have_symmetries_or_boundaries())
      all_covered = false;
  });
  if (!all_covered)
    SyncGhostsOnly(cctkGH, {gi});
}
} // namespace

// Evec for initial_E_type = "ideal", E = -v x B, or "zero". With "test_specific" the initial
// data thorn has written it.
extern "C" void AsterX_Resistive_SetInitialE(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_SetInitialE;
  DECLARE_CCTK_PARAMETERS;
  const bool ideal = CCTK_EQUALS(initial_E_type, "ideal");
  const vec<GF3D2<const CCTK_REAL>, 3> gf_beta{betax, betay, betaz};
  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const int mio = metric_order();
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        vec<CCTK_REAL, 3> E{0, 0, 0};
        if (ideal) {
          const metric3 m = cell_metric(alp, gf_beta, gf_g, p, mio);
          const vec<CCTK_REAL, 3> v{velx(p.I), vely(p.I), velz(p.I)};
          const vec<CCTK_REAL, 3> B{Bvecx(p.I), Bvecy(p.I), Bvecz(p.I)};
          E = -cross_up(m, v, B);
        }
        Evecx(p.I) = E(0);
        Evecy(p.I) = E(1);
        Evecz(p.I) = E(2);
      });
}

// The densitized field from Evec, and the start values of the per-step bookkeeping.
extern "C" void AsterX_InitElectricField(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_InitElectricField;
  *resistive_imex_stage = 0;
  *resistive_nflag_stage = 0;
  *resistive_nflag_after_repair = 0;
  const vec<GF3D2<const CCTK_REAL>, 3> gf_beta{betax, betay, betaz};
  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const int mio = metric_order();
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const CCTK_REAL s = cell_metric(alp, gf_beta, gf_g, p, mio).sqrtg;
        dEx(p.I) = dEx_pv(p.I) = s * Evecx(p.I);
        dEy(p.I) = dEy_pv(p.I) = s * Evecy(p.I);
        dEz(p.I) = dEz_pv(p.I) = s * Evecz(p.I);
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

// Conserved totals of the initial primitives and Evec. The point values are zero at second order.
extern "C" void AsterX_Resistive_Prim2Con_Initial(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_Prim2Con_Initial;
  DECLARE_CCTK_PARAMETERS;
  const bool ho = use_ho_fv;
  const vec<GF3D2<const CCTK_REAL>, 3> gf_beta{betax, betay, betaz};
  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const int mio = metric_order();
  const vec<GF3D2<CCTK_REAL>, 7> U{dens, momx, momy, momz, tau, DYe, DEnt};
  const vec<GF3D2<CCTK_REAL>, 7> U_pv{dens_pv, momx_pv, momy_pv, momz_pv,
                                      tau_pv,  DYe_pv,  DEnt_pv};
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const metric3 m = cell_metric(alp, gf_beta, gf_g, p, mio);
        const vec<CCTK_REAL, 3> v{velx(p.I), vely(p.I), velz(p.I)};
        const vec<CCTK_REAL, 3> B{Bvecx(p.I), Bvecy(p.I), Bvecz(p.I)};
        const vec<CCTK_REAL, 3> E{Evecx(p.I), Evecy(p.I), Evecz(p.I)};
        const CCTK_REAL W = AsterUtils::calc_wlorentz(AsterUtils::calc_contraction(m.glo, v), v);
        const prim_vars pv(rho(p.I), eps(p.I), Ye(p.I), press(p.I), 0, entropy(p.I), v, W, B);
        const face_state c = cons_state(m, pv, em_state{E, B});
        const vec<CCTK_REAL, 7> u{c.D,   c.S_lo(0),    c.S_lo(1),       c.S_lo(2),
                                  c.tau, c.D * pv.Ye, pv.entropy * c.D};
        for (int i = 0; i < 7; ++i) {
          U(i)(p.I) = u(i);
          U_pv(i)(p.I) = ho ? u(i) : 0;
        }
        dBx(p.I) = c.Bcons(0);
        dBy(p.I) = c.Bcons(1);
        dBz(p.I) = c.Bcons(2);
      });
}

// Without HOFV the point values and the charge mask stay zero, so the
// shared blocks that read them under use_ho_fv see valid data (cons_vector_pv idiom).
extern "C" void AsterX_Resistive_InitPointValues(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_InitPointValues;
  grid.loop_all_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        dEx_pv(p.I) = dEy_pv(p.I) = dEz_pv(p.I) = 0;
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
  const bool first = *cons_pv_iter == n_conspv_iters;
  const vec<GF3D2<const CCTK_REAL>, 3> avg{dEx, dEy, dEz};
  const vec<GF3D2<CCTK_REAL>, 3> scr{dExrhs, dEyrhs, dEzrhs};
  const vec<GF3D2<const CCTK_REAL>, 3> pv{dEx_pv, dEy_pv, dEz_pv};
  grid.loop_all_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        for (int d = 0; d < 3; ++d)
          scr(d)(p.I) = first ? avg(d)(p.I) : pv(d)(p.I);
      });
}

// (e2): one pass of the PV solve for dEvec,
// pv = avg - theta_c L(scratch)/24, with the one-sided form in the
// physical outer ghosts (gpu4 C2). Fourth-order runs only.
extern "C" void AsterX_Resistive_SetPointValues(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_SetPointValues;
  DECLARE_CCTK_PARAMETERS;
  const bool fb = shock_pv_fallback;
  const vec<GF3D2<const CCTK_REAL>, 3> avg{dEx, dEy, dEz};
  const vec<GF3D2<const CCTK_REAL>, 3> scr{dExrhs, dEyrhs, dEzrhs};
  const vec<GF3D2<CCTK_REAL>, 3> pv{dEx_pv, dEy_pv, dEz_pv};
  constexpr CCTK_REAL one_over_24 = CCTK_REAL(1) / CCTK_REAL(24);
  grid.loop_allmn_device<1, 1, 1>(
      grid.nghostzones, 1, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const bool thetac = LOflag(p.I) == 0.0 || !fb;
        for (int d = 0; d < 3; ++d)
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
          for (int d = 0; d < 3; ++d)
            pv(d)(p.I) = avg(d)(p.I) -
                         thetac * one_over_24 * HofvGhost::outer_laplace(scr(d), p, side);
          return;
        }
        for (int d = 0; d < 3; ++d)
          pv(d)(p.I) = avg(d)(p.I);
      });
}

// (e11) (HOFV): the charge face masks, after the PV solve of every PostStep.
extern "C" void AsterX_Resistive_SetQfaceLow(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_SetQfaceLow;
  qface_low<0>(grid, Qface_low_x, LOflag);
  qface_low<1>(grid, Qface_low_y, LOflag);
  qface_low<2>(grid, Qface_low_z, LOflag);
}

extern "C" void AsterX_Resistive_RefillImpTmpGhosts(CCTK_ARGUMENTS) {
  static const int gi = CCTK_GroupIndex("AsterX::dEvec_imp_tmp");
  refill_uncovered_ghosts(cctkGH, gi);
}

} // namespace AsterX

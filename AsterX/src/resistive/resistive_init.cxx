// AsterX_InitElectricField: runs in CCTK_INITIAL, AsterX_InitialGroup,
// AFTER AsterX_CheckPrims BEFORE AsterX_Resistive_Prim2Con_Initial.
//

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

// AsterX_InitElectricField: runs in CCTK_INITIAL, AsterX_InitialGroup,
// AFTER AsterX_CheckPrims BEFORE AsterX_Resistive_Prim2Con_Initial.
//

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <loop_device.hxx>

#include "../hofv_options.hxx"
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

} // namespace AsterX

// Analysis-bin routine: the (b8) diagnostic E and QJoule with the stage assertion.
// Recovery-time sigma refusal is AsterX_CheckResistiveRuntimeParams's.

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <loop_device.hxx>

#include "../hofv_options.hxx"
#include "resistive_grid.hxx"
#include "resistive_ohm.hxx"

namespace AsterX {
using namespace Loop;
using namespace Resistive;

// (b8): E_diag = -v x B + r + W^2 (r.v) v with r = Jbar/(sigma W), and
// QJoule = alpha [Jbar^2 + W^2 (Jbar.v)^2]/(sigma W). Ediag = Evec bit for bit and QJoule = 0
// at iteration 0, sigma = 0, frozen evolution, or before the first stage of a step. Also the
// stage assertion: after the last stage of a step the stage index is nstages, the stage
// count of the ODESolvers tableau (3 IMEX32L, 4 IMEX42L, 6 ARK436L2SA; the first call
// after a start or recovery has no step behind it, so it only records the iteration).
extern "C" void AsterX_Resistive_Diagnostics(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_Diagnostics;
  DECLARE_CCTK_PARAMETERS;
  static int first_it = cctk_iteration;
  const int nstages = ODESolvers_IMEXNumStages();
  if (cctk_iteration > first_it && !freeze_evolution && *resistive_imex_stage != nstages)
    CCTK_VERROR("RESISTIVE-STAGE-MISMATCH: resistive_imex_stage = %d, expected %d at iteration %d",
                int(*resistive_imex_stage), nstages, int(cctk_iteration));
  const CCTK_REAL sigma = conductivity(conductivity_sigma);
  const bool copy = cctk_iteration == 0 || sigma == 0 || freeze_evolution ||
                    *resistive_imex_stage == 0;
  const vec<GF3D2<const CCTK_REAL>, 3> gf_beta{betax, betay, betaz};
  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const int mio = metric_order(); // gpu4 E2 (S3)
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        if (copy) {
          Ediagx(p.I) = Evecx(p.I);
          Ediagy(p.I) = Evecy(p.I);
          Ediagz(p.I) = Evecz(p.I);
          QJoule(p.I) = 0;
          return;
        }
        const metric3 m = cell_metric(alp, gf_beta, gf_g, p, mio);
        const vec<CCTK_REAL, 3> v{velx(p.I), vely(p.I), velz(p.I)};
        const vec<CCTK_REAL, 3> B{Bvecx(p.I), Bvecy(p.I), Bvecz(p.I)};
        const vec<CCTK_REAL, 3> J{Jbar_condx(p.I), Jbar_condy(p.I), Jbar_condz(p.I)};
        const CCTK_REAL W = w_lorentz(p.I);
        const vec<CCTK_REAL, 3> r = J / (sigma * W);
        const CCTK_REAL rv = dot3(m, r, v), Jv = dot3(m, J, v);
        const vec<CCTK_REAL, 3> E =
            CCTK_REAL(-1) * cross_up(m, v, B) + r + (W * W * rv) * v;
        Ediagx(p.I) = E(0);
        Ediagy(p.I) = E(1);
        Ediagz(p.I) = E(2);
        QJoule(p.I) = m.alp * (dot3(m, J, J) + W * W * Jv * Jv) / (sigma * W);
      });
}

} // namespace AsterX

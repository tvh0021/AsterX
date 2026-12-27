// Evolved-charge steps (resistive_charge_mode = "evolved"): equation set (a14-e), (a16-e).
// Second order; the HOFV arm (Qcons_pv, Qface_low_*) is separate.
// Equation labels refer to the resistive GRMHD equation set.
//
// Charge bookkeeping. The current that leaves the explicit E update through a stiff
// stage leaves Q through the same discrete divergence D^c, so Q - D^c(calE) does not drift:
//   stage 0 (zero diagonal):  Jvec_cc = dEvec_rhs,  Qcons_rhs = +D_k Jflux_k;
//   diagonal stage m:         Jvec_cc = -(calE - calE_*)/h,  Qcons -= h D_k Jflux_k,
// with Jflux = face(Jvec_cc) and face(X)_k = dc_face_2nd(X_k[I - k], X_k[I]) (the D^c face of
// resistive_charge.hxx).

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <driver.hxx>
#include <loop_device.hxx>
#include <schedule.hxx>

#include <vector>

#include "../hofv_options.hxx"
#include "../sync.hxx"
#include "resistive_charge.hxx"
#include "resistive_state.hxx"

namespace AsterX {
using namespace Loop;
using namespace Arith;
using namespace Resistive;

namespace {

bool carpetx_flag(const char *const name) {
  int type;
  return *static_cast<const CCTK_INT *>(CCTK_ParameterGet(name, "CarpetX", &type)) != 0;
}

// Reflection faces of the CarpetX domain, [lower, upper][direction].
vect<vect<bool, dim>, 2> reflection_faces() {
  static const char *const names[2][dim] = {
      {"reflection_x", "reflection_y", "reflection_z"},
      {"reflection_upper_x", "reflection_upper_y", "reflection_upper_z"}};
  vect<vect<bool, dim>, 2> refl;
  for (int f = 0; f < 2; ++f) {
    for (int d = 0; d < dim; ++d)
      refl[f][d] = carpetx_flag(names[f][d]);
  }
  return refl;
}

// Periodic directions, as CarpetX sets them (driver.cxx: periodic && periodic_<d>).
vect<bool, dim> periodic_dirs() {
  static const char *const names[dim] = {"periodic_x", "periodic_y", "periodic_z"};
  vect<bool, dim> per;
  for (int d = 0; d < dim; ++d)
    per[d] = carpetx_flag("periodic") && carpetx_flag(names[d]);
  return per;
}

// Outer ghosts of a non-periodic, non-reflection face copy the nearest interior value
// (zero gradient). Reflection ghosts repeat CarpetX's parity mirror (boundaries_impl.hxx
// reflection_offset) for component c of a vector with parities -1 along c, so the SYNC's
// fill is kept. CarpetX sets cctk_bbox on periodic faces too; ghosts across a periodic face
// keep the SYNC's periodic image, so the fluxes telescope across the wrap. Callers do
// not declare WRITES X(boundary): CarpetX would poison those periodic ghosts before the call.
template <typename Grid>
void copy_outer(const Grid &grid, const GF3D2<CCTK_REAL> &X, const int c) {
  const vect<vect<bool, dim>, 2> refl = reflection_faces();
  const vect<bool, dim> per = periodic_dirs();
  grid.template loop_bnd_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        vect<int, dim> J = p.I;
        CCTK_REAL parity = 1;
        for (int d = 0; d < dim; ++d)
          if (p.NI[d] != 0 && per[d])
            return;
        for (int d = 0; d < dim; ++d) {
          if (p.NI[d] == 0)
            continue;
          if (refl[p.NI[d] > 0][d]) {
            J[d] = 2 * p.I0[d] + p.NI[d] - p.I[d];
            parity *= d == c ? -1 : 1;
          } else {
            J[d] = p.I0[d];
          }
        }
        X(p.I) = parity * X(J);
      });
}

// copy_outer's inputs are read-only to CarpetX (no WRITES X(boundary), see above); their
// non-periodic outer ghosts are written here as scratch for this routine's stencils.
GF3D2<CCTK_REAL> outer_scratch(const GF3D2<const CCTK_REAL> &X) {
  return GF3D2<CCTK_REAL>(X.layout, const_cast<CCTK_REAL *>(X.ptr));
}

// Face values Jflux_k = dc_face_2nd(X_k[I - k], X_k[I]) on every face of the interior; under
// HOFV the masked fourth-order face of (e11), low order where Qface_low_k is set.
template <int k, typename Grid>
void face_flux(const Grid &grid, const GF3D2<CCTK_REAL> &Xk, const GF3D2<CCTK_REAL> &Fk,
               const GF3D2<const CCTK_REAL> &Lk, const bool ho) {
  grid.template loop_int_device<k != 0, k != 1, k != 2>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        Fk(p.I) = ho ? dc_face_masked(Xk(p.I - 2 * p.DI[k]), Xk(p.I - p.DI[k]), Xk(p.I),
                                      Xk(p.I + p.DI[k]), Lk(p.I) != 0)
                     : dc_face_2nd(Xk(p.I - p.DI[k]), Xk(p.I));
      });
}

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

// D_k Jflux_k at a cell.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline CCTK_REAL
div_jflux(const vec<GF3D2<const CCTK_REAL>, dim> &F, const PointDesc &p) {
  CCTK_REAL div = 0;
  for (int k = 0; k < dim; ++k)
    div += (F(k)(p.I + p.DI[k]) - F(k)(p.I)) / p.DX[k];
  return div;
}

} // namespace

// psi_E = 0 everywhere and Qcons = D^c(dEvec) on the interior, from the
// dEvec that InitElectricField synced, so G = Q - D^c(calE) starts at exactly 0.
extern "C" void AsterX_Resistive_InitChargeGLM(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_InitChargeGLM;
  DECLARE_CCTK_PARAMETERS;
  const bool ho = use_ho_fv; // (e11): unmasked fourth-order faces on the initial averages
  const vec<GF3D2<CCTK_REAL>, dim> gf_dE{outer_scratch(dEx), outer_scratch(dEy),
                                         outer_scratch(dEz)};
  for (int d = 0; d < dim; ++d)
    copy_outer(grid, gf_dE(d), d);
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        CCTK_REAL Q = 0;
        for (int k = 0; k < dim; ++k) {
          const auto X = [&](int r) { return gf_dE(k)(p.I + r * p.DI[k]); };
          Q += (ho ? dc_face_4th(X(-1), X(0), X(1), X(2)) - dc_face_4th(X(-2), X(-1), X(0), X(1))
                   : dc_face_2nd(X(0), X(1)) - dc_face_2nd(X(-1), X(0))) /
               p.DX[k];
        }
        Qcons(p.I) = Q;
      });
  grid.loop_all_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        psiE(p.I) = psiE_pv(p.I) = Qcons_pv(p.I) = 0;
      });
}

// (e11) (HOFV): the charge face masks, after the PV solve of every PostStep.
extern "C" void AsterX_Resistive_SetQfaceLow(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_SetQfaceLow;
  qface_low<0>(grid, Qface_low_x, LOflag);
  qface_low<1>(grid, Qface_low_y, LOflag);
  qface_low<2>(grid, Qface_low_z, LOflag);
}

// The current flux of a stage, from Jvec_cc: its exchange, the faces, and their restriction.
extern "C" void AsterX_Resistive_SyncStageCurrent(CCTK_ARGUMENTS) {
  static const int gi = CCTK_GroupIndex("AsterX::Jvec_cc");
  CarpetX::SyncGroupsByDirI(cctkGH, 1, &gi, nullptr);
  // An uncovered face leaves the outer ghosts invalid, and the exchange then poisons periodic ones.
  if (has_uncovered_face(0, 0))
    SyncGhostsOnly(cctkGH, {gi});
}

extern "C" void AsterX_Resistive_BuildJFlux(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_BuildJFlux;
  DECLARE_CCTK_PARAMETERS;
  // Outer copy, then the three face fluxes of the synced cell vector.
  const vec<GF3D2<CCTK_REAL>, dim> X{outer_scratch(Jccx), outer_scratch(Jccy), outer_scratch(Jccz)};
  for (int d = 0; d < dim; ++d)
    copy_outer(grid, X(d), d);
  face_flux<0>(grid, X(0), fxJ, Qface_low_x, use_ho_fv);
  face_flux<1>(grid, X(1), fyJ, Qface_low_y, use_ho_fv);
  face_flux<2>(grid, X(2), fzJ, Qface_low_z, use_ho_fv);
}

// Under the condition of AsterX_RestrictFluxes.
extern "C" void AsterX_Resistive_RestrictJFlux(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;
  if (!restrict_fluxes || use_subcycling)
    return;
  static const std::vector<int> groups = {CCTK_GroupIndex("AsterX::Jflux_x"),
                                          CCTK_GroupIndex("AsterX::Jflux_y"),
                                          CCTK_GroupIndex("AsterX::Jflux_z")};
  RestrictFromAlignedChildren(cctkGH, groups);
}

// Explicit stage 0: Qcons_rhs = +D_k Jflux_k; psi_E has no stiff part, psi_E_rhs = 0.
extern "C" void AsterX_Resistive_WriteStage0RQ(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_WriteStage0RQ;
  const vec<GF3D2<const CCTK_REAL>, dim> F{fxJ, fyJ, fzJ};
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        Qcons_rhs(p.I) = div_jflux(F, p);
        psiE_rhs(p.I) = 0;
      });
}

// Implicit stage: Qcons -= h D_k Jflux_k with h = cctk_delta_time (= a_mm dt here).
extern "C" void AsterX_Resistive_UpdateQconsImplicit(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_UpdateQconsImplicit;
  const CCTK_REAL h = CCTK_DELTA_TIME;
  const vec<GF3D2<const CCTK_REAL>, dim> F{fxJ, fyJ, fzJ};
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        Qcons(p.I) -= h * div_jflux(F, p);
      });
}

// Fill cell q = Q/s and psi_E = Psi_E/s everywhere before AsterX_Resistive_Fluxes
// stencil-reads them across CarpetX tile boundaries.
extern "C" void AsterX_Resistive_PrepareChargeFlux(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_PrepareChargeFlux;
  DECLARE_CCTK_PARAMETERS;
  const vec<GF3D2<const CCTK_REAL>, dim> gf_beta{betax, betay, betaz};
  const smat<GF3D2<const CCTK_REAL>, dim> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const bool ho = use_ho_fv;
  const int mio = metric_order(); // gpu4 E2 (S3)
  grid.loop_all_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const CCTK_REAL s = cell_metric(alp, gf_beta, gf_g, p, mio).sqrtg;
        Jccx(p.I) = (ho ? cgf(Qcons_pv) : cgf(Qcons))(p.I) / s;
        Jccy(p.I) = (ho ? cgf(psiE_pv) : cgf(psiE))(p.I) / s;
        Jccz(p.I) = 0;
      });
}

} // namespace AsterX

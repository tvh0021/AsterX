#ifndef ASTERX_RESISTIVE_GRID_HXX
#define ASTERX_RESISTIVE_GRID_HXX

// Grid-side helpers of the schedule routines: the cell-centred metric3, the graded
// atmosphere of the ideal con2prim (con2prim.cxx:84-140, IdealGas branch set) and the
// stage counters reported in the RESISTIVE-COUNTERS line.

#include <loop_device.hxx>

#include <AMReX_Arena.H>
#include <AMReX_GpuAtomic.H>

#include <algorithm>
#include <cmath>

#include "aster_utils.hxx"
#include "resistive_flux.hxx"
#include "resistive_types.hxx"

namespace AsterX {
namespace Resistive {

// metric3 at the cell centre p from vertex-centred ADMBaseX fields (calc_avg_v2c, as the
// ideal con2prim and prim2con). mio = metric_order() (gpu4 E2, S3): 4 interpolates the
// ten components with the 4-point stencil (2nd order in the outermost ghost layer and
// where the 3-metric is not positive definite); any other value is the v1 8-vertex mean.
template <typename T>
CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline metric3
cell_metric(const Loop::GF3D2<T> &alp, const vec<Loop::GF3D2<T>, 3> &beta,
            const smat<Loop::GF3D2<T>, 3> &g, const Loop::PointDesc &p, const int mio = 2) {
  using AsterUtils::calc_metric_v2c;
  const AsterUtils::metric_pt<CCTK_REAL> c =
      mio == 4 ? calc_metric_v2c<4>(alp, beta, g, p) : calc_metric_v2c<2>(alp, beta, g, p);
  const CCTK_REAL detg = Arith::calc_det(c.g);
  return {c.alp, c.beta, c.g, Arith::calc_inv(c.g, detg), std::sqrt(detg)};
}

// Graded atmosphere of the ideal con2prim at radius r (con2prim.cxx:84-140).
template <typename EOS1, typename EOS3>
CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline atmosphere
graded_atmosphere(const EOS1 *eos_1p, const EOS3 *eos_3p, CCTK_REAL r,
                  CCTK_REAL r_atmo, CCTK_REAL rho_abs_min, CCTK_REAL n_rho_atmo,
                  bool thermal_eos_atmo, bool use_press_atmo, CCTK_REAL p_atmo,
                  CCTK_REAL n_press_atmo, CCTK_REAL t_atmo, CCTK_REAL n_temp_atmo,
                  CCTK_REAL Ye_atmo, CCTK_REAL atmo_tol) {
  const CCTK_REAL fall = r > r_atmo ? r_atmo / r : 1;
  const CCTK_REAL rho = std::max(eos_3p->rgrho.min,
                                 rho_abs_min * (r > r_atmo ? std::pow(fall, n_rho_atmo) : 1));
  CCTK_REAL press, eps, temp;
  if (thermal_eos_atmo && use_press_atmo) {
    press = std::max(eos_3p->press_from_rho_temp_ye(rho, eos_3p->rgtemp.min, Ye_atmo),
                     p_atmo * (r > r_atmo ? std::pow(fall, n_press_atmo) : 1));
    eps = eos_3p->eps_from_rho_press_ye(rho, press, Ye_atmo);
    temp = eos_3p->temp_from_rho_eps_ye(rho, eps, Ye_atmo);
  } else {
    temp = thermal_eos_atmo
               ? t_atmo * (r > r_atmo ? std::pow(fall, n_temp_atmo) : 1)
               : eos_1p->temp_from_gm1(eos_1p->gm1_from_rho(rho));
    temp = std::max(eos_3p->rgtemp.min, temp);
    eps = eos_3p->eps_from_rho_temp_ye(rho, temp, Ye_atmo);
    press = thermal_eos_atmo ? eos_3p->press_from_rho_temp_ye(rho, temp, Ye_atmo)
                             : eos_3p->press_from_rho_eps_ye(rho, eps, Ye_atmo);
  }
  return atmosphere(rho, eps, Ye_atmo, press, temp,
                    eos_3p->kappa_from_rho_eps_ye(rho, eps, Ye_atmo),
                    rho * (1 + atmo_tol));
}

// Densitized conserved state of (pv, E, B) (a7), (a8): D = s rho W, tau = s u - D,
// S_i = s S_i, B = s B, E = s E; Q = Psi_E = 0 on the derived path.
CCTK_HOST CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline face_state
cons_state(const metric3 &m, const prim_vars &pv, const em_state &em) {
  const em_split sp = total_stress_energy(m, pv, em);
  const CCTK_REAL D = m.sqrtg * pv.rho * pv.w_lor;
  return face_state{D, m.sqrtg * sp.u - D, m.sqrtg * sp.S_lo, m.sqrtg * em.B,
                    m.sqrtg * em.E, 0, 0};
}

// N values in device-accessible memory, process-local, zero at first; one array per Tag type.
template <typename Tag, typename T, int N> T *device_slots() {
  static T *const slots = [] {
    T *const p = static_cast<T *>(amrex::The_Managed_Arena()->alloc(N * sizeof(T)));
    std::fill(p, p + N, T(0));
    return p;
  }();
  return slots;
}

// Stage counters, process-local, in device-accessible memory: [0] cells flagged by the
// stage solve, [1] adjusted con2prim outcomes, [2] cap hits (a stage solve whose last
// Newton attempt used resistive_imp_max_iter iterations). Kernels add with atomics::Add;
// report_counters (collective) reduces, prints and resets them and returns the flagged count.
enum counter : int { cnt_flagged = 0, cnt_adjusted = 1, cnt_cap_hits = 2, n_counters = 3 };
inline CCTK_INT *stage_counters() { return device_slots<counter, CCTK_INT, n_counters>(); }
long long report_counters(int it, int stage, int after_repair);

// resistive_step_flagged holds, for the stages of the current step, 2^m if stage m flagged the
// cell, plus held_shift * 2^m if the cell then took the state of the solve at held pressure
// (implicit_stage_hold). A held stage has both bits.
constexpr int held_shift = 256;
// Number of cells that took the held state at the current stage, cells under a finer level
// included. Process-local; report_counters reduces it, prints it (RESISTIVE-HELD, only if not
// zero) and resets it.
struct held_tag {};
inline CCTK_INT *held_counter() { return device_slots<held_tag, CCTK_INT, 1>(); }

// GPU: amrex::Gpu::Atomic. CPU: this AMReX has no AMREX_USE_OMP, so its host Add, Max and Min are
// plain updates, but CarpetX loops run on OpenMP threads, so the host atomics are needed. Same
// signatures and return values.
#ifdef AMREX_USE_GPU
namespace atomics = amrex::Gpu::Atomic;
#else
namespace atomics {
template <typename T, typename F> inline T update(T *const p, const F &f) {
  T old;
#pragma omp critical(resistive_atomics)
  {
    old = *p;
    *p = f(old);
  }
  return old;
}
template <typename T> inline T Add(T *const p, const T v) {
  return update(p, [v](const T old) { return old + v; });
}
template <typename T> inline T Max(T *const p, const T v) {
  return update(p, [v](const T old) { return std::max(old, v); });
}
template <typename T> inline T Min(T *const p, const T v) {
  return update(p, [v](const T old) { return std::min(old, v); });
}
} // namespace atomics
#endif

} // namespace Resistive
} // namespace AsterX

#endif // ASTERX_RESISTIVE_GRID_HXX

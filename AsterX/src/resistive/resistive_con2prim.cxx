// Primitive recovery of the resistive mode at the stored electric field (d1)-(d3), its outer
// boundary conditions, and the cells it has to visit after an implicit solve.

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <algorithm>
#include <vector>

#include "../hofv_options.hxx"
#include "../sync.hxx"
#include "covered_cells.hxx"
#include "resistive_state.hxx"

namespace AsterX {
using namespace Loop;
using namespace Resistive;

// First kernel caps Palenzuela at few iterations with no RePrimAnd fallback so slow cells do not
// stretch every warp; the second kernel finishes only the open cells with zero device waits.
static void recover_cells(const GridDescBaseDevice &grid, const state_fields &st, const bool save,
                          const bool all_cells, const bool ho, const small_boxes &sb) {
  vect<int, dim> lo, hi;
  grid.box_int<1, 1, 1>(grid.nghostzones, lo, hi);
  amrex::Gpu::AsyncVector<vect<int, dim>> list(prod(grid.tmax - grid.tmin));
  amrex::Gpu::AsyncVector<int> count(1);
  vect<int, dim> *const open = list.data();
  int *const nopen = count.data();
  amrex::ParallelFor(1, [=] CCTK_DEVICE(const int) CCTK_ATTRIBUTE_ALWAYS_INLINE { *nopen = 0; });
  const int few = std::min(12, st.max_iter);
  grid.loop_all_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        if (!all_cells && !(ho && all(p.I >= lo && p.I < hi)) &&
            !is_covered(sb.ptr ? sb.ptr : sb.box, sb.n, p.I))
          st.save(p);
        else if (!st.recover<true>(p, st.load(p), nullptr, save, true, few))
          open[atomics::Add(nopen, 1)] = p.I;
      });
  const int nwork = std::max(1, int(list.size()) / 4);
  amrex::ParallelFor(nwork, [=] CCTK_DEVICE(const int tid) CCTK_ATTRIBUTE_ALWAYS_INLINE {
    for (int i = tid, m = *nopen; i < m; i += nwork) {
      const PointDesc p =
          grid.point_desc({true, true, true}, open[i], 0, {}, {}, {}, lo, hi, lo, hi);
      st.recover(p, st.load(p), nullptr, save);
    }
  });
}

state_fields Resistive::read_state(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_Con2Prim;
  DECLARE_CCTK_PARAMETERS;
  using GFc = GF3D2<const CCTK_REAL>;
  const bool ho = use_ho_fv;
  return state_fields{
      alp, aster_mask_vc, {betax, betay, betaz}, {gxx, gxy, gxz, gyy, gyz, gzz},
      ho ? vec<GFc, 7>{dens_pv, momx_pv, momy_pv, momz_pv, tau_pv, DYe_pv, DEnt_pv}
         : vec<GFc, 7>{dens, momx, momy, momz, tau, DYe, DEnt},
      ho ? vec<GFc, 3>{dEx_pv, dEy_pv, dEz_pv} : vec<GFc, 3>{dEx, dEy, dEz},
      {dBx, dBy, dBz}, {rho, eps, Ye, press, temperature, entropy},
      {saved_rho, saved_eps, saved_Ye, saved_velx, saved_vely, saved_velz},
      {w_lorentz, B_norm, b2small, volform}, {velx, vely, velz}, {Bvecx, Bvecy, Bvecz},
      {Evecx, Evecy, Evecz}, {zvec_x, zvec_y, zvec_z}, {svec_x, svec_y, svec_z},
      aster_mask_cc, con2prim_flag, resistive_c2p_outcome,
      EOSX::global_eos_1p_poly, EOSX::global_eos_3p_ig, stage_counters(),
      metric_order(), int(max_iter),
      bool(use_mask), bool(excise), bool(thermal_eos_atmo), bool(use_press_atmo),
      alp_thresh, r_atmo, rho_abs_min, n_rho_atmo, p_atmo, n_press_atmo, t_atmo, n_temp_atmo,
      Ye_atmo, atmo_tol, rho_BH, eps_BH, vwlim_BH,
      excised_drift_limit(resistive_excised_drift_vw, vw_lim), vw_lim, c2p_tol};
}

// Right after a restart (stage index -1) saved_prims keeps the values of the checkpoint: the next
// implicit solve starts from them, as it does in a run that was not interrupted.
// One loop with the whole search: on a GPU the two kernels of recover_cells took longer here than
// one in runs with an evolved spacetime or with many slow cells.
extern "C" void AsterX_Resistive_Con2Prim(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_Con2Prim;
  const bool save = *resistive_imex_stage >= 0;
  const state_fields st = read_state(CCTK_PASS_CTOC);
  grid.loop_all_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        st.recover(p, st.load(p), nullptr, save);
      });
}

// After an implicit solve and the exchange of E: the cells whose primitives are not those of the
// stored field. At second order the exchange took their field from another level: the ghosts
// beyond a refinement boundary and the cells under a finer level. At fourth order these ghosts
// and all interior cells, since the point values of E come from the averages again. All other
// ghosts get the primitives of their owner, or of the boundary condition, from
// AsterX_Resistive_ApplyOuterBC.
// A ghost whose recovery fails keeps the exchanged saved_prims, those of the state before the
// solve. The other cells save the solved state only here, after that exchange.
extern "C" void AsterX_Resistive_Con2PrimSolved(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_Con2PrimSolved;
  DECLARE_CCTK_PARAMETERS;
  std::vector<amrex::Box> boxes = refinement_ghost_boxes(grid);
  if (!use_ho_fv) {
    const std::vector<amrex::Box> covered = covered_boxes(grid);
    boxes.insert(boxes.end(), covered.begin(), covered.end());
  }
  const int n = int(boxes.size());
  const amrex::Gpu::AsyncArray<amrex::Box> array(boxes.data(), n > small_boxes::cap ? n : 0);
  small_boxes sb{n, {}, array.data()};
  if (!array.data())
    std::copy(boxes.begin(), boxes.end(), sb.box);
  recover_cells(grid, read_state(CCTK_PASS_CTOC), true, false, use_ho_fv, sb);
}

extern "C" void AsterX_Resistive_ApplyOuterBC(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;
  static const std::vector<int> recovered = {
      CCTK_GroupIndex("HydroBaseX::rho"),
      CCTK_GroupIndex("HydroBaseX::vel"),
      CCTK_GroupIndex("HydroBaseX::eps"),
      CCTK_GroupIndex("HydroBaseX::press"),
      CCTK_GroupIndex("HydroBaseX::Bvec"),
      CCTK_GroupIndex("HydroBaseX::temperature"),
      CCTK_GroupIndex("HydroBaseX::entropy"),
      CCTK_GroupIndex("HydroBaseX::Ye"),
      CCTK_GroupIndex("AsterX::zvec"),
      CCTK_GroupIndex("AsterX::svec"),
      CCTK_GroupIndex("AsterX::Evec")};
  static const std::vector<int> face_B = {CCTK_GroupIndex("AsterX::dBx_stag"),
                                          CCTK_GroupIndex("AsterX::dBy_stag"),
                                          CCTK_GroupIndex("AsterX::dBz_stag")};
  // This edge electric field also reads the ghosts beyond a refinement boundary.
  if (keep_local_edge_E())
    SyncAllGhosts(recovered);
  else
    ApplyOuterBC(CCTK_PASS_CTOC, recovered);
  // At fourth order the conversion to point values has done this.
  if (!use_ho_fv)
    ApplyOuterBC(CCTK_PASS_CTOC, face_B);
}

} // namespace AsterX

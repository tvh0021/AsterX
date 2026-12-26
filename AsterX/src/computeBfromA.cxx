#include <loop_device.hxx>

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <array>
#include <string>

#include "hofv_options.hxx"
#include "aster_utils.hxx"
#include "hofv_ghost_sync.hxx"

#include "../../../CarpetX/CarpetX/src/schedule.hxx"

struct metric {
  CCTK_REAL gxx, gxy, gxz, gyy, gyz, gzz;
};

namespace AsterX {
using namespace Loop;
using namespace Arith;
using namespace AsterUtils;

namespace {
// gpu4 S1. Periodic directions, as CarpetX sets them
// (driver.cxx: periodic && periodic_<d>). CarpetX sets cctk_bbox on periodic
// faces too, so loop_bnd also visits periodic ghosts; S1 leaves the points
// that are ghosts only across periodic faces to AsterX_CommIndicator and
// AsterX_DecdBstagIter, as in v1.
vect<bool, dim> faceB_periodic_dirs() {
  static const char *const names[dim] = {"periodic_x", "periodic_y",
                                         "periodic_z"};
  int type;
  const bool periodic = *static_cast<const CCTK_INT *>(
      CCTK_ParameterGet("periodic", "CarpetX", &type));
  vect<bool, dim> per;
  for (int d = 0; d < dim; ++d)
    per[d] = periodic && *static_cast<const CCTK_INT *>(
                             CCTK_ParameterGet(names[d], "CarpetX", &type));
  return per;
}

// True if p lies in the ghosts of at least one non-periodic outer face.
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline bool
faceB_physical_ghost(const PointDesc &p, const vect<bool, dim> &per) {
  for (int d = 0; d < dim; ++d)
    if (p.NI[d] != 0 && !per[d])
      return true;
  return false;
}

// gpu4 S1: point value of face-B component dir at an outer ghost in the
// outermost layer of a transverse (cell-centred) direction, where the centred
// transverse Laplacian leaves the array. That direction uses the one-sided
// second difference 2f0 - 5f1 + 4f2 - f3 (O(h^2) in f'', so O(h^4) in the
// correction). Returns false, leaving the value alone, if p is not outermost in
// any transverse direction. The caller passes only points in a physical outer
// ghost zone, which no sync reaches, so every outermost transverse direction is
// one-sided, including one that ends at an inter-process or periodic face
// (NI[d] == 0), as in hofv_ghost.hxx outer_stencil. Port of W7 fix-v2
// (.scratch/rv1/w7-outer).
template <int dir>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline bool
faceB_pv_outermost(const GF3D2<const CCTK_REAL> &gf,
                   const GF3D2<const CCTK_REAL> &gf_fa,
                   const GF3D2<const CCTK_REAL> &gf_am, const PointDesc &p,
                   const vect<int, dim> &lsh, CCTK_REAL &result) {
  constexpr CCTK_REAL one_over_24 = CCTK_REAL(1) / CCTK_REAL(24);
  bool outermost = false;
  CCTK_REAL lap = 0;
  for (int d = 0; d < dim; ++d) {
    if (d == dir)
      continue;
    // Cell-centred in d: indices 0 .. lsh[d] - 2
    const bool at_edge = p.I[d] == 0 || p.I[d] == lsh[d] - 2;
    if (at_edge) {
      outermost = true;
      const int s = p.I[d] == 0 ? 1 : -1;
      const vect<int, dim> I1 = p.I + s * p.DI[d];
      const vect<int, dim> I2 = I1 + s * p.DI[d];
      const vect<int, dim> I3 = I2 + s * p.DI[d];
      lap += 2 * gf(p.I) - 5 * gf(I1) + 4 * gf(I2) - gf(I3);
    } else {
      lap += gf(p.I - p.DI[d]) - 2 * gf(p.I) + gf(p.I + p.DI[d]);
    }
  }
  if (!outermost)
    return false;
  result = gf_fa(p.I) - gf_am(p.I) * one_over_24 * lap;
  return true;
}
} // namespace

namespace {
// Refined levels (hofv_refinement()): point values of the staggered field on the whole
// level, replacing what ComputeStaggeredPointValB left in each local array. A
// coarse-fine ghost that no box owns lies in the outermost layer of one box and
// inside the array of its neighbour, so a choice of stencil from the local
// bounds depends on the box layout. Here each transverse second difference of
// the previous iterate is taken centred wherever some box of the level holds
// both neighbours, and every box gets that value; the one-sided difference
// 2 f0 - 5 f1 + 4 f2 - f3 remains only where no box can apply the centred one.
// Without this a coarse-fine ghost would keep its face average, which differs
// from the point value by h^2 lap(B)/24. The conversion itself is Eq. (21) of
// Berta et al., arXiv:2310.11831. Two things are ours, with no published rule
// found: the one-sided difference in ghosts, and the preference for a centred
// one from another box. The second follows the one owner per physical ghost of
// hofv_ghost_sync.cxx.
void refined_stag_point_values() {
  // A named level type, not auto: nvcc refuses a device lambda inside a
  // generic lambda.
  using LevelData = CarpetX::GHExt::PatchData::LevelData;
  static const char *const comps[dim] = {"x", "y", "z"};
  for (int dir = 0; dir < dim; ++dir) {
    const std::string c = comps[dir];
    const int gi_pv = CCTK_GroupIndex(("AsterX::dB" + c + "_stag").c_str());
    const int gi_fa = CCTK_GroupIndex(("AsterX::dB" + c + "_stag_fa").c_str());
    const int gi_a = CCTK_GroupIndex(("AsterX::a_" + c + "face").c_str());
    // the previous iterate, set by AsterX_SetdBstagnMinus1
    const int prev = CCTK_VarIndex(("AsterX::amax_" + c + "face").c_str()) -
                     CCTK_FirstVarIndexI(gi_a);
    CarpetX::active_levels->loop_serially([&](LevelData &leveldata) {
      if (leveldata.level == 0)
        return;
      amrex::MultiFab &pv = *leveldata.groupdata.at(gi_pv)->mfab.at(0);
      const amrex::MultiFab &fa = *leveldata.groupdata.at(gi_fa)->mfab.at(0);
      const amrex::MultiFab &a = *leveldata.groupdata.at(gi_a)->mfab.at(0);
      const amrex::Periodicity period = CarpetX::ghext->patchdata
                                            .at(leveldata.patch)
                                            .amrcore->Geom(leveldata.level)
                                            .periodicity();
      const amrex::IntVect ng = pv.nGrowVect();

      // sum of the two transverse second differences
      amrex::MultiFab lap(pv.boxArray(), pv.DistributionMap(), 1, ng);
      lap.setVal(0);
      for (int d = 0; d < dim; ++d) {
        if (d == dir)
          continue;
        amrex::MultiFab d2(pv.boxArray(), pv.DistributionMap(), 1, ng);
        const amrex::IntVect e = amrex::IntVect::TheDimensionVector(d);
        for (amrex::MFIter mfi(d2); mfi.isValid(); ++mfi) {
          const amrex::Box box = mfi.fabbox();
          const int lo = box.smallEnd(d), hi = box.bigEnd(d);
          const auto f = a.const_array(mfi);
          const auto out = d2.array(mfi);
          amrex::ParallelFor(
              box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                const amrex::IntVect I(i, j, k);
                if (I[d] == lo || I[d] == hi) {
                  const amrex::IntVect s = I[d] == lo ? e : -e;
                  out(I) = 2 * f(I, prev) - 5 * f(I + s, prev) +
                           4 * f(I + s + s, prev) - f(I + s + s + s, prev);
                } else {
                  out(I) =
                      f(I - e, prev) - 2 * f(I, prev) + f(I + e, prev);
                }
              });
        }
        CarpetX::synchronize();

        // The boxes of the centred values: all ghosts but the outermost layer
        // in d. Where several hold a point, they hold the same value.
        amrex::IntVect grow = ng;
        grow[d] -= 1;
        amrex::BoxList boxes(pv.ixType());
        for (int n = 0; n < pv.boxArray().size(); ++n)
          boxes.push_back(amrex::grow(pv.boxArray()[n], grow));
        amrex::MultiFab centred(amrex::BoxArray(std::move(boxes)),
                                pv.DistributionMap(), 1, 0);
        for (amrex::MFIter mfi(centred); mfi.isValid(); ++mfi) {
          const auto src = d2.const_array(mfi.index());
          const auto dst = centred.array(mfi);
          amrex::ParallelFor(
              mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                dst(i, j, k) = src(i, j, k);
              });
        }
        CarpetX::synchronize();
        d2.ParallelCopy(centred, 0, 0, 1, amrex::IntVect(0), ng, period);
        amrex::MultiFab::Add(lap, d2, 0, 0, 1, ng);
      }

      for (amrex::MFIter mfi(pv); mfi.isValid(); ++mfi) {
        const auto out = pv.array(mfi);
        const auto avg = fa.const_array(mfi);
        const auto l = lap.const_array(mfi);
        amrex::ParallelFor(
            mfi.fabbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
              out(i, j, k) = avg(i, j, k) - l(i, j, k) / 24;
            });
      }
      CarpetX::synchronize();
    });
  }
}
} // namespace

template <int dir> void InitFaceAvgB(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_InitFaceAvgB;
  DECLARE_CCTK_PARAMETERS;

  static_assert(dir >= 0 && dir < 3, "");

  constexpr array<int, dim> face_centred = {!(dir == 0), !(dir == 1),
                                            !(dir == 2)};
  grid.loop_all_device<face_centred[0], face_centred[1], face_centred[2]>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        if (dir == 0) {
          dBx_stag_fa(p.I) = 0.0;
        } else if (dir == 1) {
          dBy_stag_fa(p.I) = 0.0;
        } else if (dir == 2) {
          dBz_stag_fa(p.I) = 0.0;
        }
      });
}

template <int dir> void ComputeStaggeredFaceAvgB(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_ComputeAvgdBstagFromAvgA;
  DECLARE_CCTK_PARAMETERS;

  static_assert(dir >= 0 && dir < 3, "");

  constexpr array<int, dim> face_centred = {!(dir == 0), !(dir == 1),
                                            !(dir == 2)};
  grid.loop_all_device<face_centred[0], face_centred[1], face_centred[2]>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        if (dir == 0) {
          /* <dB>x is curl(<A>) at (i-1/2,j,k) */
          dBx_stag_fa(p.I) = calc_fd_forward_midpoint<1>(Avec_z, p, 2) -
                             calc_fd_forward_midpoint<2>(Avec_y, p, 2);
          // Also init PV, will be overwritten in interior
          dBx_stag(p.I) = dBx_stag_fa(p.I);
        } else if (dir == 1) {
          /* <dB>y is curl(<A>) at (i,j-1/2,k) */
          dBy_stag_fa(p.I) = calc_fd_forward_midpoint<2>(Avec_x, p, 2) -
                             calc_fd_forward_midpoint<0>(Avec_z, p, 2);
          dBy_stag(p.I) = dBy_stag_fa(p.I);
        } else if (dir == 2) {
          /* <dB>z is curl(<A>) at (i,j,z-1/2) */
          dBz_stag_fa(p.I) = calc_fd_forward_midpoint<0>(Avec_y, p, 2) -
                             calc_fd_forward_midpoint<1>(Avec_x, p, 2);
          dBz_stag(p.I) = dBz_stag_fa(p.I);
        }
      });
}

template <int dir> void ComputeStaggeredB(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_ComputedBstagFromA;
  DECLARE_CCTK_PARAMETERS;

  static_assert(dir >= 0 && dir < 3, "");

  constexpr array<int, dim> face_centred = {!(dir == 0), !(dir == 1),
                                            !(dir == 2)};

  // Fill every point at second order first. The high-order stencil below
  // overwrites all points except the outer nloop layers, which keep the
  // second-order values. This avoids loop_outer_n_device, which does not reach
  // ghost points that lie outside the interior in a tangential direction.
  grid.loop_all_device<face_centred[0], face_centred[1], face_centred[2]>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        if (dir == 0) {
          /* dBx is curl(A) at (i-1/2,j,k) */
          dBx_stag(p.I) = calc_fd_forward_midpoint<1>(Avec_z, p, 2) -
                          calc_fd_forward_midpoint<2>(Avec_y, p, 2);
        } else if (dir == 1) {
          /* dBy is curl(A) at (i,j-1/2,k) */
          dBy_stag(p.I) = calc_fd_forward_midpoint<2>(Avec_x, p, 2) -
                          calc_fd_forward_midpoint<0>(Avec_z, p, 2);
        } else if (dir == 2) {
          /* dBz is curl(A) at (i,j,z-1/2) */
          dBz_stag(p.I) = calc_fd_forward_midpoint<0>(Avec_y, p, 2) -
                          calc_fd_forward_midpoint<1>(Avec_x, p, 2);
        }
      });

  const int nloop = (mag_correction_order - 2) / 2;
  if (nloop != 0) {
    grid.loop_allmn_device<face_centred[0], face_centred[1], face_centred[2]>(
        grid.nghostzones, nloop,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          if (dir == 0) {
            dBx_stag(p.I) =
                calc_fd_forward_midpoint<1>(Avec_z, p, mag_correction_order) -
                calc_fd_forward_midpoint<2>(Avec_y, p, mag_correction_order);
          } else if (dir == 1) {
            dBy_stag(p.I) =
                calc_fd_forward_midpoint<2>(Avec_x, p, mag_correction_order) -
                calc_fd_forward_midpoint<0>(Avec_z, p, mag_correction_order);
          } else if (dir == 2) {
            dBz_stag(p.I) =
                calc_fd_forward_midpoint<0>(Avec_y, p, mag_correction_order) -
                calc_fd_forward_midpoint<1>(Avec_x, p, mag_correction_order);
          }
        });
  }
}

template <int dir> void SetStagIndicator(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_SetStagIndicator;
  DECLARE_CCTK_PARAMETERS;

  constexpr array<int, dim> face_centred = {!(dir == 0), !(dir == 1),
                                            !(dir == 2)};

  // Clear the whole indicator, then mark the interior. This gives the outer
  // points zero without relying on a driver-specific outer-loop operation.
  grid.loop_all_device<face_centred[0], face_centred[1], face_centred[2]>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        // Temporarily use a_i GF as helper
        if (dir == 0) {
          amin_xface(p.I) = 0.0;
        } else if (dir == 1) {
          amin_yface(p.I) = 0.0;
        } else if (dir == 2) {
          amin_zface(p.I) = 0.0;
        }
      });
  grid.loop_int_device<face_centred[0], face_centred[1], face_centred[2]>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        if (dir == 0) {
          amin_xface(p.I) = 1.0;
        } else if (dir == 1) {
          amin_yface(p.I) = 1.0;
        } else if (dir == 2) {
          amin_zface(p.I) = 1.0;
        }
      });

  // gpu4 S1: also mark the physical outer ghosts, as the fluid and E point-
  // value solves do. Unmarked, they keep the face average, an O(h^2) point
  // error that the reconstruction and the upwind-CT jumps read next to the
  // boundary (W7 REPORT sections 3, 8). Inter-process and periodic ghosts are
  // set by AsterX_CommIndicator.
  if (resistive_ho()) {
    const vect<bool, dim> per = faceB_periodic_dirs();
    grid.loop_bnd_device<face_centred[0], face_centred[1], face_centred[2]>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          if (!faceB_physical_ghost(p, per))
            return;
          if (dir == 0) {
            amin_xface(p.I) = 1.0;
          } else if (dir == 1) {
            amin_yface(p.I) = 1.0;
          } else if (dir == 2) {
            amin_zface(p.I) = 1.0;
          }
        });
  }
}

template <int dir> void SetdBstagnMinus1(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_SetdBstagnMinus1;
  DECLARE_CCTK_PARAMETERS;

  constexpr array<int, dim> face_centred = {!(dir == 0), !(dir == 1),
                                            !(dir == 2)};

  if (*dBstag_pv_iter == n_dBstagpv_iters) {
    grid.loop_all_device<face_centred[0], face_centred[1], face_centred[2]>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          // Temporarily use a_i GF as helper
          if (dir == 0) {
            amax_xface(p.I) = dBx_stag_fa(p.I);
          } else if (dir == 1) {
            amax_yface(p.I) = dBy_stag_fa(p.I);
          } else if (dir == 2) {
            amax_zface(p.I) = dBz_stag_fa(p.I);
          }
        });
  } else {
    grid.loop_all_device<face_centred[0], face_centred[1], face_centred[2]>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          if (dir == 0) {
            amax_xface(p.I) = dBx_stag(p.I);
          } else if (dir == 1) {
            amax_yface(p.I) = dBy_stag(p.I);
          } else if (dir == 2) {
            amax_zface(p.I) = dBz_stag(p.I);
          }
        });
  }
}

template <int dir> void ComputeStaggeredPointValB(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_ComputedBstagIter;
  DECLARE_CCTK_PARAMETERS;

  static_assert(dir >= 0 && dir < 3, "");

  constexpr array<int, dim> face_centred = {!(dir == 0), !(dir == 1),
                                            !(dir == 2)};

  // The perpendicular Laplacian has no stencil in the outermost layer, which
  // keeps the face average.
  grid.loop_all_device<face_centred[0], face_centred[1], face_centred[2]>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        if (dir == 0) {
          dBx_stag(p.I) = dBx_stag_fa(p.I);
        } else if (dir == 1) {
          dBy_stag(p.I) = dBy_stag_fa(p.I);
        } else if (dir == 2) {
          dBz_stag(p.I) = dBz_stag_fa(p.I);
        }
      });

  constexpr CCTK_REAL one_over_24 = CCTK_REAL(1) / CCTK_REAL(24);
  grid.loop_imix_allmn_device<face_centred[0], face_centred[1], face_centred[2]>(
      grid.nghostzones, 1,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        if (dir == 0) {
          dBx_stag(p.I) = dBx_stag_fa(p.I) - amin_xface(p.I) * one_over_24 *
                                                 laplace_perp<0>(amax_xface, p);
        } else if (dir == 1) {
          dBy_stag(p.I) = dBy_stag_fa(p.I) - amin_yface(p.I) * one_over_24 *
                                                 laplace_perp<1>(amax_yface, p);
        } else if (dir == 2) {
          dBz_stag(p.I) = dBz_stag_fa(p.I) - amin_zface(p.I) * one_over_24 *
                                                 laplace_perp<2>(amax_zface, p);
        }
      });

  // gpu4 S1: physical outer ghosts in the outermost layer of a transverse
  // direction, which the loop above leaves as face averages. With these, all
  // ghost layers of every face-B component hold point values.
  if (resistive_ho()) {
    const vect<bool, dim> per = faceB_periodic_dirs();
    const vect<int, dim> lsh = grid.lsh;
    grid.loop_bnd_device<face_centred[0], face_centred[1], face_centred[2]>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          if (!faceB_physical_ghost(p, per))
            return;
          CCTK_REAL v;
          if (dir == 0) {
            if (faceB_pv_outermost<dir>(amax_xface, dBx_stag_fa, amin_xface, p,
                                        lsh, v))
              dBx_stag(p.I) = v;
          } else if (dir == 1) {
            if (faceB_pv_outermost<dir>(amax_yface, dBy_stag_fa, amin_yface, p,
                                        lsh, v))
              dBy_stag(p.I) = v;
          } else if (dir == 2) {
            if (faceB_pv_outermost<dir>(amax_zface, dBz_stag_fa, amin_zface, p,
                                        lsh, v))
              dBz_stag(p.I) = v;
          }
        });
  }
}

extern "C" void AsterX_InitFaceAvgB(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_InitFaceAvgB;
  DECLARE_CCTK_PARAMETERS;

  InitFaceAvgB<0>(cctkGH);
  InitFaceAvgB<1>(cctkGH);
  InitFaceAvgB<2>(cctkGH);
}

extern "C" void AsterX_ComputedBstagFromA(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_ComputedBstagFromA;
  DECLARE_CCTK_PARAMETERS;

  ComputeStaggeredB<0>(cctkGH);
  ComputeStaggeredB<1>(cctkGH);
  ComputeStaggeredB<2>(cctkGH);
}

/* Point Value dBstag Calculation */
extern "C" void AsterX_ComputeAvgdBstagFromAvgA(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_ComputeAvgdBstagFromAvgA;
  DECLARE_CCTK_PARAMETERS;

  ComputeStaggeredFaceAvgB<0>(cctkGH);
  ComputeStaggeredFaceAvgB<1>(cctkGH);
  ComputeStaggeredFaceAvgB<2>(cctkGH);
}

extern "C" void AsterX_SetStagIndicator(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_SetStagIndicator;
  DECLARE_CCTK_PARAMETERS;

  SetStagIndicator<0>(cctkGH);
  SetStagIndicator<1>(cctkGH);
  SetStagIndicator<2>(cctkGH);
}

extern "C" void AsterX_CommIndicator(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_CommIndicator;
  DECLARE_CCTK_PARAMETERS;

  // Exchange amin_*face (component 1 of a_*face) across same-level neighbor
  // boxes and periodic wraparound WITHOUT applying physical outer boundary
  // conditions. Calling SyncGroupsByDirIGhostOnly would invoke FillPatch_Sync
  // and extrapolate 1.0 into physical outer ghosts, defeating the indicator
  // (Bug A1 / HOFV-BC-001). Single-patch only (matching FillGhostsFromNeighbours
  // in sync.cxx; multipatch would require inter-patch interpolation).
  static const std::vector<int> groups = {CCTK_GroupIndex("AsterX::a_xface"),
                                          CCTK_GroupIndex("AsterX::a_yface"),
                                          CCTK_GroupIndex("AsterX::a_zface")};
  assert(CarpetX::active_levels);
  assert(CarpetX::ghext->num_patches() == 1);
  for (const int gi : groups) {
    CarpetX::active_levels->loop_serially([&](auto &restrict leveldata) {
      auto &restrict groupdata = *leveldata.groupdata.at(gi);
      assert(!groupdata.mfab.empty());
      const auto &geom = CarpetX::ghext->patchdata.at(leveldata.patch)
                             .amrcore->Geom(leveldata.level);
      auto &mfab = *groupdata.mfab.at(0);
      assert(mfab.nComp() >= 2);
      mfab.FillBoundary(1, 1, mfab.nGrowVect(), geom.periodicity());
    });
  }
  CarpetX::synchronize();
}

extern "C" void AsterX_SetdBstagIter(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_SetdBstagIter;
  DECLARE_CCTK_PARAMETERS;

  *dBstag_pv_iter = n_dBstagpv_iters;

  // gpu4 S-ghost: the face averages seed the first pass, so their physical
  // ghosts must not depend on the box layout either.
  if (resistive_ho() && HofvGhost::has_boundary_strip()) {
    static const std::vector<int> averages = {
        CCTK_GroupIndex("AsterX::dBx_stag_fa"),
        CCTK_GroupIndex("AsterX::dBy_stag_fa"),
        CCTK_GroupIndex("AsterX::dBz_stag_fa")};
    HofvGhost::exchange_boundary_strip(averages);
  }
}

extern "C" void AsterX_SetdBstagnMinus1(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_SetdBstagnMinus1;
  DECLARE_CCTK_PARAMETERS;

  SetdBstagnMinus1<0>(cctkGH);
  SetdBstagnMinus1<1>(cctkGH);
  SetdBstagnMinus1<2>(cctkGH);
}

extern "C" void AsterX_ComputedBstagIter(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_ComputedBstagIter;
  DECLARE_CCTK_PARAMETERS;

  ComputeStaggeredPointValB<0>(cctkGH);
  ComputeStaggeredPointValB<1>(cctkGH);
  ComputeStaggeredPointValB<2>(cctkGH);
}

extern "C" void AsterX_DecdBstagIter(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_DecdBstagIter;
  DECLARE_CCTK_PARAMETERS;

  *dBstag_pv_iter -= 1;

  if (hofv_refinement())
    refined_stag_point_values();

  static const std::vector<int> groups = {
      CCTK_GroupIndex("AsterX::dBx_stag"),
      CCTK_GroupIndex("AsterX::dBy_stag"),
      CCTK_GroupIndex("AsterX::dBz_stag")};
  int minghosts =
      min(cctk_nghostzones[0], min(cctk_nghostzones[1], cctk_nghostzones[2]));
  if (*dBstag_pv_iter == 0 ||
      ((n_dBstagpv_iters - *dBstag_pv_iter) % minghosts == 0)) {
    SyncGroupsByDirIGhostOnly(cctkGH, groups.size(), groups.data(), nullptr);
  } else {
    // Keep physical outer and symmetry ghosts consistent with the current
    // deconvolved iterate without extra MPI communication. Leaving physical
    // ghosts frozen at dB_stag_fa injects an O(h^2) transverse jump into
    // laplace_perp at boundary-adjacent interior faces (Bug A2 / HOFV-ORDER-001).
    assert(CarpetX::active_levels);
    for (const int gi : groups) {
      CarpetX::active_levels->loop_serially([&](auto &restrict leveldata) {
        auto &restrict groupdata = *leveldata.groupdata.at(gi);
        assert(!groupdata.mfab.empty());
        groupdata.apply_boundary_conditions(*groupdata.mfab.at(0));
      });
    }
    CarpetX::synchronize();
  }

  // gpu4 S-ghost: after every pass, including the last one, which the
  // face-to-centre interpolation and the reconstruction read, give each
  // physical ghost the value of its owning box. The next pass then reads the
  // same physical ghosts for every box layout.
  if (resistive_ho() && HofvGhost::has_boundary_strip())
    HofvGhost::exchange_boundary_strip(groups);
}
/* End Point Value dBstag Calculation */

// Fall back to 2nd order interpolation from faces to cell centers if requested
extern "C" void AsterX_ComputedBFromdBstag(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_ComputedBFromdBstag;
  DECLARE_CCTK_PARAMETERS;

  // Second order everywhere, so the outer boundary is defined. Then overwrite
  // all points whose high-order stencil fits.
  grid.loop_all_device<1, 1, 1>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        dBx(p.I) = calc_avg_f2c(dBx_stag, p, 0, 2);
        dBy(p.I) = calc_avg_f2c(dBy_stag, p, 1, 2);
        dBz(p.I) = calc_avg_f2c(dBz_stag, p, 2, 2);
      });

  const int interp_order = use_ho_fv ? 4 : mag_correction_order;
  const int nloop = (interp_order - 2) / 2;
  if (nloop != 0) {
    grid.loop_allmn_device<1, 1, 1>(
        grid.nghostzones, nloop,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ordL =
              ((LOflag(p.I) > 0.0) && shock_Bstag_fallback) ? 2 : interp_order;
          dBx(p.I) = calc_avg_f2c(dBx_stag, p, 0, ordL);
          dBy(p.I) = calc_avg_f2c(dBy_stag, p, 1, ordL);
          dBz(p.I) = calc_avg_f2c(dBz_stag, p, 2, ordL);
        });
  }
}

// gpu4 S-ghost: the face-to-centre interpolation keeps second order in the
// outermost layer of the local array, which in a physical ghost can lie inside
// the valid tangential range of a neighbouring box. Give those points the
// owner's value. Scheduled only in fourth-order resistive runs.
extern "C" void AsterX_SyncPhysicaldB(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;

  if (resistive_ho() && HofvGhost::has_boundary_strip()) {
    static const std::vector<int> groups = {CCTK_GroupIndex("AsterX::dB")};
    HofvGhost::exchange_boundary_strip(groups);
  }
}

extern "C" void AsterX_ComputeBFromdB(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_ComputeBFromdB;
  DECLARE_CCTK_PARAMETERS;

  const int mio = metric_order(); // gpu4 E2 (S3)
  const smat<GF3D2<const CCTK_REAL>, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  grid.loop_all_device<1, 1, 1>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        /* Interpolate metric terms from vertices to center */
        metric g;
        if (mio == 4) {
          // gpu4 E2 (S3): 4-point vertex-to-centre interpolation.
          const smat<CCTK_REAL, 3> g4 = calc_gamma_v2c<4>(gf_g, p);
          g.gxx = g4(0, 0);
          g.gxy = g4(0, 1);
          g.gxz = g4(0, 2);
          g.gyy = g4(1, 1);
          g.gyz = g4(1, 2);
          g.gzz = g4(2, 2);
        } else {
          g.gxx = calc_avg_v2c(gxx, p);
          g.gxy = calc_avg_v2c(gxy, p);
          g.gxz = calc_avg_v2c(gxz, p);
          g.gyy = calc_avg_v2c(gyy, p);
          g.gyz = calc_avg_v2c(gyz, p);
          g.gzz = calc_avg_v2c(gzz, p);
        }

        /* Determinant of spatial metric */
        const smat<CCTK_REAL, 3> gmat{g.gxx, g.gxy, g.gxz, g.gyy, g.gyz, g.gzz};
        const CCTK_REAL sqrt_detg = sqrt(calc_det(gmat));

        /* Second order interpolation of staggered B components to cell center
         */
        Bvecx(p.I) = dBx(p.I) / sqrt_detg;
        Bvecy(p.I) = dBy(p.I) / sqrt_detg;
        Bvecz(p.I) = dBz(p.I) / sqrt_detg;
      });
}

} // namespace AsterX

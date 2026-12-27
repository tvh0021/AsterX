// Total (fluid and electromagnetic) T_{mu nu} (a7, a10) at the vertices, for TmunuBaseX.

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <loop_device.hxx>

#include <cmath>

#include "aster_utils.hxx"
#include "resistive_em.hxx"
#include "resistive_rhs.hxx"

namespace AsterX {
using namespace Loop;
using namespace Arith;
using namespace AsterUtils;
using namespace Resistive;

template <int ORDER, bool use_v> static void add_tmunu(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_Tmunu;
  const vec<GFc, 3> gf_u = use_v ? vec<GFc, 3>{velx, vely, velz}
                                 : vec<GFc, 3>{zvec_x, zvec_y, zvec_z};
  vect<int, dim> lo, hi;
  grid.box_int<0, 0, 0>(grid.nghostzones, lo, hi);
  loop_rows(lo, hi, [=] CCTK_DEVICE(const row_point &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
    // cells around the vertex: calc_avg_c2v in one pass
    const row_point q{{}, p.I - 1};
    const auto avg = [&](const GFc &gf) ARITH_INLINE {
      if constexpr (ORDER == 4)
        return interp4_detail::interp4<true, true, true>(gf, q);
      else
        return interp4_detail::interp2<true, true, true>(gf, q);
    };
    const smat<CCTK_REAL, 3> g{gxx(p.I), gxy(p.I), gxz(p.I), gyy(p.I), gyz(p.I), gzz(p.I)};
    const CCTK_REAL det = calc_det(g);
    const metric3 m{alp(p.I),
                    {betax(p.I), betay(p.I), betaz(p.I)},
                    {g(0, 0), g(0, 1), g(0, 2), g(1, 1), g(1, 2), g(2, 2)},
                    calc_inv(g, det),
                    std::sqrt(det)};
    const vec<CCTK_REAL, 3> u{avg(gf_u(0)), avg(gf_u(1)), avg(gf_u(2))};
    const CCTK_REAL u2 = dot3(m, u, u);
    const CCTK_REAL W = use_v ? 1 / std::sqrt(1 - u2) : std::sqrt(1 + u2);
    const vec<CCTK_REAL, 3> v = (use_v ? 1 : 1 / W) * u;
    const vec<CCTK_REAL, 3> B{avg(Bvecx), avg(Bvecy), avg(Bvecz)};
    const vec<CCTK_REAL, 3> E{avg(Evecx), avg(Evecy), avg(Evecz)};
    const smat<CCTK_REAL, 4> T = total_tmunu_lo(
        m, prim_vars(avg(rho), avg(eps), 0, avg(press), 0, 0, v, W, B), {E, B});
    eTtt(p.I) += T(0, 0);
    eTtx(p.I) += T(0, 1);
    eTty(p.I) += T(0, 2);
    eTtz(p.I) += T(0, 3);
    eTxx(p.I) += T(1, 1);
    eTxy(p.I) += T(1, 2);
    eTxz(p.I) += T(1, 3);
    eTyy(p.I) += T(2, 2);
    eTyz(p.I) += T(2, 3);
    eTzz(p.I) += T(3, 3);
  });
}

extern "C" void AsterX_Resistive_Tmunu(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;
  const bool use_v = CCTK_EQUALS(recon_type, "v_vec");
  if (tmunu_interp_order == 4)
    use_v ? add_tmunu<4, true>(CCTK_PASS_CTOC) : add_tmunu<4, false>(CCTK_PASS_CTOC);
  else
    use_v ? add_tmunu<2, true>(CCTK_PASS_CTOC) : add_tmunu<2, false>(CCTK_PASS_CTOC);
}

} // namespace AsterX

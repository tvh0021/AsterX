// Face fluxes of resistive runs: the light-cone HLL flux (a11) of the fluid, E and, with an
// evolved charge, Q and Psi_E, from reconstructed primitives, E and staggered B. The magnetic
// flux is formed only where flux-CT reads it (!upwind_edges()).

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <loop_device.hxx>

#include <algorithm>
#include <array>
#include <cmath>

#include "../hofv_options.hxx"
#include "resistive_c2p.hxx"
#include "resistive_flux.hxx"
#include "resistive_rhs.hxx"
#include "setup_eos.hxx"

namespace AsterX {
using namespace Loop;
using namespace Arith;
using namespace AsterUtils;
using namespace EOSX;
using namespace Resistive;
using ReconX::reconstruct;
using ReconX::reconstruct_params_t;
using ReconX::reconstruction_t;

namespace {

enum class velocity_var { v, z, s };

using sides = std::array<CCTK_REAL, 2>; // left and right state of a face

// Reconstructed variables of a face
enum { RHO, ENTROPY, YE, HEAT, U, B = U + 3, E = B + 2, CHARGE = E + 3, PSI, NVARS };
template <int n> using face_states = std::array<sides, n>;

// All fluxes of one face. The passive scalars ride on the D flux, F(D X) = F_D X per side;
// psihat is the face value of psi_E in the GLM part of the E flux.
struct all_fluxes {
  face_state F;
  CCTK_REAL DEnt, DYe, psihat;
};

CCTK_DEVICE CCTK_ATTRIBUTE_ALWAYS_INLINE inline all_fluxes
light_cone_flux(const int dir, const metric3 &m, const CCTK_REAL ap, const CCTK_REAL am,
                const prim_vars &pL, const prim_vars &pR, const vec<CCTK_REAL, 3> &EL,
                const vec<CCTK_REAL, 3> &ER, const sides &q, const sides &psi) {
  face_state UL, UR;
  const face_state FL =
      physical_flux(dir, m, pL, em_state{EL, pL.Bvec}, q[0], m.sqrtg * psi[0], UL);
  const face_state FR =
      physical_flux(dir, m, pR, em_state{ER, pR.Bvec}, q[1], m.sqrtg * psi[1], UR);
  const hll_solver hll(ap, am);
  const CCTK_REAL zero = 0;
  return {hll_flux(FL, FR, UL, UR, -am, ap),
          hll(FL.D * pL.entropy, FR.D * pR.entropy, UL.D * pL.entropy, UR.D * pR.entropy),
          hll(FL.D * pL.Ye, FR.D * pR.Ye, UL.D * pL.Ye, UR.D * pR.Ye),
          hll(psi[0], psi[1], zero, zero)};
}

// Not inlined: a kernel with one copy of every method per call would take minutes to compile.
CCTK_DEVICE CCTK_ATTRIBUTE_NOINLINE sides
reconstruct_any(const GFc &gf, const PointDesc &p, const reconstruction_t method, const int d,
                const bool is_rho, const bool is_press, const GFc &press, const GFc &vel_d,
                const reconstruct_params_t &rp) {
  return reconstruct(gf, p, method, d, is_rho, is_press, press, vel_d, rp);
}

// Tile scratch: nonzero on the faces that may need the low order.
struct redo_mask {
  GF3D5layout layout;
  GF3D5<CCTK_REAL> flag;
};

// R >= 0, a method of with_scheme: every face at high order, and the mask is set.
// R = -1: the faces of the mask, or all of them if `all`, with any method, the low-order
// fallbacks and the positivity limiter. ORDER: of the metric interpolation.
template <int d, int R, int ORDER, bool evolved, typename EOS>
void face_fluxes(CCTK_ARGUMENTS, const EOS *eos_3p, const velocity_var vel_var,
                 const redo_mask &redo, const bool all) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_Fluxes;
  DECLARE_CCTK_PARAMETERS;
  constexpr int j = (d + 1) % 3, k = (d + 2) % 3;
  constexpr int nvars = evolved ? int(NVARS) : int(CHARGE);

  const vec<GFc, 3> gf_beta{betax, betay, betaz};
  const smat<GFc, 3> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
  const vec<GFc, 3> gf_vel{velx, vely, velz};
  const vec<GFc, 3> gf_z{zvec_x, zvec_y, zvec_z};
  const vec<GFc, 3> gf_s{svec_x, svec_y, svec_z};
  const vec<GFc, 3> gf_u = vel_var == velocity_var::v   ? gf_vel
                           : vel_var == velocity_var::z ? gf_z
                                                        : gf_s;
  const vec<GFc, 3> gf_B{Bvecx, Bvecy, Bvecz};
  const vec<GFc, 3> gf_E{Evecx, Evecy, Evecz};
  const vec<GFc, 3> gf_mom{momx, momy, momz};
  const GFc gf_dB = vec<GFc, 3>{dBx_stag, dBy_stag, dBz_stag}(d);
  const GFc gf_dB_fa = vec<GFc, 3>{dBx_stag_fa, dBy_stag_fa, dBz_stag_fa}(d);
  // AsterX_Resistive_PrepareChargeFlux: q and psi_E of every cell
  const GFc gf_q(Jccx.layout, Jccx.ptr);
  const GFc gf_psi(Jccy.layout, Jccy.ptr);
  const GFc gf_heat = reconstruct_with_temperature ? temperature : press;
  const std::array<GFc, NVARS> vars{rho,     entropy, Ye,      gf_heat, gf_u(0), gf_u(1), gf_u(2),
                                    gf_B(j), gf_B(k), gf_E(0), gf_E(1), gf_E(2), gf_q,    gf_psi};

  using GF = GF3D2<CCTK_REAL>;
  const std::array<GF, 7> out = std::array<std::array<GF, 7>, 3>{
      {{fxdens, fxmomx, fxmomy, fxmomz, fxtau, fxDYe, fxDEnt},
       {fydens, fymomx, fymomy, fymomz, fytau, fyDYe, fyDEnt},
       {fzdens, fzmomx, fzmomy, fzmomz, fztau, fzDYe, fzDEnt}}}[d];
  const vec<GF, 3> out_B =
      vec<vec<GF, 3>, 3>{{fxBx, fxBy, fxBz}, {fyBx, fyBy, fyBz}, {fzBx, fzBy, fzBz}}(d);
  const vec<GF, 3> out_E =
      vec<vec<GF, 3>, 3>{{fxEx, fxEy, fxEz}, {fyEx, fyEy, fyEz}, {fzEx, fzEy, fzEz}}(d);
  const GF out_Q = vec<GF, 3>{fxQ, fyQ, fzQ}(d);
  const GF out_psi = vec<GF, 3>{fxPsiE, fyPsiE, fzPsiE}(d);
  // Jflux is free in ODESolvers_RHS: it carries psihat to AsterX_Resistive_ChargeRHS.
  const GF out_psihat = vec<GF, 3>{fxJ, fyJ, fzJ}(d);
  const GF out_ap = vec<GF, 3>{amax_xface, amax_yface, amax_zface}(d);
  const GF out_am = vec<GF, 3>{amin_xface, amin_yface, amin_zface}(d);
  const GF vbar_j = vec<GF, 3>{vbar_y_xface, vbar_z_yface, vbar_x_zface}(d);
  const GF vbar_k = vec<GF, 3>{vbar_z_xface, vbar_x_yface, vbar_y_zface}(d);

  const reconstruct_params_t rp = recon_params();
  const reconstruction_t method = recon_method(reconstruction_method);
  const reconstruction_t rec_LO = recon_method(loworder_method);
  const bool fallback = shock_recon_fallback;
  const bool averaged_B = use_ho_fv && shock_Bstag_fallback;
  const bool magnetic = !upwind_edges();
  const bool limiter = use_pplim;
  // Constants in the kernels that vectorize, see AsterX_Resistive_Fluxes
  const bool use_temp = R < 0 && reconstruct_with_temperature;
  const bool from_v = R < 0 && vel_var == velocity_var::v;
  const bool from_z = R >= 0 || vel_var == velocity_var::z;
  const CCTK_REAL v_max = vw_lim / std::sqrt(1 + vw_lim * vw_lim);
  const CCTK_REAL rho_atm_max = std::max(CCTK_REAL(eos_3p->rgrho.min), CCTK_REAL(rho_abs_min));

  // Graded atmosphere density of the cell on side f, at most rho_atm_max.
  const auto rho_atmosphere = [=] CCTK_DEVICE(const PointDesc &p, const int f) {
    CCTK_REAL r2 = 0;
    for (int a = 0; a < 3; ++a)
      r2 += pow2(p.X[a] + (a == d ? (f - CCTK_REAL(0.5)) * p.DX[d] : 0));
    const CCTK_REAL r = std::sqrt(r2);
    const CCTK_REAL fall = r > r_atmo ? std::pow(r_atmo / r, n_rho_atmo) : CCTK_REAL(1);
    return std::max(CCTK_REAL(eos_3p->rgrho.min), rho_abs_min * fall);
  };
  const auto flagged = [=] CCTK_DEVICE(const vect<int, dim> &I) CCTK_ATTRIBUTE_ALWAYS_INLINE {
    return (LOflag(I) > 0) | (LOflag(I - vect<int, dim>::unit(d)) > 0);
  };
  // v^2, z^2 or s^2 of side f
  const auto square = [=] CCTK_DEVICE(const metric3 &m, const face_states<nvars> &s,
                                      const int f) CCTK_ATTRIBUTE_ALWAYS_INLINE {
    const vec<CCTK_REAL, 3> u{s[U][f], s[U + 1][f], s[U + 2][f]};
    return dot3(m, u, u);
  };

  const auto flux_of = [=] CCTK_DEVICE(const vect<int, dim> &I, const metric3 &m,
                                       const face_states<nvars> &s, const CCTK_REAL ap,
                                       const CCTK_REAL am) CCTK_ATTRIBUTE_ALWAYS_INLINE {
    // Normal B from the staggered field: the face average where the shock detector takes
    // the flux at low order, so that div B = 0 holds in the flux stencil.
    const CCTK_REAL B_point = gf_dB(I), B_mean = gf_dB_fa(I);
    const CCTK_REAL B_n = (averaged_B & flagged(I) ? B_mean : B_point) / m.sqrtg;
    const auto prims = [&](const int f) CCTK_ATTRIBUTE_ALWAYS_INLINE {
      prim_vars P;
      P.rho = s[RHO][f];
      P.entropy = s[ENTROPY][f];
      P.Ye = s[YE][f];
      const CCTK_REAL h = s[HEAT][f];
      const CCTK_REAL p_T = eos_3p->press_from_rho_temp_ye(P.rho, h, P.Ye);
      const CCTK_REAL eps_T = eos_3p->eps_from_rho_temp_ye(P.rho, h, P.Ye);
      const CCTK_REAL eps_p = eos_3p->eps_from_rho_press_ye(P.rho, h, P.Ye);
      P.press = use_temp ? p_T : h;
      P.eps = use_temp ? eps_T : eps_p;
      // from u = v (below v_max), z = W v or s = rho h W^2 v
      const CCTK_REAL u2 = square(m, s, f), rhoh = P.rho + P.rho * P.eps + P.press;
      const CCTK_REAL v2 = std::fmin(u2, v_max * v_max), v_scale = std::sqrt(v2 / u2);
      const CCTK_REAL W_v = 1 / std::sqrt(1 - v2), W_z = std::sqrt(1 + u2);
      const CCTK_REAL W_s = std::sqrt(
          CCTK_REAL(0.5) + std::sqrt(CCTK_REAL(0.25) + u2 / rhoh / rhoh));
      const CCTK_REAL f_v = u2 > v2 ? v_scale : CCTK_REAL(1), f_s = 1 / (W_s * W_s * rhoh);
      P.w_lor = from_v ? W_v : from_z ? W_z : W_s;
      const CCTK_REAL scale = from_v ? f_v : from_z ? 1 / W_z : f_s;
      P.vel = scale * vec<CCTK_REAL, 3>{s[U][f], s[U + 1][f], s[U + 2][f]};
      P.Bvec(d) = B_n;
      P.Bvec(j) = s[B][f];
      P.Bvec(k) = s[B + 1][f];
      return P;
    };
    const vec<CCTK_REAL, 3> E_L{s[E][0], s[E + 1][0], s[E + 2][0]};
    const vec<CCTK_REAL, 3> E_R{s[E][1], s[E + 1][1], s[E + 2][1]};
    const sides zero{0, 0};
    return light_cone_flux(d, m, ap, am, prims(0), prims(1), E_L, E_R,
                           evolved ? s[nvars - 2] : zero, evolved ? s[nvars - 1] : zero);
  };
  const auto write = [=] CCTK_DEVICE(const vect<int, dim> &I, const all_fluxes &H,
                                     const CCTK_REAL ap, const CCTK_REAL am)
                         CCTK_ATTRIBUTE_ALWAYS_INLINE {
    out[0](I) = H.F.D;
    out[1](I) = H.F.S_lo(0);
    out[2](I) = H.F.S_lo(1);
    out[3](I) = H.F.S_lo(2);
    out[4](I) = H.F.tau;
    out[5](I) = H.DYe;
    out[6](I) = H.DEnt;
    out_E(0)(I) = H.F.Econs(0);
    out_E(1)(I) = H.F.Econs(1);
    out_E(2)(I) = H.F.Econs(2);
    if constexpr (evolved) {
      out_Q(I) = H.F.Q;
      out_psi(I) = H.F.psiE;
      out_psihat(I) = H.psihat;
    }
    // The edges read the light-cone bounds as one-sided speeds.
    out_ap(I) = ap;
    out_am(I) = am;
  };

  // Faces that are read: the interior ones, one more layer along the face (edge field and
  // transverse Laplacian) and the stencil of hydro_correction_order across it. Others are zero.
  vect<int, dim> all_min, all_max, lo, hi, tile_lo, tile_hi;
  grid.template domain_boxes<d != 0, d != 1, d != 2>(grid.nghostzones, all_min, all_max, lo, hi);
  grid.template box_all<d != 0, d != 1, d != 2>(grid.nghostzones, tile_lo, tile_hi);
  const int across = use_ho_fv ? 0 : (hydro_correction_order - 2) / 2;
  for (int a = 0; a < 3; ++a) {
    lo[a] = std::max(lo[a] - (a == d ? across : 1), tile_lo[a]);
    hi[a] = std::min(hi[a] + (a == d ? across : 1), tile_hi[a]);
  }

  const GF3D5layout layout = redo.layout;
  const GF3D5<CCTK_REAL> mask = redo.flag;
  if constexpr (R >= 0) {
    loop_rows(lo, hi, [=] CCTK_DEVICE(const row_point &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
      const metric3 m = face_metric<d, ORDER>(alp, gf_beta, gf_g, p);
      const auto lam = lightcone_speeds(d, m);
      const CCTK_REAL ap = std::fmax(lam[1], CCTK_REAL(0)), am = std::fmax(-lam[0], CCTK_REAL(0));
      const auto states = [&](const int n) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        return sweep<R>(vars[n], p.I, p.DI[d], rp);
      };
      const face_states<nvars> s = array_of(std::make_index_sequence<nvars>(), states);
      write(p.I, flux_of(p.I, m, s, ap, am), ap, am);
      const auto suspect = [&](const int f) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        return (s[RHO][f] <= rho_atm_max * recon_thresh) | (s[ENTROPY][f] <= 0) |
               (s[HEAT][f] <= 0);
      };
      mask(layout, p.I) = (fallback & flagged(p.I)) | suspect(0) | suspect(1);
    });
    return;
  }

  grid.template loop_all_device<d != 0, d != 1, d != 2>(
      grid.nghostzones, [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        vbar_j(p.I) = 0; // read by the ideal upwind CT only
        vbar_k(p.I) = 0;
        for (int a = 0; a < 3; ++a)
          out_B(a)(p.I) = 0;
        if (any(p.I < lo) || any(p.I >= hi)) {
          const vec<CCTK_REAL, 3> o{0, 0, 0}; // vec{} would be NaN
          write(p.I, {{0, 0, o, o, o, 0, 0}, 0, 0, 0}, 0, 0);
          return;
        }
        const bool again = all || mask(layout, p.I) != 0;
        if (!(again || limiter || magnetic))
          return;

        // Thermodynamic state. Every face of a flagged cell is reconstructed at low order
        // (Berta et al., arXiv:2310.11831, sec. 3.4), and so is a face with an unphysical
        // state. If that fails too, the face takes the clamped cell values.
        const vect<int, dim> Im = p.I - p.DI[d];
        const metric3 m = face_metric<d, ORDER>(alp, gf_beta, gf_g, p);
        bool low = again && fallback && flagged(p.I);
        face_states<nvars> s;
        const auto recon = [&](const int first, const int last) {
          for (int n = first; n < last; ++n)
            s[n] = reconstruct_any(vars[n], p, low ? rec_LO : method, d, n == RHO,
                               n == RHO || (n == HEAT && !use_temp), press, gf_vel(d), rp);
        };
        const auto unphysical = [&]() {
          bool bad = false;
          for (int f = 0; f < 2; ++f)
            bad = bad || s[ENTROPY][f] <= 0 || s[HEAT][f] <= 0 ||
                  (s[RHO][f] <= rho_atm_max * recon_thresh &&
                   s[RHO][f] <= rho_atmosphere(p, f) * recon_thresh);
          return bad;
        };
        recon(RHO, U);
        if (!low && unphysical()) {
          low = true;
          recon(RHO, U);
        }
        if (low && unphysical()) {
          for (int f = 0; f < 2; ++f) {
            const vect<int, dim> &I = f ? p.I : Im;
            const CCTK_REAL rho_f = std::max(rho(I), rho_atmosphere(p, f));
            const CCTK_REAL Ye_f = std::min(std::max(Ye(I), CCTK_REAL(eos_3p->rgye.min)),
                                            CCTK_REAL(eos_3p->rgye.max));
            CCTK_REAL heat = gf_heat(I);
            if (use_temp) {
              if (heat <= 0 || heat < eos_3p->rgtemp.min)
                heat = std::max(CCTK_REAL(eos_3p->rgtemp.min), t_atmo);
            } else if (heat <= 0) {
              CCTK_REAL eps_floor = std::max(
                  CCTK_REAL(eos_3p->range_eps_from_rho_ye(rho_f, Ye_f).min), eps_atmo);
              heat = std::max(eos_3p->press_from_rho_eps_ye(rho_f, eps_floor, Ye_f),
                              CCTK_REAL(0));
            }
            s[RHO][f] = rho_f;
            s[ENTROPY][f] = std::max(entropy(I), CCTK_REAL(0));
            s[YE][f] = Ye_f;
            s[HEAT][f] = heat;
          }
        }
        recon(U, nvars);
        if (from_v && !low &&
            (square(m, s, 0) >= v_max * v_max || square(m, s, 1) >= v_max * v_max)) {
          low = true;
          recon(U, U + 3);
        }

        const auto lam = lightcone_speeds(d, m);
        const CCTK_REAL ap = std::fmax(lam[1], CCTK_REAL(0));
        const CCTK_REAL am = std::fmax(-lam[0], CCTK_REAL(0));
        all_fluxes H = flux_of(p.I, m, s, ap, am);

        // Positivity limiter: blend with the first-order flux so that the update of either
        // cell keeps D above the atmosphere and the fluid admissible (d2) at fixed E and B.
        // Off between two atmosphere cells, which a graded atmosphere would trigger.
        const auto in_atmosphere = [&](const vect<int, dim> &I, const int f) {
          return rho(I) <= rho_atmosphere(p, f) * (1 + atmo_tol);
        };
        if (limiter && !(in_atmosphere(Im, 0) && in_atmosphere(p.I, 1))) {
          const auto cell = [&](const vect<int, dim> &I) {
            // v and W from W v^i with the face metric: |v| < 1 for any metric, while
            // 1 / sqrt(1 - v^2) of the cell velocity is NaN where the face metric gives
            // v^2 >= 1 (steep metric gradients near a horizon).
            const vec<CCTK_REAL, 3> z{gf_z(0)(I), gf_z(1)(I), gf_z(2)(I)};
            const CCTK_REAL w = std::sqrt(1 + dot3(m, z, z));
            return prim_vars(rho(I), eps(I), Ye(I), press(I), temperature(I), entropy(I), z / w,
                             w, {gf_B(0)(I), gf_B(1)(I), gf_B(2)(I)});
          };
          const auto E_at = [&](const vect<int, dim> &I) {
            return vec<CCTK_REAL, 3>{gf_E(0)(I), gf_E(1)(I), gf_E(2)(I)};
          };
          const all_fluxes L = light_cone_flux(
              d, m, ap, am, cell(Im), cell(p.I), E_at(Im), E_at(p.I),
              evolved ? sides{gf_q(Im), gf_q(p.I)} : sides{0, 0},
              evolved ? sides{gf_psi(Im), gf_psi(p.I)} : sides{0, 0});
          CCTK_REAL theta = 1;
          for (int f = 0; f < 2; ++f) {
            const vect<int, dim> &I = f ? p.I : Im;
            PointDesc c = p;
            c.I = I;
            metric3 mc;
            mc.glo = calc_gamma_v2c<ORDER>(gf_g, c);
            const CCTK_REAL det = calc_det(mc.glo);
            mc.gup = calc_inv(mc.glo, det);
            mc.sqrtg = std::sqrt(det);
            const CCTK_REAL h = (f ? 6 : -6) * CCTK_DELTA_TIME / p.DX[d];
            const CCTK_REAL D_min = mc.sqrtg * rho_atmosphere(p, f);
            const CCTK_REAL D_H = dens(I) + h * H.F.D, D_L = dens(I) + h * L.F.D;
            if (D_H < D_min)
              theta = std::min(theta, std::max(CCTK_REAL(0), (D_L - D_min) / (D_L - D_H)));
            const vec<CCTK_REAL, 3> Bc{gf_B(0)(I), gf_B(1)(I), gf_B(2)(I)};
            const auto admissible = [&](const CCTK_REAL t) {
              const auto mix = [&](const CCTK_REAL l, const CCTK_REAL u) {
                return h * ((1 - t) * l + t * u);
              };
              const CCTK_REAL D = (dens(I) + mix(L.F.D, H.F.D)) / mc.sqrtg;
              const vec<CCTK_REAL, 3> S([&](int a) ARITH_INLINE {
                return (gf_mom(a)(I) + mix(L.F.S_lo(a), H.F.S_lo(a))) / mc.sqrtg;
              });
              const vec<CCTK_REAL, 3> E([&](int a) ARITH_INLINE {
                return gf_E(a)(I) + mix(L.F.Econs(a), H.F.Econs(a)) / mc.sqrtg;
              });
              const CCTK_REAL U = (tau(I) + mix(L.F.tau, H.F.tau)) / mc.sqrtg + D -
                                  CCTK_REAL(0.5) * (dot3(mc, E, E) + dot3(mc, Bc, Bc));
              return fixedE_admissible(mc, D, U, S - cross_lo(mc, E, Bc));
            };
            if (!admissible(1)) {
              CCTK_REAL t = 0;
              if (admissible(0))
                for (CCTK_REAL step = 0.5; step > CCTK_REAL(1) / 512; step /= 2)
                  if (admissible(t + step))
                    t += step;
              theta = std::min(theta, t);
            }
          }
          const auto blend = [&](const auto &l, const auto &h) {
            return (1 - theta) * l + theta * h;
          };
          H = {{blend(L.F.D, H.F.D), blend(L.F.tau, H.F.tau), blend(L.F.S_lo, H.F.S_lo),
                blend(L.F.Bcons, H.F.Bcons), blend(L.F.Econs, H.F.Econs), blend(L.F.Q, H.F.Q),
                blend(L.F.psiE, H.F.psiE)},
               blend(L.DEnt, H.DEnt),
               blend(L.DYe, H.DYe),
               blend(L.psihat, H.psihat)};
        }
        write(p.I, H, ap, am);
        for (int a = 0; a < 3 && magnetic; ++a)
          out_B(a)(p.I) = a == d ? CCTK_REAL(0) : H.F.Bcons(a);
      });
}

} // namespace

extern "C" void AsterX_Resistive_Fluxes(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_Resistive_Fluxes;
  DECLARE_CCTK_PARAMETERS;
  const auto *const eos_3p = global_eos_3p_ig; // the resistive mode is IdealGas only
  const velocity_var u = CCTK_EQUALS(recon_type, "v_vec")   ? velocity_var::v
                         : CCTK_EQUALS(recon_type, "z_vec") ? velocity_var::z
                                                            : velocity_var::s;
  const int need = half_width(recon_method(reconstruction_method)) +
                   (use_ho_fv ? 0 : (hydro_correction_order - 2) / 2);
  for (int d = 0; d < dim; ++d)
    if (cctk_nghostzones[d] < need)
      CCTK_VERROR("AsterX: hydro_correction_order = %d with this reconstruction needs %d ghost "
                  "zones in direction %d, but the grid has %d. Increase CarpetX::ghost_size or "
                  "lower hydro_correction_order.",
                  int(hydro_correction_order), need, d, int(cctk_nghostzones[d]));
  const GF3D5layout layout(grid.tmin, grid.tmax);
  const GF3D5vector<CCTK_REAL> scratch(layout, 1);
  const redo_mask redo{layout, scratch(0)};
  const auto faces = [&](const auto dir, const auto R, const auto order, const auto evolved) {
    if (R.value >= 0)
      face_fluxes<dir.value, R.value, order.value, evolved.value>(CCTK_PASS_CTOC, eos_3p, u,
                                                                  redo, false);
    face_fluxes<dir.value, -1, order.value, evolved.value>(CCTK_PASS_CTOC, eos_3p, u, redo,
                                                           R.value < 0);
  };
  const auto all = [&](const auto... scheme) {
    faces(std::integral_constant<int, 0>(), scheme...);
    faces(std::integral_constant<int, 1>(), scheme...);
    faces(std::integral_constant<int, 2>(), scheme...);
  };
  // The kernels that vectorize take z = W v and the pressure.
  with_scheme(u != velocity_var::z || reconstruct_with_temperature,
              [&](const auto R, const auto order) {
                if (CCTK_EQUALS(resistive_charge_mode, "evolved"))
                  all(R, order, std::true_type());
                else
                  all(R, order, std::false_type());
              });
}

} // namespace AsterX

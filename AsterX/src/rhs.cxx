#include <array>
#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>
#include <loop_device.hxx>

#include "aster_utils.hxx"
#include "gauge_register.hxx"
#include "resistive/resistive_charge.hxx"
#include "resistive/resistive_fd.hxx"
#include "resistive/resistive_grid.hxx"
#include "resistive/resistive_sources.hxx"

namespace AsterX {
using namespace Loop;
using namespace Arith;
using namespace AsterUtils;

enum class vector_potential_gauge_t { algebraic, generalized_lorenz };

template <int i, vector_potential_gauge_t gauge>
void CalcRHSofAvec_impl(CCTK_ARGUMENTS, const int order, const bool hofv) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_RHS;

  const vec<GF3D2<const CCTK_REAL>, dim> gf_E{Ex, Ey, Ez};
  const vec<GF3D2<CCTK_REAL>, dim> gf_Avec_rhs{Avec_x_rhs, Avec_y_rhs,
                                               Avec_z_rhs};
  constexpr CCTK_REAL one_over_24 = CCTK_REAL(1)/CCTK_REAL(24);

  if constexpr (gauge == vector_potential_gauge_t::algebraic) {

    grid.loop_int_device<i == 0, i == 1, i == 2>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          if (hofv) {
            // Eq. (40) in https://arxiv.org/pdf/2310.11831
            gf_Avec_rhs(i)(p.I) = -(gf_E(i)(p.I) + one_over_24 * laplace_1d<i>(gf_E(i), p));
          } else {
            gf_Avec_rhs(i)(p.I) = -gf_E(i)(p.I);
          }
        });

  } else if constexpr (gauge == vector_potential_gauge_t::generalized_lorenz) {

    grid.loop_int_device<i == 0, i == 1, i == 2>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          if (hofv) {
            // Eq. (40) in https://arxiv.org/pdf/2310.11831.
            // Use the exact 2-point edge-averaged gradient (G_{i+1} - G_i)/h
            // so the 2-point Stokes curl in ComputeStaggeredFaceAvgB annihilates
            // the gauge term identically to round-off.
            gf_Avec_rhs(i)(p.I) =
                -(gf_E(i)(p.I) + one_over_24 * laplace_1d<i>(gf_E(i), p)) -
                calc_fd_forward_midpoint<i>(G, p, 2);
          } else {
            gf_Avec_rhs(i)(p.I) =
                -gf_E(i)(p.I) - calc_fd_forward_midpoint<i>(G, p, order);
          }
        });
  }
}

// Psi_rhs and IG_rhs share one vertex interior loop. IG is the nodal gauge
// register: it accumulates int G dt through the same RK combinations as Avec.
// IG_rhs is written on every call (ODESolvers checks the RHS interior of every
// rhs-tagged group after each ODESolvers_RHS); when the register is inactive
// it is 0, so IG stays a dead ledger and the run is unchanged.
template <vector_potential_gauge_t gauge>
void CalcRHSofPsi_impl(CCTK_ARGUMENTS, const CCTK_REAL damp_fac) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_RHS;

  const vec<GF3D2<const CCTK_REAL>, dim> gf_Fstag{Fx_stag, Fy_stag, Fz_stag};
  const vec<GF3D2<const CCTK_REAL>, dim> gf_beta{betax, betay, betaz};
  const vec<GF3D2<const CCTK_REAL>, dim> gf_Fbeta{Fbetax, Fbetay, Fbetaz};

  const bool register_active = gauge_register_active();

  if constexpr (gauge == vector_potential_gauge_t::algebraic) {
    // register_active is false in this gauge (G is not evolved).
    grid.loop_int_device<0, 0, 0>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          Psi_rhs(p.I) = 0.0;
          IG_rhs(p.I) = 0.0;
        });
  } else if constexpr (gauge == vector_potential_gauge_t::generalized_lorenz) {
    grid.loop_int_device<0, 0, 0>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          CCTK_REAL dF = 0.0;
          for (int i = 0; i < dim; i++) {
            dF += calc_fd_backward_midpoint(gf_Fstag(i), p, i) -
                  (gf_beta(i)(p.I) < 0
                       ? calc_fd2_v2v_oneside<-1>(gf_Fbeta(i), p, i)
                       : calc_fd2_v2v_oneside<+1>(gf_Fbeta(i), p, i));
          }
          Psi_rhs(p.I) = -dF - damp_fac * alp(p.I) * Psi(p.I);
          IG_rhs(p.I) = register_active ? G(p.I) : 0.0;
        });
  }
}

template <int i>
void CalcRHSofAvec(CCTK_ARGUMENTS, const vector_potential_gauge_t gauge,
                   const int order, const bool hofv) {
  switch (gauge) {
  case vector_potential_gauge_t::algebraic: {
    CalcRHSofAvec_impl<i, vector_potential_gauge_t::algebraic>(CCTK_PASS_CTOC,
                                                               order, hofv);
    break;
  }
  case vector_potential_gauge_t::generalized_lorenz: {
    CalcRHSofAvec_impl<i, vector_potential_gauge_t::generalized_lorenz>(
        CCTK_PASS_CTOC, order, hofv);
    break;
  }
  default:
    assert(0);
  }
}

void CalcRHSofPsi(CCTK_ARGUMENTS, const vector_potential_gauge_t gauge,
                  const CCTK_REAL damp_fac) {
  switch (gauge) {
  case vector_potential_gauge_t::algebraic: {
    CalcRHSofPsi_impl<vector_potential_gauge_t::algebraic>(CCTK_PASS_CTOC,
                                                           damp_fac);
    break;
  }
  case vector_potential_gauge_t::generalized_lorenz: {
    CalcRHSofPsi_impl<vector_potential_gauge_t::generalized_lorenz>(
        CCTK_PASS_CTOC, damp_fac);
  } break;
  default:
    assert(0);
  }
}

extern "C" void AsterX_RHS(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_RHS;
  DECLARE_CCTK_PARAMETERS;

  vector_potential_gauge_t gauge;
  if (CCTK_EQUALS(vector_potential_gauge, "algebraic"))
    gauge = vector_potential_gauge_t::algebraic;
  else if (CCTK_EQUALS(vector_potential_gauge, "generalized Lorenz"))
    gauge = vector_potential_gauge_t::generalized_lorenz;
  else
    CCTK_ERROR("Unknown value for parameter \"vector_potential_gauge\"");

  const vec<GF3D2<const CCTK_REAL>, dim> gf_fdens{fxdens, fydens, fzdens};
  const vec<GF3D2<const CCTK_REAL>, dim> gf_fDEnt{fxDEnt, fyDEnt, fzDEnt};
  const vec<GF3D2<const CCTK_REAL>, dim> gf_fmomx{fxmomx, fymomx, fzmomx};
  const vec<GF3D2<const CCTK_REAL>, dim> gf_fmomy{fxmomy, fymomy, fzmomy};
  const vec<GF3D2<const CCTK_REAL>, dim> gf_fmomz{fxmomz, fymomz, fzmomz};
  const vec<GF3D2<const CCTK_REAL>, dim> gf_ftau{fxtau, fytau, fztau};
  const vec<GF3D2<const CCTK_REAL>, dim> gf_fDYe{fxDYe, fyDYe, fzDYe};

  const auto calcupdate_hydro =
      [=] CCTK_DEVICE(const vec<GF3D2<const CCTK_REAL>, dim> &gf_fluxes,
                      const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        if (use_ho_fv) {
          vec<CCTK_REAL, 3> dfluxes{calc_FV_flux<0>(gf_fluxes(0), p, LOflag),
                                    calc_FV_flux<1>(gf_fluxes(1), p, LOflag),
                                    calc_FV_flux<2>(gf_fluxes(2), p, LOflag)};
          return -(dfluxes(0) + dfluxes(1) + dfluxes(2));
        }
        else {
          vec<CCTK_REAL, 3> dfluxes{calc_fd_forward_midpoint<0>(
                                        gf_fluxes(0), p, hydro_correction_order),
                                    calc_fd_forward_midpoint<1>(
                                        gf_fluxes(1), p, hydro_correction_order),
                                    calc_fd_forward_midpoint<2>(
                                        gf_fluxes(2), p, hydro_correction_order)};
          return -(dfluxes(0) + dfluxes(1) + dfluxes(2));
        }
      };

  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        densrhs(p.I) += calcupdate_hydro(gf_fdens, p);
        DEntrhs(p.I) += calcupdate_hydro(gf_fDEnt, p);
        momxrhs(p.I) += calcupdate_hydro(gf_fmomx, p);
        momyrhs(p.I) += calcupdate_hydro(gf_fmomy, p);
        momzrhs(p.I) += calcupdate_hydro(gf_fmomz, p);
        taurhs(p.I) += calcupdate_hydro(gf_ftau, p);
        DYe_rhs(p.I) += calcupdate_hydro(gf_fDYe, p);

        // Diagnostic only, save min(theta)
        // theta_tot(p.I) = 1.0;
        // for (int ii = 0; ii < 3; ii++)
        //   theta_tot(p.I) =
        //       min({theta_tot(p.I), theta_x(p.I), theta_x(p.I + p.DI[ii]),
        //            theta_y(p.I), theta_y(p.I + p.DI[ii]), theta_z(p.I),
        //            theta_z(p.I + p.DI[ii])});

#ifdef CCTK_DEBUG
        if (isnan(densrhs(p.I))) {
          printf("calcupdate = %f, ", calcupdate_hydro(gf_fdens, p));
          printf("densrhs = %f, gf_fdens = %f, %f, %f, %f, %f, %f \n",
                 densrhs(p.I), gf_fdens(0)(p.I), gf_fdens(1)(p.I),
                 gf_fdens(2)(p.I), gf_fdens(0)(p.I + p.DI[0]),
                 gf_fdens(1)(p.I + p.DI[1]), gf_fdens(2)(p.I + p.DI[2]));
        }
        assert(!isnan(densrhs(p.I)));
#endif
      });

  if (use_resistive) {
    // Derived charge (a3): dEvec_rhs = -D_k F_E^k - alpha v^i Q
    // - calE^k d_k beta^i, with Q = D^c(dEvec) from dc_face_2nd faces and d_k beta^i
    // from calc_fd_v2c<2>. The stiff term is implicit (c8). Evolved charge (a14-e,
    // a16-e): Q = Qcons, plus the GLM source S_{E,glm} = psi_E D_k M_f with M_f =
    // alpha_f s_f gamma_f^{k.} on CalcFlux's face metric, -D_k Qflux and the Psi_E equation.
    // Ediag split: -Ediag_fluxdiv + Ediag_glm = -D_k F_E + S_{E,glm}.
    using namespace Resistive;
    const bool evolved = CCTK_EQUALS(resistive_charge_mode, "evolved");
    const bool diag = resistive_charge_diag_arrays;
    const CCTK_REAL kappa_E = resistive_glm_kappa;
    const vec<GF3D2<const CCTK_REAL>, dim> gf_fQ{fxQ, fyQ, fzQ};
    const vec<GF3D2<const CCTK_REAL>, dim> gf_fPsiE{fxPsiE, fyPsiE, fzPsiE};
    const vec<GF3D2<const CCTK_REAL>, dim> gf_psihat{fxJ, fyJ, fzJ};
    const smat<GF3D2<const CCTK_REAL>, dim> gf_K{kxx, kxy, kxz, kyy, kyz, kzz};
    const vec<GF3D2<CCTK_REAL>, dim> gf_Efd{Ediag_fluxdivx, Ediag_fluxdivy, Ediag_fluxdivz};
    const vec<GF3D2<CCTK_REAL>, dim> gf_Eglm{Ediag_glmx, Ediag_glmy, Ediag_glmz};
    const vec<vec<GF3D2<const CCTK_REAL>, dim>, dim> gf_fE{
        {fxEx, fyEx, fzEx}, {fxEy, fyEy, fzEy}, {fxEz, fyEz, fzEz}};
    // HOFV (e1, e11): the explicit sources at the point values of the
    // cell and its six neighbours (derived Q from the masked faces of dEvec_pv, evolved Q and
    // Psi_E from Qcons_pv, psi_E_pv; calc_fd4_v2c_3d), then A_d; S_glm uses the masked face
    // metric and the point psi_E with no A_d.
    const bool ho = use_ho_fv, fb = shock_pv_fallback;
    // S19 (gpu4 D2, ledger K014(9)): hofv_source_quadrature = "pointwise" adds the
    // laplace_3d/24 product correction to the HOFV S_glm below; "product" keeps v1.
    const bool glm_pw = evolved && ho && CCTK_EQUALS(hofv_source_quadrature, "pointwise");
    const int mio = metric_interp_order; // gpu4 E2 (S3, S4)
    const bool mi4 = mio == 4;           // S12 (gpu4 E1)
    using GFc = GF3D2<const CCTK_REAL>;
    const vec<GFc, dim> gf_dE = ho ? vec<GFc, dim>{cgf(dEx_pv), cgf(dEy_pv), cgf(dEz_pv)}
                                      : vec<GFc, dim>{cgf(dEx), cgf(dEy), cgf(dEz)};
    const vec<GFc, dim> gf_L{Qface_low_x, Qface_low_y, Qface_low_z};
    const GFc gf_Q = ho ? cgf(Qcons_pv) : cgf(Qcons), gf_psi = ho ? cgf(psiE_pv) : cgf(psiE);
    const vec<GF3D2<const CCTK_REAL>, dim> gf_beta{betax, betay, betaz};
    const smat<GF3D2<const CCTK_REAL>, dim> gf_g{gxx, gxy, gxz, gyy, gyz, gzz};
    const vec<GF3D2<CCTK_REAL>, dim> gf_dErhs{dExrhs, dEyrhs, dEzrhs};
    grid.loop_int_device<1, 1, 1>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const metric3 m = cell_metric(alp, gf_beta, gf_g, p, mio);
          // Match CheckMeshBounds' vertex test: a cell is excised for psiE if any
          // corner is masked or falls below alp_thresh (which also implies mq.alp < alp_thresh).
          const auto is_excised = [&](const PointDesc &q) {
            if (!excise)
              return false;
            if (use_mask && calc_avg_v2c(aster_mask_vc, q) != CCTK_REAL(1))
              return true;
            if (alp_thresh > 0) {
              for (int dk = 0; dk < 2; ++dk)
                for (int dj = 0; dj < 2; ++dj)
                  for (int di = 0; di < 2; ++di)
                    if (alp(q.I + q.DI[0] * di + q.DI[1] * dj + q.DI[2] * dk) < alp_thresh)
                      return true;
            }
            return false;
          };
          // S_E (and S_Psi_E when evolved) at the cell J.
          const auto point_src = [&](const vect<int, dim> &J, CCTK_REAL &Spsi) {
            PointDesc q = p;
            q.I = J;
            const metric3 mq = cell_metric(alp, gf_beta, gf_g, q, mio);
            const vec<CCTK_REAL, 3> E([&](int i) ARITH_INLINE { return gf_dE(i)(J); });
            CCTK_REAL Q = 0;
            if (evolved)
              Q = gf_Q(J);
            else
              for (int k = 0; k < dim; ++k) {
                const auto X = [&](int r) { return gf_dE(k)(J + r * p.DI[k]); };
                Q += (ho ? dc_face_masked(X(-1), X(0), X(1), X(2), gf_L(k)(J + p.DI[k]) != 0) -
                               dc_face_masked(X(-2), X(-1), X(0), X(1), gf_L(k)(J) != 0)
                         : dc_face_2nd(X(0), X(1)) - dc_face_2nd(X(-1), X(0))) /
                     p.DX[k];
              }
            const auto fd = [&](const GFc &gf, int k) {
              return ho ? calc_fd4_v2c_3d(gf, q, k) : calc_fd_v2c<2>(gf, q, k);
            };
            const vec<vec<CCTK_REAL, 3>, 3> dbeta([&](int k) ARITH_INLINE {
              return vec<CCTK_REAL, 3>([&](int i) ARITH_INLINE { return fd(gf_beta(i), k); });
            });
            if (evolved) {
              if (is_excised(q)) {
                Spsi = 0;
              } else {
                const vec<CCTK_REAL, 3> dalp([&](int k) ARITH_INLINE { return fd(alp, k); });
                // S12 (gpu4 E1): metric_interp_order = 4 interpolates K_ij at 4th order.
                const smat<CCTK_REAL, 3> K_lo =
                    mi4 ? calc_curv4_v2c(gf_g, gf_K, q)
                        : smat<CCTK_REAL, 3>([&](int a, int b) ARITH_INLINE {
                            return calc_avg_v2c(gf_K(a, b), q);
                          });
                Spsi = explicit_source_psiE(mq, E, Q, gf_psi(J), dalp, K_lo, kappa_E);
              }
            }
            return explicit_source_E(mq, {velx(J), vely(J), velz(J)}, E, Q, dbeta);
          };
          CCTK_REAL Spsi = 0, Sn_psi = 0, lpsi = 0;
          vec<CCTK_REAL, 3> S = point_src(p.I, Spsi);
          if (ho && (LOflag(p.I) == 0 || !fb)) {
            vec<CCTK_REAL, 3> lap{0, 0, 0};
            for (int n = 0; n < 6; ++n) {
              lap += point_src(p.I + (n % 2 ? 1 : -1) * p.DI[n / 2], Sn_psi) - S;
              lpsi += Sn_psi - Spsi;
            }
            S += lap / CCTK_REAL(24); // (e1)
            Spsi += lpsi / 24;
          }
          vec<CCTK_REAL, 3> Sglm{0, 0, 0}, divglm{0, 0, 0};
          if (evolved) {
            // M_f on the face with base index J, summed as calc_avg_v2f<k> in CalcFlux.
            const auto face_M = [&](int k, const vect<int, dim> &J) {
              const int j = (k + 1) % 3, l = (k + 2) % 3;
              const auto avg = [&](const GF3D2<const CCTK_REAL> &gf) {
                CCTK_REAL a = 0;
                for (int dl = 0; dl < 2; ++dl)
                  for (int dj = 0; dj < 2; ++dj)
                    a += gf(J + p.DI[j] * dj + p.DI[l] * dl);
                return a * CCTK_REAL(0.25);
              };
              smat<CCTK_REAL, 3> g(
                  [&](int a, int b) ARITH_INLINE { return avg(gf_g(a, b)); });
              CCTK_REAL alp_f = mi4 ? CCTK_REAL(0) : avg(alp);
              if (mi4) {
                // S4 (gpu4 E2): 4-point transverse interpolation of the face metric
                // (2nd order in the outermost ghost layer and where not positive definite).
                PointDesc pJ = p;
                pJ.I = J;
                const auto mf = k == 0 ? calc_interp4_metric_v2f<0>(alp, gf_beta, gf_g, pJ)
                              : k == 1 ? calc_interp4_metric_v2f<1>(alp, gf_beta, gf_g, pJ)
                                       : calc_interp4_metric_v2f<2>(alp, gf_beta, gf_g, pJ);
                alp_f = mf.alp;
                g = mf.g;
              }
              const CCTK_REAL det = calc_det(g);
              return glm_face_metric(
                  k, metric3{alp_f, {0, 0, 0}, g, calc_inv(g, det), sqrt(det)});
            };
            // HOFV: Mtilde with the calc_FV_flux flag of the face J - e_k | J.
            const auto face_Mt = [&](int k, const vect<int, dim> &J) {
              const int j = (k + 1) % 3, l = (k + 2) % 3;
              return ho ? glm_face_metric_ho(face_M(k, J), face_M(k, J - p.DI[j]),
                                             face_M(k, J + p.DI[j]), face_M(k, J - p.DI[l]),
                                             face_M(k, J + p.DI[l]),
                                             !(LOflag(J - p.DI[k]) || LOflag(J)))
                        : face_M(k, J);
            };
            const vec<vec<CCTK_REAL, 3>, 3> Mm(
                [&](int k) ARITH_INLINE { return face_Mt(k, p.I); });
            const vec<vec<CCTK_REAL, 3>, 3> Mp(
                [&](int k) ARITH_INLINE { return face_Mt(k, p.I + p.DI[k]); });
            const vec<CCTK_REAL, 3> dx{p.DX[0], p.DX[1], p.DX[2]};
            Sglm = glm_geom_source_E(gf_psi(p.I) / m.sqrtg, Mm, Mp, dx);
            // S19: psi_I <D>_I with <D> = D_k Mtilde is the cell average of psi D only to
            // O(h^2) when psi and D vary. Cell average of the product, to O(h^4):
            //   <psi D>_I = psi_I <D>_I + (1/24) sum_n (psi_n - psi_I) <D>_n
            // over the six face neighbours n. Zero for constant psi (D35 well-balancing
            // kept exactly) and for a constant metric. Same mask as the S correction above.
            if (glm_pw && (LOflag(p.I) == 0 || !fb)) {
              const CCTK_REAL psi_c = gf_psi(p.I) / m.sqrtg;
              vec<CCTK_REAL, 3> corr{0, 0, 0};
              for (int n = 0; n < 6; ++n) {
                PointDesc q = p;
                q.I = p.I + (n % 2 ? 1 : -1) * p.DI[n / 2];
                const CCTK_REAL psi_n =
                    gf_psi(q.I) / cell_metric(alp, gf_beta, gf_g, q, mio).sqrtg;
                const vec<vec<CCTK_REAL, 3>, 3> Mm_n(
                    [&](int k) ARITH_INLINE { return face_Mt(k, q.I); });
                const vec<vec<CCTK_REAL, 3>, 3> Mp_n(
                    [&](int k) ARITH_INLINE { return face_Mt(k, q.I + p.DI[k]); });
                corr += glm_geom_source_E(psi_n - psi_c, Mm_n, Mp_n, dx);
              }
              Sglm += corr / CCTK_REAL(24);
            }
            if (diag)
              for (int k = 0; k < dim; ++k)
                divglm += (gf_psihat(k)(p.I + p.DI[k]) * Mp(k) -
                           gf_psihat(k)(p.I) * Mm(k)) / p.DX[k];
            Qcons_rhs(p.I) = calcupdate_hydro(gf_fQ, p);
            psiE_rhs(p.I) =
                is_excised(p) ? CCTK_REAL(0) : (Spsi + calcupdate_hydro(gf_fPsiE, p));
          }
          for (int i = 0; i < dim; ++i) {
            const CCTK_REAL divF = calcupdate_hydro(gf_fE(i), p);
            gf_dErhs(i)(p.I) = evolved ? S(i) + Sglm(i) + divF : S(i) + divF;
            if (diag) {
              gf_Efd(i)(p.I) = -divF - divglm(i);
              gf_Eglm(i)(p.I) = Sglm(i) - divglm(i);
            }
          }
        });
  }

  CalcRHSofAvec<0>(CCTK_PASS_CTOC, gauge, mag_correction_order, use_ho_fv);
  CalcRHSofAvec<1>(CCTK_PASS_CTOC, gauge, mag_correction_order, use_ho_fv);
  CalcRHSofAvec<2>(CCTK_PASS_CTOC, gauge, mag_correction_order, use_ho_fv);

  CalcRHSofPsi(CCTK_PASS_CTOC, gauge, lorenz_damp_fac);
}

extern "C" void AsterX_FreezeEvolutionRHS(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_AsterX_FreezeEvolutionRHS;
  DECLARE_CCTK_PARAMETERS;

  if (use_resistive) {
    const bool evolved = CCTK_EQUALS(resistive_charge_mode, "evolved");
    grid.loop_int_device<1, 1, 1>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          dExrhs(p.I) = 0.0;
          dEyrhs(p.I) = 0.0;
          dEzrhs(p.I) = 0.0;
          if (evolved) {
            Qcons_rhs(p.I) = 0.0;
            psiE_rhs(p.I) = 0.0;
          }
        });
  }

  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        densrhs(p.I) = 0.0;
        momxrhs(p.I) = 0.0;
        momyrhs(p.I) = 0.0;
        momzrhs(p.I) = 0.0;
        taurhs(p.I) = 0.0;
        DYe_rhs(p.I) = 0.0;
        DEntrhs(p.I) = 0.0;
      });

  grid.loop_int_device<1, 0, 0>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        Avec_x_rhs(p.I) = 0.0;
      });
  grid.loop_int_device<0, 1, 0>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        Avec_y_rhs(p.I) = 0.0;
      });
  grid.loop_int_device<0, 0, 1>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        Avec_z_rhs(p.I) = 0.0;
      });
  grid.loop_int_device<0, 0, 0>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        Psi_rhs(p.I) = 0.0;
        IG_rhs(p.I) = 0.0;
      });
}

} // namespace AsterX

        /* Interpolating mhd quantities to vertices */

        const CCTK_REAL rho_avg = calc_avg_c2v<interp_order>(rho, p);
        const CCTK_REAL eps_avg = calc_avg_c2v<interp_order>(eps, p);
        const CCTK_REAL press_avg = calc_avg_c2v<interp_order>(press, p);

        const vec<CCTK_REAL, 3> Bup_avg([&](int i) ARITH_INLINE {
          return calc_avg_c2v<interp_order>(gf_Bvecs(i), p);
        });

        const smat<CCTK_REAL, 3> g_low{gxx(p.I), gxy(p.I), gxz(p.I),
                                       gyy(p.I), gyz(p.I), gzz(p.I)};
        const vec<CCTK_REAL, 3> beta_up{betax(p.I), betay(p.I), betaz(p.I)};

        /* Computing betalow */
        const vec<CCTK_REAL, 3> beta_low = calc_contraction(g_low, beta_up);

        /* Computing beta_sq */
        const CCTK_REAL beta_sq = calc_contraction(beta_low, beta_up);

        /* Compute velocity */
        vec<CCTK_REAL, 3> vup_avg;
        vec<CCTK_REAL, 3> vlow_avg;
        CCTK_REAL w_lor;
        if (use_v_vec) {

          vup_avg(0) = calc_avg_c2v<interp_order>(gf_vels(0), p);
          vup_avg(1) = calc_avg_c2v<interp_order>(gf_vels(1), p);
          vup_avg(2) = calc_avg_c2v<interp_order>(gf_vels(2), p);

          /* Computing vlow */
          vlow_avg = calc_contraction(g_low, vup_avg);

          /* Computing Lorentz factor */
          w_lor = calc_wlorentz(vup_avg, vlow_avg);

        } else {

          const vec<CCTK_REAL, 3> zup_avg([&](int i) ARITH_INLINE {
            return calc_avg_c2v<interp_order>(gf_zvecs(i), p);
          });

          /* Computing zlow */
          const vec<CCTK_REAL, 3> zlow_avg = calc_contraction(g_low, zup_avg);

          w_lor = calc_wlorentz_zvec(zup_avg, zlow_avg);
          vup_avg = zup_avg / w_lor;
          vlow_avg = zlow_avg / w_lor;
        }


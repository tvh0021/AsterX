        const CCTK_REAL alp_avg = calc_avg_v2c(alp, p);
        const vec<CCTK_REAL, 3> beta_avg(
            [&](int i) ARITH_INLINE { return calc_avg_v2c(gf_beta(i), p); });
        const smat<CCTK_REAL, 3> g_avg([&](int i, int j) ARITH_INLINE {
          return calc_avg_v2c(gf_g(i, j), p);
        });
        /* Determinant of spatial metric */
        const CCTK_REAL detg = calc_det(g_avg);
        const CCTK_REAL sqrt_detg = sqrt(detg);
        /* Upper metric */
        const smat<CCTK_REAL, 3> ug_avg = calc_inv(g_avg, detg);

        /* Computing v_j */
        vec<CCTK_REAL, 3> v_up;
        vec<CCTK_REAL, 3> v_low;
        CCTK_REAL w_lorentz;
        if (use_v_vec) {

          v_up(0) = velx(p.I);
          v_up(1) = vely(p.I);
          v_up(2) = velz(p.I);
          v_low = calc_contraction(g_avg, v_up);
          w_lorentz = calc_wlorentz(v_low, v_up);

        } else {

          const vec<CCTK_REAL, 3> z_up{zvec_x(p.I), zvec_y(p.I), zvec_z(p.I)};
          const vec<CCTK_REAL, 3> z_low = calc_contraction(g_avg, z_up);
          w_lorentz = calc_wlorentz_zvec(z_low, z_up);
          v_up = z_up / w_lorentz;
          v_low = z_low / w_lorentz;
        }


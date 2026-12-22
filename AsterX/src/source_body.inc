        // Metric at the cell centre: v1 2-vertex mean (MIO = 2) or the gpu4 E1 4th-order
        // interpolation (MIO = 4, metric_interp_order; 2nd order in the outermost ghost layer).
        const metric_pt<CCTK_REAL> m_cc = calc_metric_v2c<MIO>(alp, gf_beta, gf_g, p);
        const CCTK_REAL alp_avg = m_cc.alp;
        const vec<CCTK_REAL, 3> beta_avg = m_cc.beta;
        const smat<CCTK_REAL, 3> g_avg = m_cc.g;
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


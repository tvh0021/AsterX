// Runs the con2prim solver C2P_SOLVER, with its report in C2P_REPORT
      switch (C2P_SOLVER) {
      case c2p_solver_t::Noble: {
        c2p_Noble.solve(eos_3p, pv, pv_seeds, cv, alp_avg, beta_avg, glo,
                        C2P_REPORT, use_entropy_fix);
        break;
      }
      case c2p_solver_t::RePrimAnd: {
        c2p_RPA.solve(eos_3p, pv, cv, alp_avg, beta_avg, glo, C2P_REPORT,
                      use_entropy_fix);
        break;
      }
      case c2p_solver_t::Palenzuela: {
        c2p_Pal.solve(eos_3p, pv, cv, alp_avg, beta_avg, glo, C2P_REPORT,
                      use_entropy_fix);
        break;
      }
      case c2p_solver_t::Entropy: {
        c2p_Ent.solve(eos_3p, pv, cv, alp_avg, beta_avg, glo, C2P_REPORT);
        break;
      }
      case c2p_solver_t::None: {
        // solve not called, pv remains unwritten
        break;
      }
      default:
        assert(0);
      }
#undef C2P_SOLVER
#undef C2P_REPORT

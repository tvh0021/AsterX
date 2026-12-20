# Changelog

Changes to resistive mode in AsterX, newest first. Version numbers are tags on the `resistive/v1` branch of the AsterX and CarpetX repositories. Known limits are in KNOWN-LIMITATIONS-resistive.md.

## Unreleased

Changes on the AsterX branch `resistive/next` since 1.0.1. They carry no tag yet. The CarpetX branch `resistive/next` is the 1.0.1 commit with no changes. The evolving-spacetime runs below use the Z4cow thorn from the SpacetimeX branch `resistive/next`.

### Added

- Checks for runs with more than one refinement level and no subcycling.
  - `RESISTIVE-REFUSE-AMR-REFLUX` refuses `CarpetX::do_reflux = yes` at start-up. CarpetX sets `do_reflux = yes` by default, so a refined resistive run must now set `CarpetX::do_reflux = no`. Before this check, such a run stopped at iteration 1 inside CarpetX, on fluxes that ODESolvers had already marked invalid.
  - `RESISTIVE-REFUSE-AMR-NO-RESTRICT-FLUXES` refuses `AsterX::restrict_fluxes = no` at start-up. The electric field, the evolved charge and its cleaning scalar have no flux registers, so only flux restriction keeps them conserved across a refinement boundary. On a refined Balsara 1 run without it, the total rest mass drifted by 3.9e-4 of its value, against 1.1e-12 with it.
  - `RESISTIVE-WARN-AMR-NO-RESTRICT-SYNC` warns once at start-up when `CarpetX::restrict_during_sync = no`, and the run goes on. On the same Balsara 1 run this setting let `B_x`, which is constant at 0.5, drift by 6.9e-6 on the fine level, against 2.3e-13 with the setting on.
- A log line after every step in the evolved charge mode, `RESISTIVE-GLM-BOUND it=<iteration> level=<level> max=<value> min=<value>`. It gives the largest and smallest value on each level of lapse times (trace of the extrinsic curvature plus `AsterX::resistive_glm_kappa`) times the time step. The line only reports. The warning and refusal thresholds apply, as before, at the end of initialisation and after each regrid. With an evolving spacetime the extrinsic curvature changes at every step, and the line shows how far the run is from the thresholds.
- Black-hole excision in resistive mode (`AsterX::excise = yes`, using `AsterMasks::aster_mask_vc` when `AsterX::use_mask = yes` and/or `Con2PrimFactory::alp_thresh > 0`, with `rho_BH`, `eps_BH`, and `vwlim_BH`).
  - `RESISTIVE-REFUSE-EXCISE-PARAMS` refuses `AsterX::excise = yes` at start-up and runtime unless `Con2PrimFactory::rho_BH` is in `(0, 1e90)`, `eps_BH` is in `[0, 1e90)`, and `vwlim_BH` is in `[0, 1e6]` (catching the `1e100` defaults and values where `vlim = vwlim_BH / sqrt(1 + vwlim_BH^2)` rounds to `1` in double precision).
  - `AsterX_Resistive_Con2Prim` now writes `AsterMasks::aster_mask_cc` and sets excised cells to the resistive black-hole interior state (matching `Con2PrimFactory::c2p::bh_interior` with fluid momentum `S_f = S - [ijk] calE^j calB^k` and leaving `E` and `B` unchanged), without counting them as adjusted recoveries.
  - `AsterX_Resistive_ImplicitStep_Solve` skips the Newton solve in excised cells and advances `E` with the closed-form fixed-velocity update at the black-hole interior velocity (`IMEX32L` and `IMEX42L`).
  - `AsterX_Resistive_RepairCells` resets hydro conserved totals and primitives in excised cells to the black-hole interior state, clears `con2prim_flag` and (at end of step) `resistive_fail_streak`, and leaves `E` and `B` untouched. Resets in excised cells are not added to the `RESISTIVE-REPAIR` counts or conservation deltas.
  - `AsterX_Resistive_CheckMeshBounds` skips excised vertices (`aster_mask_vc != 1` or `alp < alp_thresh`) in the `RESISTIVE-GLM-BOUND` max/min reduction while keeping them in `RESISTIVE-CFL`.
  - In evolved charge mode, `AsterX_RHS` zeroes `S_psi` and `psiE_rhs` in cells with any excised corner vertex (`aster_mask_vc != 1` or `alp < alp_thresh`), while leaving `Qcons_rhs` intact so the Maxwell and conduction updates do not introduce a charge mismatch across the excision boundary when `psi_E = 0`. A nonzero `psi_E` inside excised cells is frozen rather than damped and still enters the electric-field flux of adjacent active cells.
  - Verified on a 2-level Kerr-Schild M87 setup (4 ranks, 10 steps) in ideal, `derived`, and `evolved` modes (`divB <= 4.7e-16`, matching the `v1.0.1` + excision-patch baseline within `2.1e-16` relative), plus 2-step `evolved` checks with `IMEX42L`, `use_mask = no` with `alp_thresh = 0.55`, and `vwlim_BH = 0.5`, and start-up refusal checks on default `1e100` and `vwlim_BH = 1e8` parameters. Fourth-order `use_ho_fv = yes` with excision was not run. When `AsterX::excise = no` (the default), resistive behavior is unchanged.
- Upwind constrained transport on every edge for second-order resistive runs, off by default (`AsterX::resistive_upwind_ct_2nd`).
  - At second order a resistive run takes its edge electric field from flux-CT, which gives each of the four face induction fluxes around an edge a weight of 1/4. At a face where the light cone points one way, toward an excised cell, flux-CT still takes 1/4 of the excised side's induction flux into each edge of that face.
  - With the switch on, `AsterX_Resistive_CalcEdgeEMF2nd` runs after `AsterX_CalcAuxTermsForAvecPsiRHS` and replaces the flux-CT value on every interior edge, the same edge set flux-CT writes, by the Cheong 2022 eq. 85 field. The quarter states come from the symmetrized two-dimensional reconstruction of `Evec` used by the fourth-order option, restricted to the 4x4 cells around the edge, so the stencil fits in 2 or more ghost zones (3 ghost zones with `minmod`/`monocentral` in standard runs). The staggered `dB` and the light-cone speeds of the faces enter as in `AsterX_Resistive_CalcEdgeEMF`. Every edge uses the same method and order, so no face mixes upwind and flux-CT values. An edge whose speed envelopes are both zero in either direction keeps its flux-CT value.
  - It acts only with `AsterX::use_resistive = yes` and `AsterX::use_ho_fv = no`. It requires `ReconX::reconstruction_method` = `Godunov`, `minmod`, or `monocentral` (`RESISTIVE-REFUSE-UPWIND-CT-2ND-RECON` refuses other methods at start-up) and at least 2 ghost zones (`RESISTIVE-REFUSE-UPWIND-CT-2ND-GHOSTS` refuses `ghost_size < 2` at start-up, covering `Godunov` with 1 ghost zone). `RESISTIVE-UPWIND-CT-2ND active recon=<method>` reports it at start-up, and `RESISTIVE-WARN-UPWIND-CT-2ND-INACTIVE` warns when the switch is on with `use_ho_fv = yes`. `RESISTIVE-REFUSE-UCT-2ND` still refuses `AsterX::use_uct = yes` at second order.
  - Verified on CPU (2-level Kerr-Schild M87 setup, `IMEX32L`, `minmod`) and on CUDA GPUs (8-level Kerr-Schild M87 setup, 16.78M cells, 320 steps to `t = 10 r_g/c`). With the switch off, 10 `derived` steps match the baseline with 0 mismatches across 1232 order-independent (`min`, `max`, `maxabs`, `volume`) reductions. With the switch on (`rexc = 1.0`, `Con2PrimFactory::alp_thresh = 0.0`), 10 CPU steps pass in `derived` (`divB h/B* <= 4.2e-16`) and `evolved` (`presync_mode = "mixed-error"`, `divB h/B* <= 4.1e-16`) modes with zero `RESISTIVE-FAIL`. All four 8-level GPU arms pass 320 steps with `divB h/B* <= 4.0e-14`, zero alerts, zero `RESISTIVE-REPAIR` lines after step 2 (1 single-cell reset at step 2 for `rexc = 1.0` and step 1 for `rexc = 1.15`), and zero stage `RESISTIVE-COUNTERS` hits after step 1 (`rexc = 1.0`) or step 3 (`rexc = 1.15`); end-of-step `RESISTIVE-CAP` hits vanish after step 54 for `derived` at conductivity `1e4` and `1e6` (`rexc = 1.0`, 126 cell-steps, 1 `n_cap_reset` at step 2), after step 53 for `evolved` at `1e4` (`rexc = 1.0`, 125 cell-steps, 1 `n_cap_reset` at step 2, `RESISTIVE-GLM-BOUND` max `0.1211` across all levels and `0.0504` on level 7), and after step 21 for `derived` at `1e4` (`rexc = 1.15`, 39 cell-steps across 18 steps `<= 21`, 1 `n_cap_reset` at step 1). Start-up refusals (`RESISTIVE-REFUSE-UPWIND-CT-2ND-GHOSTS` with `Godunov` and `ghost_size = 1`, `RESISTIVE-REFUSE-UPWIND-CT-2ND-RECON` with `ppm`) and standalone unit tests (95/95 passing: 4x4 vs 6x6 bit-identity, second-order CKS convergence, exact 1D HLL excision limit) pass.
- Runs with an evolving spacetime. Resistive mode ran with the spacetime evolved by the Z4cow thorn of SpacetimeX, on a magnetized neutron star with and without a refined box around it. AsterX needed no source change for this except the log line above. The SpacetimeX branch `resistive/next` holds Z4cow as imported from the upstream branch `lwji/dev` (commit `98adaaaa`, author Liwei Ji) and one commit that ports it to this CarpetX and to C++20. The port adds the setting `Z4cow::set_initial_lapse_to_W`. It is on by default, as upstream Z4cow always replaces the initial lapse. A run on neutron-star or linear-wave data must set it to `no`, so that Z4cow keeps the lapse of the initial data.

### Fixed

- `IMEX42L` at high conductivity. `IMEX42L` takes the conduction term explicitly in stage 0, its first stage, so the starting electric fields of stages 1 and 2 carry a term of size conductivity times time step wherever the field at the start of the step is off Ohm's law; the term cancels in stage 3, the last stage, unless an earlier stage keeps its starting field. Two parts of the stage solve treated that starting field as if it were the answer.
  - The check before the solve rejected a stage whose starting field was not admissible, although the solved field was. The check now also tests the field that the stage would have at the velocity the solve starts from, and the solve runs when either test passes.
  - A cell whose solve failed kept the starting field. The next step then multiplied the extra term by about conductivity times time step. Such a cell now takes the closed-form field at the velocity the solve starts from. `RESISTIVE-COUNTERS` still counts it as flagged.

  The published resistive Balsara 1 file with 50 cells and `IMEX42L` (conductivity 1e6) stopped at iteration 4 on 1.0.1 and now runs to the final time with every counter at zero. A magnetized star with Z4cow at conductivity 1e6 stopped at iteration 5 and now runs 800 steps. `IMEX32L` and the ideal integrators do not use the new code.
- Checkpoint recovery of a refined run with `CarpetX::restrict_during_sync = no`. Recovery stopped in CarpetX on the variable `ASTERX::resistive_step_flagged`, which a checkpoint does not store. Recovery now resets it and the conduction-current accumulator before the first step.
- The warning from `AsterX_CheckRedundantReflux`, the description of `AsterX::restrict_fluxes` in `param.ccl`, and comments in `interface.ccl` and `schedule.ccl` said that `CarpetX::do_reflux` is off by default or has no effect without subcycling. They now say that it is on by default and that a refined run without subcycling must set it to `no`. This warning also reaches ideal runs. An ideal refined run without subcycling that leaves `do_reflux` at its default still stops at iteration 1 in CarpetX.
- Comments in the implicit stage solve now state the `IMEX42L` exception for failed cells and describe which `IMEX42L` stage starting fields carry the stage-0 conduction term (stages 1 and 2; it cancels in stage 3) and the closed-form field as the code computes them. No code changed with them.

### Known limits

- See KNOWN-LIMITATIONS-resistive.md, section 7 for what these changes address and sections 2 and 3 for limits found since 1.0.1.

## 1.0.1 (tag `resistive/v1.0.1`), 2026-12-18

The first public release of resistive mode. Pins: AsterX `d3d27309` and CarpetX `80388943`, both on branch `resistive/v1`. The acceptance suite (49 tests, 85 checks in all) passed on CPU and GPU builds at these pins.

### Added

- The switch `AsterX::use_resistive`, off by default.
- Ohm's law with one constant conductivity, `AsterX::conductivity_sigma`.
- Implicit solution of the conduction term with the `IMEX32L` and `IMEX42L` integrators, selected with `ODESolvers::method`. The default RK2 is refused.
- Charge density taken from the electric field by default, or evolved, with `AsterX::resistive_charge_mode`.
- The initial electric field, set with `AsterX::initial_E_type`.
- Primitive recovery at a fixed electric field, with failure handling and an end-of-step repair.
- Flux-CT edge electromotive force at second order, and upwind constrained transport with the fourth-order option, which needs both `AsterX::use_ho_fv` and `AsterX::use_uct`.
- Speed switch, `AsterX::resistive_use_speed_switch`, off by default.
- Projected output, `AsterX::resistive_output_projection`, off by default.
- A magnetization cap in the end-of-step repair, with the settings `AsterX::resistive_sigma_max` and `AsterX::resistive_inv_beta_max`. Both default to `1e100`, which keeps the cap off. With the cap off, the Balsara 1 output is byte-identical to that of the code without the cap. Turning the cap on together with the fourth-order option is refused with the tag `RESISTIVE-REFUSE-CAP-HOFV`.
- Start-up checks that stop a run with a `RESISTIVE-REFUSE-` tag when a setting is not supported.

### Changed

- CarpetX: prolongation refills ghost cells across periodic faces in refined runs with periodic boundaries. This reaches runs without resistive mode.
- CarpetX: a run that starts at a nonzero initial time starts there, not at zero. This reaches runs without resistive mode.
- ODESolvers: the ODE solve skips groups without storage, and the implicit increment subtracts before it scales. This changes round-off in runs with an implicit method.
- AsterX: the resistive source folder is built in every build, and some schedule clauses name resistive groups in every run.

### Fixed

- CarpetX: SYNC and prolongation give each point shared by two boxes one value, the copy held by the lowest-numbered box. Copies on the two sides of a periodic boundary are the exception (see below). This covers vertex-, edge- and face-centred variables. Before this, a rounding difference between the copies survived every sync and could grow, for example through a Lorenz-gauge vector potential. The change reaches every CarpetX user with vertex-, edge- or face-centred variables, not only resistive runs:
  - runs with more than one box on a level change wherever the two copies of a shared point still differ when SYNC runs, whatever the size of the difference: one refined test differs from the build before the fix by 1.0e-9 in B; in another, restriction had already made the copies equal and the output was identical;
  - on a periodic grid the two copies of a point on the periodic boundary are not merged, so a field with a deliberate jump across it, such as a vector potential with a linear part for a mean field, keeps the jump through SYNC. Vertex-, edge- and face-centred variables on a periodic grid need two extra ghost exchanges per SYNC for this;
  - cell-centred variables are unaffected;
  - `SyncGroupsByDirIGhostOnly` gives shared points one value too. "Ghost only" means it does not prolongate or restrict: it fills ghost points from neighbouring boxes and across periodic faces, and now also gives each shared point one value. AsterX calls it in several places.
- PDESolvers: the two syncs it uses to classify and number grid points fill ghost points only, as before. Without this, the new SYNC would have merged the two copies of a shared point into one unknown.
- AsterX: the ghost exchange after restriction from aligned children does the same, so two boxes use one restricted flux on a face they share.
- Two resistive log counters are reset after a checkpoint recovery.

### Known limits

- See KNOWN-LIMITATIONS-resistive.md. In particular, the build needs an extra include path, and a large conductivity does not reproduce the ideal Balsara 1 result.
- PDESolvers: a SYNC in a solver's residual or Jacobian routine now gives each shared point one value, but the Jacobian still treats each copy of a shared point as its own unknown. For the copy that the SYNC overwrites, the Jacobian therefore no longer matches the residual. In tests, a linear Poisson problem still converged in one step. A nonlinear problem converged, but the copies of a shared point kept the difference they started with. A periodic problem whose source differs between the two copies of the seam stalled in an earlier version of this change that also merged the seam copies; the released change leaves them apart, and that case has not been rerun. The acceptance suite does not build PDESolvers.

## 1.0 (internal, not published)

An internal release without the magnetization cap. On the public branch it corresponds to the AsterX commit `28862cd2` with CarpetX `117a62d2`. These differ from the internal release only in comments and in 14 description strings in AsterX `param.ccl` and `schedule.ccl`; no statement, parameter, default or allowed range differs. The two further acceptance tests described in the README ran on the internal release.

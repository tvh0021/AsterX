# AsterX resistive mode

Author: Trung Ha (Rochester Institute of Technology), ORCID [0000-0001-6600-2517](https://orcid.org/0000-0001-6600-2517)

Resistive mode is an option of the AsterX GRMHD code, which runs on the CarpetX driver in the Einstein Toolkit family. In ideal MHD the electric field is not a variable: the code sets it from the fluid velocity and the magnetic field. Resistive mode evolves the electric field with the fluid and ties it to the fluid through Ohm's law at one constant conductivity, so magnetic field lines can slip through the fluid.

The mode is one setting, `AsterX::use_resistive`, inside the AsterX thorn. It is not a separate thorn. A resistive run also needs an implicit integrator, `ODESolvers::method` set to `IMEX32L`, `IMEX42L` or `ARK436L2SA`, and a conductivity you choose on purpose. This README and the documentation are written for Einstein Toolkit users who want a finite conductivity in place of ideal MHD; the "AsterX for Einstein Toolkit users" page maps the names you know onto AsterX.

## Version 0.3.0 at a glance

| Item | Value |
|---|---|
| Version | 0.3.0, tag `resistive/v0.3.0` in AsterX, CarpetX and the SpacetimeX fork |
| Release date | 2027-01-01 |
| AsterX commit | the commit of tag `resistive/v0.3.0`, branch `resistive/stable` (tested on `d670165b`; development continues on `resistive/next`) |
| CarpetX commit | `05b25d2e5`, branch `resistive/stable` (tested on `2f92a9bb7`; development continues on `resistive/next`) |
| SpacetimeX commit | `6295b052`, the commit of 0.2.0 to 0.2.3, branch `resistive/next` of the fork (Z4cow thorn for evolving-spacetime runs) |
| Driver | CarpetX, on AMReX |
| Time integrators | ODESolvers `IMEX32L`, `IMEX42L` and `ARK436L2SA` (new in 0.2.0) |
| Licence | GNU LGPL v3 (the Z4cow thorn of SpacetimeX: GNU GPL v2) |
| Documentation | https://tvh0021.github.io/asterx-resistive-docs/ |

**The releases have new numbers.** 1.0.1 to 1.2.2 are now 0.0.1 to 0.2.2, and the branch `resistive/v1` is now `resistive/stable`. Version 1.0 is kept for the release that is merged into upstream AsterX. The table is in CHANGELOG-resistive.md, section "Old and new version numbers".

## Upgrading from 0.2.3

Update AsterX and CarpetX together, to tag `resistive/v0.3.0`. SpacetimeX did not change; its commit `6295b052` carries the new tag too.

Do this before the first run:

- **Delete three parameters from your parameter files:** `AsterX::resistive_charge_mode`, `AsterX::resistive_glm_kappa` and `AsterX::resistive_output_projection`. A file that sets one of them stops in Cactus at start, also if the value is the old default. If you need the evolved charge mode or the projected output, stay with 0.2.3. Delete their arrays from your output lists too; a list that still names one runs, with a warning.
- **If the run excises a black hole, decide on `AsterX::resistive_excised_drift_vw`.** With the default, -1, the electric field evolves in the excised cells. This keeps the tau clamp from adding energy next to them, step after step. Set 0 in two cases: to finish a run that 0.2.3 began, and for a fourth-order run on the metric of FishboneMoncriefIDX at spin 0.9375, where the default fails (KNOWN-LIMITATIONS-resistive.md, section 5).
- **Check the ghost zones if you set `ReconX::loworder_method`.** A resistive run with fewer than this method needs now stops at the first flux computation. `Godunov`, the default, needs one, `minmod` and `monocentral` need two, and `ppm` needs three. At second order with `AsterX::hydro_correction_order` 4 or 6, add one or two.
- **Use AMReX 26.02 or newer for a fourth-order resistive run with a refined level and a periodic side.** Nothing checks the version (KNOWN-LIMITATIONS-resistive.md, section 6).
- **If you recover a checkpoint of 0.2.3, do not set `ODESolvers::imex_stage_base_poststep = "auto"`.** The run keeps the value of the checkpoint and stops if the parameter file asks for another one.
- **If a thorn of yours names AsterX routines in its `schedule.ccl`, includes headers of AsterX or AsterUtils, or calls `ODESolvers_IMEXFirstStageExplicit`, read CHANGELOG-resistive.md, section 0.3.0, "Removed".** Some of these are renamed and some are gone. A resistive run also no longer writes `AsterX::Tt_i_pv` and `AsterX::Tmunu_src_pv`: an output list that names them runs without a warning and without files for them.

Results can change in these runs:

- Resistive runs with excision and a magnetic field in the excised cells, because of the default above.
- Resistive runs on a fixed spacetime. `ODESolvers::imex_stage_base_poststep` now defaults to `"auto"`, which takes a shorter path around each implicit stage. The difference was at most 4.2e-11 in a shock tube. In a test cell where a stage solve fails and the tau clamp acts, it was up to 5.6e-3. `"full"` is the old path.
- Runs with `IMEX42L` or `ARK436L2SA` in which a stage solve fails. The code then solves again at held pressure. An `IMEX42L` run can now stop with `RESISTIVE-FAIL-STREAK`.
- Fourth-order resistive runs, next to outer and refinement boundaries. With `AsterX::n_conspv_iters` above 7 they also make fewer passes, with an accuracy that the setting defines, except on a level that touches an outer face without a symmetry or boundary condition.
- Fourth-order resistive runs with a finer level across a periodic side, if the starting vector potential is not periodic.

Other resistive runs can change by rounding. A script that reads the log should know three new lines, `RESISTIVE-HELD`, `RESISTIVE-STREAK` and `RESISTIVE-EXCISED-DRIFT`. The lines `RESISTIVE-PROJ` and `RESISTIVE-GLM-BOUND` of the two removed modes are gone. CHANGELOG-resistive.md, section 0.3.0, describes each change in full.

On CPU nodes, a fourth-order resistive run with mesh refinement is slow for a known reason. KNOWN-LIMITATIONS-resistive.md, section 6, says what avoids it.

## Upgrading from 0.2.2

Update AsterX and CarpetX to tag `resistive/v0.3.0`. SpacetimeX did not change; you can keep its commit of 0.2.2. The points under "Upgrading from 0.2.3" apply as well. The rest of this section is about the step from 0.2.2 to 0.2.3, which added and removed no parameter.

- **`AsterX::use_uct` has no effect in a resistive run.** You can delete the line. `AsterX::use_ho_fv` and `ReconX::reconstruction_method` decide how the edge electric field is made, as they already did in 0.2.2, and the start-up log names the result. 0.2.2 stopped a run whose `use_uct` did not match; such a run now starts. Ideal runs still use the parameter.
- **`AsterX::shock_recon_fallback = yes` acts in the whole flagged region.** It is off by default. If you use it together with `AsterX::use_deriv_shock_detector = yes`, in a resistive or an ideal run, your results can change where cells are flagged. Check `ReconX::loworder_method` first: every face of a flagged cell now takes it, and its default, `Godunov`, is first order. `minmod` is less diffusive.
- **Two log lines count differently with mesh refinement.** `RESISTIVE-TAU-CLAMP` and `RESISTIVE-REPAIR` now count the cells that the run evolves; so do the `-REGRID` and `-RESTRICT` forms of the second line. Coarse cells under a finer level are in new fields at the end of the line that end in `_covered`. For a count that has such a partner, the sum of the two is the number of 0.2.2. `dT_clamp_cap` still includes covered cells. `cum_clamp`, `r_max`, `r_min` and `dS` have no partner and leave covered cells out.

- **A run with an electron fraction of 0 changes its result.** With the ideal gas law, 0.2.2 lowered such a run to first order at the faces where the electron fraction was 0 or less, without a message. 0.2.3 does not. Check `HydroBaseX::Ye` in your output: if it is 0 in the gas, repeat the run, also an ideal one. If the repeated run stops where the old one did not, the low order had kept it stable.
- **A cap with `Con2PrimFactory::vw_lim` near 1e8 no longer writes an infinite state.** Leave it near its default of 10 all the same: what a reset cell above a cap adds in energy grows with the square of `vw_lim` (KNOWN-LIMITATIONS-resistive.md, section 6).

A run that 0.2.2 accepted gives the same result in 0.2.3, except for changes by rounding in reset cells above a cap, if `shock_recon_fallback` is `no` (the default), the electron fraction is above 0 everywhere, and `vw_lim` is far below 1e8. The suite tests that we compared on a Mac are the same bit for bit (CHANGELOG-resistive.md, section 0.2.3, "Tests").

## Upgrading from 0.2.1

Update AsterX and CarpetX to tag `resistive/v0.3.0`. SpacetimeX did not change; its 0.2.0 commit carries the later tags too. The points under "Upgrading from 0.2.3" and "Upgrading from 0.2.2" apply as well.

0.2.2 removes 17 AsterX parameters and adds none. A parameter file that still sets one of them stops in Cactus at start. CHANGELOG-resistive.md, section 0.2.2, lists them with the line to write instead; in most cases you delete the line.

The results of a run on the old defaults can change in five ways:

- Second-order runs with Godunov, minmod or monocentral reconstruction use upwind constrained transport. They used flux-CT. Runs with ppm, eppm, wenoz, wenozp or mp5 keep flux-CT, as in 0.2.1, and print `RESISTIVE-FLUX-CT` at start-up.
- Fourth-order runs whose ghost cells are filled by a scheduled routine, and not by a CarpetX boundary condition, no longer blow up at high conductivity with `IMEX42L` or `ARK436L2SA` (CHANGELOG-resistive.md, "Fixed").
- The tau clamp of the end-of-step repair is always on. A dense cell that fails the recovery because its energy is too low gets an energy just above the smallest admissible one, in place of the reset to the atmosphere. The added energy is logged at every step in the `RESISTIVE-TAU-CLAMP` line. KNOWN-LIMITATIONS-resistive.md, section 5, gives the limits.
- Resistive runs with `AsterX::use_ho_fv = yes` always use fourth-order metric interpolation, pointwise sources, and point values of B on the faces and one-sided conversions in the outer ghost zones. Ideal runs with `use_ho_fv = yes` keep the second-order forms and can no longer turn these on: an ideal file that set `AsterX::metric_interp_order = 4` has no replacement.
- Resistive runs with `AsterX::use_ho_fv = yes` and more than one refinement level now exchange data between levels at fourth order too (CHANGELOG-resistive.md, section 0.2.2). They need the CarpetX of 0.2.2 or later. This change does not affect runs on one level, second-order runs or ideal runs.

These runs went on in 0.2.1 and stop now:

- A second-order run with Godunov, minmod or monocentral reconstruction and fewer than two ghost zones is refused at start-up (`RESISTIVE-REFUSE-UPWIND-CT-2ND-GHOSTS`). Set `CarpetX::ghost_size = 2` or more; the CarpetX default is one.
- A second-order run that starts with one of these three reconstructions stops if `ReconX::reconstruction_method` is changed to any other during the run (`RESISTIVE-REFUSE-UPWIND-CT-2ND-RECON`).
- A resistive run in which an MPI process owns no grid box is refused (`RESISTIVE-REFUSE-EMPTY-RANK`). A restart with `Cactus::recovery_mode = "strict"` and a run with `CarpetX::poison_undefined_arrays = no` used to go on in this case. The other runs of this kind already stopped in 0.2.1, with a message on undefined values.

One kind of run stopped in 0.2.1 and goes on now: with mesh refinement, a failing coarse cell under a finer level no longer counts toward `RESISTIVE-FAIL-STREAK`.

The caps (section "Caps" below) and the fourth-order option now work together. 0.2.1 refused a run that set both (`RESISTIVE-REFUSE-CAP-HOFV`); that refusal is gone.

The speed switch is gone; all resistive fluxes use light-cone wave speeds, as before by default. `AsterX::debug_mode`, set at the start of the run, also prints the `RESISTIVE-STAGEDIAG` line.

A resistive run needs the lines under "Enable and run". For an accretion flow, or any run with a nearly empty, strongly magnetized region, also set the two ceilings (section "Caps" below). They are off by default. Use this pair:

```
AsterX::resistive_sigma_max = 100
AsterX::resistive_inv_beta_max = 1000
```

Athena++ uses the same pair in two places: for the torus of the code comparison of Porth et al. 2019 (arXiv:1904.04923, Sec. IV.1.1), at adiabatic index 4/3, and in its public torus parameter file, at 13/9, the index of our torus runs. With AsterX the pair has run a torus to 100 M at second order and at fourth order. The torus runs to 300 M and 1,000 M that this file reports used 100 and 200; we found no publication that uses 200.

No other resistive line is needed. The grid needs at least two ghost zones (`CarpetX::ghost_size = 2` or more; the CarpetX default is one) with the three reconstructions named above, and three with `AsterX::use_ho_fv = yes`; the run stops with a message otherwise. A refined run without subcycling also needs `CarpetX::do_reflux = no`.

## Upgrading from 0.2.0

Update AsterX and CarpetX to tag `resistive/v0.3.0`. SpacetimeX did not change; its 0.2.0 commit carries the later tags too.

0.2.1 added the tau clamp as an option, and 0.2.2 has it always on. A dense cell whose energy is too low for the recovery gets an energy just above the smallest admissible one, in place of the reset to the atmosphere. The added energy is logged at every step in the `RESISTIVE-TAU-CLAMP` line. KNOWN-LIMITATIONS-resistive.md, section 5, gives the limits. Everything under "Upgrading from 0.2.1", "Upgrading from 0.2.2" and "Upgrading from 0.2.3" applies as well.

## Upgrading from 0.1.0

Update AsterX, CarpetX and the SpacetimeX fork together, to the 0.3.0 tags. A resistive run with the CarpetX of 0.1.0 stops at start-up, because that CarpetX lacks a parameter and the integrator functions that AsterX reads from 0.2.0 on.

The new settings of 0.2.0 are off by default. Everything under "Upgrading from 0.2.0", "Upgrading from 0.2.1", "Upgrading from 0.2.2" and "Upgrading from 0.2.3" applies as well. The fixes are not settings: they can change the results of a 0.1.0 parameter file, in the runs named below. CHANGELOG-resistive.md describes each change in full.

New settings:

- `ODESolvers::method = "ARK436L2SA"`, a fourth-order integrator, for fourth-order runs on a uniform grid. `IMEX32L` remains recommended for second-order runs, and `IMEX42L` stays available through 0.x.
- 0.2.0 also added four fourth-order settings for the metric, the sources and the outer ghost zones. 0.2.2 removed them: a resistive run with `AsterX::use_ho_fv = yes` always uses the fourth-order forms, and every other run the second-order ones.
- `ODESolvers::imex_stage_base_poststep = "light"`, for resistive runs on a fixed spacetime only. Since 0.3.0 no setting is needed: the new default, `"auto"`, takes the lighter update by itself where it is possible, and never where the spacetime evolves (CHANGELOG-resistive.md, section 0.3.0).

Check earlier results if they come from one of these runs:

- A periodic domain on GPUs with the generalized Lorenz gauge, which is the default, ideal or resistive. The vector potential could grow from rounding errors until B was lost.
- `IMEX42L` with `AsterX::use_ho_fv = yes`, where conductivity times time step is about 1e3 or more. The electric field could grow without bound, and the run could still finish with exit status 0.
- A refined level that ends on a periodic boundary, ideal or resistive. The coarse level next to that boundary could be wrong.
- An ideal subcycled run recovered from a checkpoint that was written while the refinement levels were at different times.
- A subcycled run that interpolated to points on refinement levels at different times. 0.1.0 mixed the times without a message.
- A subcycled run that started at a nonzero `Cactus::cctk_initial_time`. The time labels were wrong, and so was a stop at `Cactus::cctk_final_time`.
- An ideal run with `AsterX::hydro_correction_order` 4 or 6 and `AsterX::use_pplim = yes`. Results could change from run to run.
- `AsterX::hydro_correction_order` 4 or 6 with too few ghost zones, ideal or resistive. The code read outside the array.
- `magnetic_energy`, the Poynting flux outputs of AsterAnalysis and `b2small` in resistive runs. They were computed from the ideal electric field.

Two more fixes change when a resistive run stops. With `AsterX::use_pplim = yes`, the velocity limiter no longer produces a NaN near a black-hole horizon. Cells below the atmosphere density cut no longer count toward `AsterX::resistive_fail_streak_limit` because of a flagged implicit stage.

Change in your build and parameter files:

- Remove `out_openpmd_2d_vars`, `out_openpmd_2d_every`, `out_silo_2d_vars`, `out_silo_2d_every` and `rechop_on_recovery` of CarpetX, and the `CarpetX::prolongation_type` values `poly-cons3lfb-hermite` and `poly-eno3lfb-hermite`. They never worked and are now rejected.
- Use `"openpmd"`, not `"silo"`, for `CarpetX::checkpoint_method` and `CarpetX::recover_method`. openPMD checkpoints now hold all time levels of each group, so those of groups with several time levels are larger.
- A checkpoint from 0.1.0 still recovers, with a warning for each missing time level. Do not continue from one that a subcycled run wrote while the refinement levels were at different times: it also recovers with only a warning, and the results are wrong. The levels are aligned every 2^(levels - 1) iterations.
- With subcycling, interpolate only at iterations at which all levels are aligned. An interpolation whose points lie on levels at different times now stops the run.
- With subcycling, a checkpoint can now wait for a later iteration. A run that refluxes, and any run that writes Silo checkpoints, waits until all levels are aligned; other runs wait while the levels are at three or more different times. A run that ends while it waits writes no final checkpoint and prints a warning (KNOWN-LIMITATIONS-resistive.md, section 6).
- With `AsterX::hydro_correction_order` 4 or 6 and `AsterX::use_ho_fv = no`, give the run (order - 2)/2 ghost zones more than the reconstruction needs. With fewer, the run now stops at the first flux computation.
- The build no longer needs `-I<Cactus>/arrangements/CarpetX/CarpetX/src` in `CXXFLAGS`.

What still does not work is under "Known limits in brief" below.

## What v0.3.0 contains

| Feature | Setting | Documentation page |
|---|---|---|
| Resistive mode switch | `AsterX::use_resistive` | Turn it on |
| Ohm's law, one constant conductivity | `AsterX::conductivity_sigma` | Ohm's law and the conductivity model |
| Implicit conduction term | `ODESolvers::method` (`IMEX32L`, `IMEX42L`, `ARK436L2SA`) | Stiffness and the IMEX split |
| Charge density, always derived from the electric field. The evolved charge mode is gone since 0.3.0 | none | Charge mode |
| Initial electric field | `AsterX::initial_E_type` | Initial electric field |
| Primitive recovery at fixed electric field, failure handling, end-of-step repair | `AsterX::resistive_imp_fallback`, `AsterX::resistive_fail_streak_limit` | Atmosphere and end-of-step repair |
| Upwind constrained transport for the edge EMF: at second order with Godunov, minmod and monocentral reconstruction (flux-CT with the others), and with the fourth-order option | `ReconX::reconstruction_method`, `AsterX::use_ho_fv`. `AsterX::use_uct` has no effect in a resistive run | CHANGELOG-resistive.md; Fourth-order option |
| Magnetization cap in the end-of-step repair, off by default | `AsterX::resistive_sigma_max`, `AsterX::resistive_inv_beta_max` | Magnetization cap (below); parameter reference |
| Second solve, at held pressure, for a stage that fails with `IMEX42L` or `ARK436L2SA` (new in 0.3.0) | none | METHODS-resistive.md, section 2 |
| Tau clamp in the end-of-step repair, always on since 0.2.2 | none | METHODS-resistive.md, section 7 |
| Start-up and runtime refusals of unsupported settings | several | Turn it on; Known limits |
| Refined-mesh checks at start-up and during the run (no subcycling) | `CarpetX::do_reflux`, `AsterX::restrict_fluxes`, `CarpetX::restrict_during_sync` | CHANGELOG-resistive.md |
| Black-hole excision, off by default | `AsterX::excise`, `AsterX::use_mask`, `Con2PrimFactory::alp_thresh`, `rho_BH`, `eps_BH`, `vwlim_BH` | CHANGELOG-resistive.md |
| Electric field that evolves in the excised cells of a black hole, on by default (new in 0.3.0) | `AsterX::resistive_excised_drift_vw` | METHODS-resistive.md, section 7. It fails at fourth order on the metric of FishboneMoncriefIDX at spin 0.9375: KNOWN-LIMITATIONS-resistive.md, section 5 |
| Evolving spacetime with Z4cow (SpacetimeX fork) | `Z4cow::set_initial_lapse_to_W` | CHANGELOG-resistive.md |
| Fourth-order metric interpolation, sources and outer ghost zones in resistive runs with the fourth-order option | `AsterX::use_ho_fv` | CHANGELOG-resistive.md |
| Lighter updates around each implicit stage on a fixed spacetime, on by default since 0.3.0 | `ODESolvers::imex_stage_base_poststep` | CHANGELOG-resistive.md |
| Diagnostics of each implicit stage solve, off by default | `AsterX::debug_mode` | CHANGELOG-resistive.md |

## Status and evidence

| Check | Result | Evidence |
|---|---|---|
| Acceptance suite, 0.3.0 | All 49 active tests were run on the code of AsterX `d670165b` and CarpetX `2f92a9bb7`: 30 on a Mac and 43 on a GPU cluster build, some on both. All 49 pass. The fourth-order test that failed on the GPU build up to 0.2.3 passes there: the suite now runs it on eight ranks next to runs on one rank, and the two agree in every digit | Section "Acceptance suite" below |
| Time per step, 0.3.0 against 0.2.3 | A magnetized torus at fourth order on 8 GPUs, `IMEX32L`: a development state of 0.3.0 takes 0.1996 ± 0.0003 of the time of 0.2.3. A star with an evolved spacetime takes 0.765 and a shear flow with mesh refinement 0.467. The cost of the mode itself is in the changelog | CHANGELOG-resistive.md, section 0.3.0, "Speed" |
| Solve at held pressure, 0.3.0 | The torus case at fourth order on which 0.2.3 stops early with `ARK436L2SA` runs to 100 M on 8 GPUs with each of the three integrators, one run each, on a development state. Stage solves still fail in cells at the magnetization caps, and more of them as the run goes on | KNOWN-LIMITATIONS-resistive.md, section 6 |
| Electric field in excised cells, 0.3.0 | On a torus around a hole of spin 0.9375 at fourth order, the tau clamp added 0.017 to the energy in 200 M instead of 150. This is one physical case. On the metric of FishboneMoncriefIDX at the same spin a fourth-order run stopped at 10.4 M | KNOWN-LIMITATIONS-resistive.md, section 5 |
| Checkpoints of 0.2.3, 0.3.0 | A development state of 0.3.0 recovered three checkpoints of a shock tube written by 0.2.3, on a laptop, and ran on. Not tested on more than one process, with mesh refinement, with an evolved spacetime or on GPUs | CHANGELOG-resistive.md, section 0.3.0, "Removed" |
| Acceptance suite, 0.2.3 | All 49 active tests were run on the code of AsterX `9f7c8b9f`: 27 on a Mac, 29 on a GPU cluster build, seven on both. 48 pass. The other one, a fourth-order test, meets its limits on the GPU build but fails there because its comparison of one and eight ranks was not run; that comparison agrees exactly on a second Mac, at 32 and 64 cells | Section "Acceptance suite" below |
| Results without the shock fallback, 0.2.3 against 0.2.2 | The 27 suite tests that run on a Mac give the results of 0.2.2 bit for bit: 17 in their data files, and nine that write none in their result lines. One test writes neither. Two runs of the refusal test stop at start in 0.2.2 and now run, so they have no partner. On the GPU build every number that the suite's checkers measure equals that of 0.2.2, except one sum in its last digit and the covered cells of the Schwarzschild test, which now stand in a log field of their own | CHANGELOG-resistive.md, section 0.2.3, "Tests" |
| `AsterX::use_uct` in resistive runs, 0.2.3 | On a 2D magnetic rotor, `yes` and `no` give the same checkpoint bit for bit, at fourth order and at second order with an upwind and with a flux-CT reconstruction (one process, one level). The same holds on one GPU, where the runs also equal those of 0.2.2 bit for bit | CHANGELOG-resistive.md, section 0.2.3, "Tests" |
| Low order at shocks, 0.2.3 | On the same rotor at fourth order, with 20 to 23% of the cells flagged at the last step: with the fallback on, density, energy, S_x and S_y are within 0.2% of the largest value of each, B^x within 3% and B^y within 8%, of a run at low order everywhere (S_z and B^z are zero in this 2D test). No suite test covers the setting | CHANGELOG-resistive.md, section 0.2.3, "Tests" |
| Acceptance suite, 0.2.2 | All 49 active tests were run on the code of AsterX `5a9ef239`: 27 on a Mac, 29 on a GPU cluster build, seven on both. 48 pass. The other one, a fourth-order test, meets its limits on the GPU build but fails there because its comparison of one and eight ranks was not run | Section "Acceptance suite" below |
| Failing cells under a finer level, 0.2.2 | A two-level black-hole test that stopped 0.2.1 at step 8 runs to its end, and a failing cell that nothing covers still stops the run on the eighth step in a row, on a Mac and on one GPU. On the Mac also with 2 and 4 processes, three levels, moving levels and restarts. Not tested on several GPUs or in a long run | Project test records (not public) |
| Fourth-order implicit step, 0.2.2 | With `IMEX42L` or `ARK436L2SA`, a charged vortex with ghost cells filled by a routine stopped 0.2.1 in steps 4 to 12 where conductivity times time step was 312 or more, and with `ARK436L2SA` also at 94. With `IMEX32L` it did not stop. With the fix it runs its 16 steps, at products of 3e3 and 3e4, with an error of 3e-8 | METHODS-resistive.md, section 5 |
| Magnetically arrested torus, 0.2.2 | 50 M on GPUs with caps of 100 and 1000 at conductivity 1e6, on a commit from before the two fixes: no reset after the first step. The horizon rates at 10, 20 and 50 M are within 0.5% of those of the 0.2.1 run at conductivity 1e4 with caps of 100 and 200 | Project test records (not public) |
| Acceptance suite, 0.2.1 | The 25 active tests of the suite's quick group were run again on a Mac, on the code of AsterX `73368fed`, and all pass. The repair test and the refusal test gained three runs for the tau clamp; no test was added. The repair test was also run on a GPU build of this code and passes. The other 24 active tests were not run again | Project test records (not public) |
| Tau clamp off and on, 0.2.1 | Off: five suite tests on a Mac give the same results as the 0.2.0 executable. On: four runs on a Mac are byte-identical in all 349 data files to runs of the earlier test build, whose code ran the torus to 400 M; on GPUs, after 320 steps of that torus every physical norm agrees with the earlier build to 8.3e-8 or better | Project test records (not public) |
| Acceptance suite, 0.2.0 | 48 of the 49 active tests pass at AsterX `822a6a48`, CarpetX `23c728657` and SpacetimeX `173f809e`; the Mac build differs from these only in documentation, one comment and test files. The other one, a fourth-order test, meets its convergence limits on the GPU build but fails there because its comparison of one and eight ranks was not run; that comparison agrees exactly on the Mac build | Section "Acceptance suite" below |
| Archived tests, 0.2.0 | Result of the 14 archived tests on the 0.2.0 code: 13 pass and 1 fails. Two of the 13, the Balsara 5 shock tube and a convergence study of a vortex, finished after the 0.2.0 release. The one that fails compares the compiled code of ideal-mode routines with 0.1.0 and reports the rewrite of the source-term file; the owner accepted that result. | Section "Acceptance suite" below |
| Acceptance suite, 0.1.0 | All 40 tests pass at AsterX `fe9d7afc` and CarpetX `9433113c`: 33 kept from 0.0.1 and 7 new. 14 tests of the 0.0.1 suite were retired from the active table, with their files kept, and 2 became runs of a kept test. The one test that uses Z4cow ran at SpacetimeX `00ca4279` | Section "Acceptance suite" below |
| Suite platforms | For 0.2.0: a GPU cluster build with the compilers of the 0.1.0 GPU build, and one Mac (Apple silicon) for the CPU tests; no CPU cluster was used. For 0.1.0: CPU: a Linux cluster with 64-bit Arm processors, GCC 14.2.0 and MPICH 5.0.2. GPU: a Linux cluster with 64-bit Arm processors and NVIDIA GPUs of compute capability 10.0, GCC 15.3.0, CUDA 13.3 and Open MPI 5.0.11. Mac: Apple silicon, for the CPU evidence of the 4 bit-identity tests. Each cluster used its own option list, not the steps under "Build" | Project test records (not public) |
| New tests of 0.1.0 against 0.0.1 | Each of the 7 new tests fails on 0.0.1, as predicted when the test was written; one run was added later (section "Acceptance suite") | Project test records (not public) |
| Two further acceptance tests | Written separately from the implementation; their contents were not shown to its developers. Both passed on the code before the magnetization cap was added. One passed under the tolerance rule stated in its own README, not the rule its checker coded | Project test records (not public) |
| Magnetization cap off | Checked for 0.0.1: with the cap off, which is the default, the Balsara 1 output is byte-identical to that of the code without the cap, on one and on four ranks | Project test records (not public) |
| Build and first run | Checked for 0.0.1 on one Mac (Apple silicon, Homebrew GCC 15.3.0, Open MPI 5.0.9), without a GPU: on 15 and 16 December 2026 for the code before the cap, and on 17 December 2026 at `d3d27309`. The steps were not re-checked for later releases | "Get the code and build" and "Run a first problem" pages |
| Ideal runs unchanged | For 0.2.0, the ideal-mode output test compared 2333 files of 25 ideal runs on a Mac with the output of 0.1.0. 24 runs are byte-identical. One run, an Alfvén wave on a periodic domain, differs in 120 files by at most 5.3e-15; the cause is the CarpetX fix for ghost points on periodic boundaries: of two builds that differ in that fix alone, the one without it gives the 0.1.0 output and the one with it gives the 0.2.0 output. The order of scheduled routines is unchanged. The changelog marks the fixes that reach ideal runs. One more check, of the compiled code of ideal-mode routines, reports a changed set of functions in the source-term file, as expected from the rewrite of that file for the fourth-order settings; the default path has the same floating-point operations as before, and a star run at the default order gives byte-identical output in 108 files. For 0.1.0, the ideal-mode output test compared 2333 files on the Mac CPU run, all byte-identical to the output of a build from before resistive mode existed. On the GPU build the same test compared 2310 files, with a largest difference of 2.2e-15 | "AsterX for Einstein Toolkit users" page; project test records (not public) |
| Balsara 1 at conductivity 1e6 | Measured for 0.0.1: differs from the ideal run by up to 0.055 in density and 0.026 in B_y. The cause, found after the 0.0.1 release tests, is how the resistive flux is built at cell faces. No later release changes it | "Run a first problem" page, section "Compare with the ideal run" |
| CarpetX fixes on GPUs | Checked for 0.2.0: four tests of periodic boundaries pass; six runs recovered from a checkpoint equal the uninterrupted run; four runs with a refined box at a periodic boundary agree with the same run shifted by half a domain to 2.2e-14 or better; twelve runs of an oblique charged wave in a periodic box finish | Project test records (not public) |
| Black-hole torus to 300 M | Checked for 0.2.0 at conductivity 1e4, with the magnetization cap on: the run finishes with the speed switch off and stops at 243.0 M with it on | KNOWN-LIMITATIONS-resistive.md, section 5 |
| Magnetically arrested torus, 0.2.1 | At conductivity 1e4, with the magnetization cap and the tau clamp on. Speed switch off: the run completed its planned 1,000 M with no reset after the first step. Speed switch on: stopped at 34 M, because the clamp acted on every step far outside the horizon | KNOWN-LIMITATIONS-resistive.md, section 5 |
| One and four ranks | Checked for 0.0.1: the conductivity 1e6 run gave bit-identical output on one and four ranks | "Run a first problem" page |

## Acceptance suite

For 0.3.0 the suite has the same 64 tests, 49 active and 15 archived. The runs of the evolved charge mode and of the projected output are gone. The excision test gained four runs: two for the solve at held pressure and two for the electric field that evolves in excised cells. All 49 active tests were run, on AsterX `d670165b`, CarpetX `2f92a9bb7` and SpacetimeX `6295b052`: 30 on a Mac and 43 on the GPU cluster build, some on both. All 49 pass. The test that failed on the GPU build from 0.2.0 to 0.2.3 (described below for 0.2.0) failed there again in the first run, which had it on one rank. The suite now runs it there on eight ranks and eight GPUs next to runs on one rank, a change that touches no other test. In a job of its own with the same program it passes: the 14 compared fields are equal in every digit at 32, 64 and 128 cells, and the lowest order between 64 and 128 cells is 3.89, against a limit of 3.80. In the 29 tests that the GPU build ran for 0.2.3 too, no other verdict changed. Three runs of the excision test need two more thorns; they pass on the GPU build and in a second Mac build that has these thorns. No CPU cluster was used for this run. CHANGELOG-resistive.md, section 0.3.0, "Tests", lists the numbers that moved against 0.2.3.

For 0.2.3 the suite has the same 64 tests, 49 active and 15 archived, with the same runs and limits. Two tests changed with the code. The refusal test now requires that two parameter files which 0.2.2 refused start and name their edge field. The Schwarzschild excision test reads the new log field for covered cells. All 49 were run: 27 on a Mac and 29 on the GPU cluster build, with seven on both. 48 pass; the one that fails does so for the reason given below for 0.2.0. On a second Mac its results on one and on eight ranks agree exactly at 32 and 64 cells. That run stops at 64 cells and misses the order limit there, which the GPU build meets with 128 cells.

For 0.2.2 the acceptance suite has 64 tests: 49 active and 15 archived. One active test is new, the charged vortex at conductivity 1e5 next to faces that a routine fills. The test of the speed switch is archived. The Schwarzschild excision test gained three runs and the repair test one; two of the four are for the caps at fourth order. The runs that tested removed settings are gone. All 49 were run: 27 on a Mac and 29 on the GPU cluster build, with seven on both. 48 pass; the one that fails does so for the reason given below for 0.2.0.

No test was added for 0.2.1; the table above says which tests were run again.

For 0.2.0 the acceptance suite has 63 tests: 49 active and 14 archived. The 49 are the 40 tests of 0.1.0 and 9 new tests of fourth-order convergence and of div B at fourth order. The limits of the 9 new tests are proposed values, not yet fixed like those of the other tests. 48 of the 49 pass. 27 pass on the GPU cluster build and 24 on a Mac (Apple silicon); three of them, a pointwise test and the two excision tests, pass on both. The Mac build differs from the tested commits only in documentation, one comment and test files of CarpetX.

The test that fails follows a charged vortex and measures the convergence order both on the whole domain and near the outer boundary. On the GPU build every gated quantity converges at order 3.86 or better between 64 and 128 cells, against a limit of 3.80. Near the boundary the test averages the error over the outer band, r >= 4.5 on a domain that ends at 5. The outermost layer of cells alone converges more slowly there, at about order 3.1 for the charge. The test also compares runs on one and eight ranks. The GPU cluster runs used one rank and had no eight-rank partner, so the comparison could not be made there, and the test counts that as a failure. On the Mac build of the 0.2.0 code the two agree exactly at 32 and 64 cells, in both charge modes: 60 fields, 614,400 cell values, largest difference 0. So the convergence orders are shown on the GPU build and the rank agreement on the Mac, not in one passing run of the test. The test failed in the same way on the GPU cluster before the last 0.2.0 fixes. Since 0.3.0 the suite makes the comparison on the GPU build too, and the test passes there in one run (above).

Ten of the active tests were also checked against their 0.1.0 results. All ten pass on both versions, and most of the values compared agree to about 1e-7 or better.

The 14 archived tests last ran for 0.0.1. They are not part of the release requirement, but they were run again on the 0.2.0 code. Their result: 13 pass. One fails: it compares the compiled code of ideal-mode routines with 0.1.0, and it reports 2 functions removed and 13 added, all in the source-term file, which 0.2.0 rewrote for the fourth-order settings (see "Ideal runs unchanged" in the table above). The owner accepted that result, and the 0.2.0 Mac build is the new reference for this test. Two of the 13, the Balsara 5 shock tube and a convergence study of a vortex, finished after the 0.2.0 release; their results are identical to those of 0.0.1.

For 0.1.0 the acceptance suite had 40 active tests: 33 kept from the 0.0.1 suite and 7 new tests, one per claim of that release. 14 tests of the 0.0.1 suite were retired from the active table; their files are kept. 2 more, both start-up refusal tests, became runs of a kept test, which accounts for the 49 tests of 0.0.1. Each new test fails on 0.0.1, as predicted when the test was written. One run of the refined-mesh test is an exception: the recovery with `Cactus::recovery_mode = strict`, which is the run that separates 0.1.0 from 0.0.1 for the checkpoint-recovery fix, was added after a trial on both versions and runs on the Mac only. Thresholds were fixed before any run on the release candidate; the changes made after that are recorded in the project test records. All 40 tests pass. 36 tests pass on a CPU cluster build and, where the test needs one, a GPU cluster build. The other 4 tests have their CPU evidence from a Mac (Apple silicon) run, by the owner's decision: the CPU cluster used for 0.1.0 is accepted in place of the earlier ones for the 36 tests only. The 4 are the comparisons of ideal-mode output and of the schedule tree with the code from before resistive mode existed, a CarpetX presync validity check on ideal and resistive schedules, and a frozen-evolution test of the implicit integrators. The ideal-mode output comparison also passes on the GPU build. Every resistive run must also finish with finite output and no failed primitive recovery, with four exceptions. Tests of refusals stop by design. The evolving-spacetime test allows a bounded count of flagged implicit stages in the cold atmosphere. The control arm of the Schwarzschild excision test runs without excision and allows flagged cells that the repair resolves. On the GPU build the pointwise recovery test at fixed electric field accepts 2 failed samples of 10,000 at each of the adiabatic indices 4/3 and 5/3, all at Lorentz factor above 5.

The table lists the active tests of 0.3.0, which are those of 0.2.2 and 0.2.3. All groups but "Fourth order in space and time" were already in 0.1.0.

| Group | Tests | What passing means |
|---|---|---|
| Pointwise formulas | Ohm's-law current; electromagnetic stress-energy; the implicit stage; primitive recovery at fixed electric field; face fluxes; implicit and explicit source terms on curved metrics; the edge-field helpers of second-order upwind constrained transport (8 tests) | Agreement with an independent implementation, to between 1e-10 and 1e-14 relative depending on the test, on random states and random curved metrics; the upwind helpers pass 89 checks ported from their standalone unit tests |
| Recovery robustness | A census of 100,000 random admissible states with conductivity times time step from 1e-3 to 1e8 | No recovery failure in the census |
| Smooth problems with exact solutions | Uniform electric field decaying by Ohm's law; telegraph waves, travelling (1D and oblique 2D) and slowly diffusing; the circularly polarized Alfvén wave on a uniform grid and on two refinement levels; resistive damping of an Alfvén wave; the `IMEX42L` integrator on these problems; second-order upwind constrained transport on the oblique 2D telegraph mode | Agreement with the exact discrete solution to 1e-12, or a measured convergence order of at least 1.9 to 1.95 (lower bounds for a few stiff cases, and 0.8 with the `minmod` limiter); at least 3.9 in space for the fourth-order option where it applies |
| Shocks and strong fields | The Balsara 1 shock tube along x, y and z at conductivity 1e2 to 1e8; Balsara 1 with `IMEX42L` at conductivity 1e6 (50, 100 and 200 cells) and 2e6 (200 cells); a magnetic rotor and a cylindrical blast wave in 2D; a magnetized TOV star on a fixed metric with two refinement levels | The run finishes; at conductivity 1e8 the Balsara 1 error, measured against a fine ideal run, stays within 1.5 times the ideal code's own error at the same resolution; `IMEX42L` matches `IMEX32L` from the same build within fixed thresholds; div B at most 1e-12; the star's central-density drift within 1.5 times the ideal drift |
| Fourth order in space and time (new in 0.2.0; the last test new in 0.2.2) | `ARK436L2SA` with the fourth-order option: convergence in time at low, high and very high conductivity; convergence in space on a charged vortex, on the whole domain and near the outer boundary, on an oblique periodic wave and on a curved fixed metric; div B on a magnetic loop and a magnetic rotor (9 tests); the charged vortex at conductivity 1e5 next to faces that a routine fills (1 test) | A measured order of at least 3.8, and at least 2.8 for the electric field in time at very high conductivity; where the order is reduced at high conductivity, an error no larger than that of `IMEX32L`; div B at most 1e-12 with `AsterX::n_dBstagpv_iters = 18`; an error of the electric field of at most 1e-6 after 16 steps in the last test |
| Evolving spacetime | A magnetized TOV star with Z4cow and `IMEX42L` at conductivity 1e6 for 800 steps, to t = 200 M | Agreement with a stored `IMEX32L` reference within fixed thresholds |
| Excision | Uniform electric field on a flat metric for 20 steps, with every cell excised by a uniform lapse below `Con2PrimFactory::alp_thresh`, with parameter refusals; a two-level Schwarzschild box for 10 steps with lapse-threshold and mask excision and second-order upwind constrained transport; the same box for 12 steps with cells that fail on every step, and for 12 steps at fourth order with both caps | The electric field in excised cells follows the exact decay; excised cells hold the black-hole interior state; `RESISTIVE-REFUSE-EXCISE-PARAMS` stops the refused settings; div B at most 1e-12 relative; failing coarse cells under the finer level do not stop the run, and failing cells that nothing covers stop it on the eighth step in a row; at fourth order the caps act on both levels, and no cell is above a ceiling after the repair. Long-time excision on Kerr-Schild data is not covered |
| Charge | Charge carried by the flow in 1D, obliquely, on a curved metric and across a refinement boundary | Charge conserved to round-off and charge errors converge |
| Refined mesh, repair, restart and run safety | Refined-mesh refusals and the `CarpetX::restrict_during_sync = no` warning; checkpoint recovery of a refined run with `CarpetX::restrict_during_sync = no` and `yes`; checkpoint and restart, bit-identical at constant conductivity and correct across a conductivity change; end-of-step entropy reset and repair totals; detection of non-finite values | `RESISTIVE-REFUSE-AMR-REFLUX`, `RESISTIVE-REFUSE-AMR-NO-RESTRICT-FLUXES` and `RESISTIVE-WARN-AMR-NO-RESTRICT-SYNC` appear as expected; a recovered run equals the uninterrupted run byte for byte; bit-identity or agreement to the stated tolerance |
| Ideal mode unchanged, and driver checks | Ideal-mode output and schedule tree compared with an earlier build; a CarpetX presync validity check on ideal and resistive schedules; a frozen-evolution test of the implicit integrators (4 tests) | Byte-identical ideal output and the same schedule tree. For 0.2.0 this comparison ran on the Mac only, on three ideal runs (162 files) against the development code from before the 0.2.0 fixes; the comparison with 0.1.0 is in the row "Ideal runs unchanged" above, and a GPU build was last compared with a build from before resistive mode for 0.1.0. No presync validity error; state unchanged from iteration 0 to the last with `freeze_evolution = yes` |
| Refusals | Unsupported combinations (equation of state, integrator, subcycling with refinement, and others); second-order upwind constrained transport with one ghost zone (`RESISTIVE-REFUSE-UPWIND-CT-2ND-GHOSTS`) | The run stops at start-up or at runtime with the named `RESISTIVE-REFUSE-` tag |

Two tests of the 0.0.1 suite, shown below from the run in which the 0.0.1 suite passed. The Balsara 1 figure adds one run from outside the suite:

![Balsara 1 shock tube at t = 0.4: B^y and density for conductivity 0 and for 1e2 to 1e8 at 400 cells, with an ideal run at 1600 cells as reference](Docs/figures/resistive-balsara1.png)

*Balsara 1 shock tube.* B^y (left) and density (right) at t = 0.4 on 400 cells, for conductivity 0 and for 1e2 to 1e8. The dashed line is an ideal-MHD run on 1600 cells. At conductivity 0 no current flows, so the field does not act on the fluid. The B^y jump splits into two fronts that move at the speed of light and stand at x = ±0.4, and the density shows a shock tube without magnetic pressure. Between each light front and the nearest fluid wave the density is off its initial value by up to 0.025. At conductivity 1e2 resistivity broadens the waves; from 1e4 up the curves follow the ideal run, including the density wiggles between the contact and the slow shock. The conductivity-0 run was added for this figure: it uses the suite's Balsara 1 setup and the 0.0.1 code, but it is not an acceptance test, and nothing checks it.

![Self-similar current sheet: B^y from the code against the erf solution of the diffusion limit at four times, conductivity 100, 400 cells](Docs/figures/resistive-current-sheet.png)

*Self-similar current sheet.* B^y at conductivity 100 on 400 cells, at t = 1, 3.25, 5.5 and 10. Circles are the code (every 6th cell); lines are the erf solution of the diffusion limit (Bucciantini and Del Zanna 2013, on the "References" page). The 0.0.1 suite gated this test on self-convergence, with a measured order of at least 1.9 on 400, 800 and 1600 cells; the comparison with erf was recorded only. The 0.1.0 suite does not run this test.

The suite's scripts and run records are not part of this release.

## Get the code

| Repository | Address | Branch | Commit |
|---|---|---|---|
| AsterX | `https://github.com/tvh0021/AsterX` | `resistive/stable` (tag `resistive/v0.3.0`) | the commit of the tag |
| CarpetX | `https://github.com/tvh0021/CarpetX` | `resistive/stable` (tag `resistive/v0.3.0`) | `05b25d2e5c0dcec64db529b9d4f4df005ce31496` |
| SpacetimeX | `https://github.com/tvh0021/SpacetimeX` | `resistive/next` (tag `resistive/v0.3.0`) | `6295b05282d015df392e8256b539caba7bd6bd41` |

In your Cactus tree, fetch the branch into each checkout and check out the pinned commit. If a checkout already has the remote `resistive` from the 0.1.0 steps, leave out its `git remote add` line:

```bash
cd "$CACTUS/repos/AsterX"
git remote add resistive https://github.com/tvh0021/AsterX
git fetch resistive resistive/stable
git fetch resistive tag resistive/v0.3.0
git checkout --detach resistive/v0.3.0

cd "$CACTUS/repos/CarpetX"
git remote add resistive https://github.com/tvh0021/CarpetX
git fetch resistive resistive/stable
git fetch resistive tag resistive/v0.3.0
git checkout --detach resistive/v0.3.0

cd "$CACTUS/repos/SpacetimeX"
git remote add resistive https://github.com/tvh0021/SpacetimeX
git fetch resistive resistive/next
git checkout --detach 6295b05282d015df392e8256b539caba7bd6bd41
```

The commits above are the tags. AsterX is given by its tag because this file is part of the tagged commit and cannot hold that commit's hash; `git rev-parse resistive/v0.3.0^{commit}` prints it. The 0.3.0 tests ran on AsterX `d670165be771388c90cad6d277671e157858f745` and CarpetX `2f92a9bb72d13738d036de52510a9004a36d5076`. The AsterX tag of 0.3.0 differs from the tested code only in release text, in five Markdown files; its CarpetX commit differs from the tested one only in two README files. The 0.2.3 tests ran on AsterX `9f7c8b9f36b56200e98e211b1d8c2eef11e1c406` and CarpetX `684efae3dc205bbfbace652f8788b030480f4fcc`. The AsterX tag of 0.2.3 differs from the tested code only in release text, one parameter description, one comment and the CarpetX branch name in a thornlist; its CarpetX commit differs from the tested one only in two README files. The 0.2.2 tests ran on `5a9ef239c3a2991d1864da6eaea7efc822e2d95b`, and its tag also differs only in release text. The SpacetimeX commit is that of 0.2.0 and carries the later tags too. The 0.2.0 tests ran on AsterX `822a6a4839078243205bfee306e49f52308f6b2d`, CarpetX `23c7286577aa8e75e777f86ff16c47f4a6572291` and SpacetimeX `173f809e10bf1b460ae2bb9a400a463b8f57b6c6`. The 0.2.0 tag of AsterX differs from its tested commit in documentation and in one line of the thornlist `scripts/asterx.th`, which adds the thorn `CarpetX/TestODESolversIMEX` (tests of the IMEX integrators). The CarpetX tag differs from its tested commit only in README files. The SpacetimeX tag is the merge of the tested commit and holds the same files.

A thornlist given to GetComponents does not put the pinned code in place. The stock Einstein Toolkit thornlist has no AsterX and takes its other code from upstream repositories, which do not hold resistive mode or this port of Z4cow. The thornlist of this repository, `scripts/asterx.th`, skips AsterX, takes CarpetX from the `resistive/stable` branch of the fork, and takes SpacetimeX from another repository, without `SpacetimeX/Z4cow`. You can still use GetComponents to make the tree; the checkout above is what puts the pinned code in place. It needs AsterX at `$CACTUS/repos/AsterX` with its thorns linked under `$CACTUS/arrangements/AsterX`, as `scripts/download.sh` does. For runs with an evolving spacetime, add `SpacetimeX/Z4cow` to your thornlist after the SpacetimeX checkout and, if `$CACTUS/arrangements/SpacetimeX/Z4cow` does not exist, create the link with `ln -s ../../repos/SpacetimeX/Z4cow "$CACTUS/arrangements/SpacetimeX/Z4cow"`.

## Build

The mode is part of one Cactus executable built from the checkouts above, with the usual `gmake` call, a thornlist and an option list. Two things differ from a stock build (three up to 0.1.0, which also needs `-I<Cactus>/arrangements/CarpetX/CarpetX/src` in `CXXFLAGS`; from 0.2.0 on AsterX asks for the CarpetX headers itself):

- Name an AMReX install built with the same compiler in `AMREX_DIR`. Without one, `AMREX_DIR = BUILD` makes the thorn `ExternalLibraries/AMReX` build the AMReX release it carries; that route was not checked.
- Point the Open MPI compiler wrappers at the compilers of your option list, and set `CC`, `CXX` and `FC` to the wrappers, as in the lines below. Without this, the CMake step of the ADIOS2 library that Cactus builds calls the Homebrew `mpicc` with its default compiler, Apple clang, which has no `-fopenmp`, and the build stops.

**Libraries built once.** Cactus compiles ADIOS2, openPMD, GSL and the other bundled libraries again in every new configuration. You can build them once per machine, keep them in a folder, and name that folder in the option list (`<LIB>_DIR`, `<LIB>_INC_DIRS`, `<LIB>_LIB_DIRS` and `<LIB>_LIBS` for each library). The option lists of the acceptance suite do this. Its script `extlibs.py` builds the folder with the library thorns themselves, so versions and configure options are those of a bundled build. The lists for the Mac and the GPU cluster name that folder in the entry `EXTLIBS_DIR`.

The whole way from a new machine to a linked program, and what to do after a change, is in `README-COMPILE.md` of the workspace repository, which also holds the acceptance suite and `extlibs.py`.

The first build on a new machine makes the folder and pays the full time. When a library version, a flag or the compiler changes, build the folder again: run `extlibs.py ensure`, then `extlibs.py write` (suite `README.md`, "Libraries built once").

```bash
cd "$CACTUS"
export OMPI_CC=/opt/homebrew/bin/gcc-15 OMPI_CXX=/opt/homebrew/bin/g++-15 OMPI_FC=/opt/homebrew/bin/gfortran-15
export CC="$(command -v mpicc)" CXX="$(command -v mpicxx)" FC="$(command -v mpifort)"
export F90="$FC"
gmake <config> THORNLIST=<your thornlist> options=<your option list> PROMPT=no -j8
```

- Checked for 0.0.1: macOS on Apple silicon, Homebrew GCC 15.3.0, Open MPI 5.0.9, GNU Make 4.4.1. The build took about 10 to 12 minutes on 8 jobs. The steps were not re-checked for later releases.
- Not checked with these steps: Linux, clusters, clang, other GCC and Open MPI versions, ccache, a shorter thornlist. The acceptance suite's cluster builds used their own option lists ("Suite platforms" above).
- Cactus reads the option list when it creates a configuration. After a failed build, remove `configs/<config>` before you build again.
- The thornlist, the option list and the environment of the check are on the "Get the code and build" page.

## Enable and run

Set these four parameters in your parameter file, replacing any `ODESolvers::method` line it already has. Leave out the last line if the file already sets two or more ghost zones:

```
AsterX::use_resistive = yes
ODESolvers::method = "IMEX32L"
AsterX::conductivity_sigma = 1e6
CarpetX::ghost_size = 2
```

- `AsterX::use_resistive`: default `no`. With `no`, nothing resistive is stored, scheduled or checked.
- `ODESolvers::method`: must be `IMEX32L`, `IMEX42L` or `ARK436L2SA`. The default RK2 is refused.
- `AsterX::conductivity_sigma`: zero or positive, default 0.0. Leave the line out and the run uses zero conductivity without a message, which is a different physical problem. The value 1e6 is the one the first-run check used; choose yours for your problem.
- `CarpetX::ghost_size`: the CarpetX default is one ghost zone. A second-order run with Godunov (the default), minmod or monocentral reconstruction needs at least two and stops at start-up without them (`RESISTIVE-REFUSE-UPWIND-CT-2ND-GHOSTS`). A run with `AsterX::use_ho_fv = yes` needs three. Other reconstructions, such as ppm, can need more than two for their own stencil.

### Caps (black-hole accretion, jets, magnetospheres)

**A run with a nearly empty, strongly magnetized region needs two more lines.** Such regions are the funnel of an accreting black hole, a jet, or a magnetosphere. Write:

```
AsterX::resistive_sigma_max = 100
AsterX::resistive_inv_beta_max = 1000
```

- `AsterX::resistive_sigma_max` is a ceiling on b²/ρ. Where a cell exceeds it, the code adds mass.
- `AsterX::resistive_inv_beta_max` is a ceiling on b²/(2p). Where a cell exceeds it, the code adds pressure, that is, heat.
- Without them the primitive recovery fails in that region. A magnetically arrested torus with both off stopped at 37.7 M with `RESISTIVE-FAIL-STREAK`; with these two lines the same torus, at conductivity 1e6, ran its planned 50 M.
- They are off by default because they add mass and heat, which a run that does not need them should not get without asking. The standard magnetized blast wave of our tests has b²/ρ = 100 in the surrounding gas, exactly the ceiling; with both caps built in, the density changed by more than 1% in a tenth of its cells.
- They work at second order and with `AsterX::use_ho_fv = yes`.

A resistive run with both caps off prints `RESISTIVE-NOTE-CAPS-OFF` once at the start. The source of the two values is under "Upgrading from 0.2.1"; how the caps work is under "Magnetization cap" below and in METHODS-resistive.md, section 9.

### Start the run

```bash
export OMP_NUM_THREADS=1
mpirun -np 1 --bind-to none "$CACTUS/exe/cactus_<config>" my-resistive.par > run.out 2> run.err
echo "exit status: $?"
```

- The first-run check used one OpenMP thread per rank. If `OMP_NUM_THREADS` is not set, OpenMP usually starts one thread per core in every rank, so several ranks on one machine compete for the same cores.
- To run in parallel, raise the number after `-np`. A resistive run needs at least one grid box per MPI process. A process without a box stops the run with `RESISTIVE-REFUSE-EMPTY-RANK: no grid box is allocated to MPI process N` (KNOWN-LIMITATIONS-resistive.md, "New in 0.2.2").
- A run that passes the start-up checks prints `INFO (AsterX): RESISTIVE-CFL` and `INFO (ODESolvers): ODE integrator is IMEX32L` near its start.
- A refused setting stops the run with exit status 1 and a `RESISTIVE-REFUSE-` tag that names the setting.
- The electric field is not in the default output. To write it, add `AsterX::Evec` to `CarpetX::out_tsv_vars`.
- The "Convert an ideal parfile" and "Run a first problem" pages run the Balsara 1 shock tube both ways and show what to expect.
- `AsterX/par/Balsara1_shocktube_xdir_resistive.par` is the resistive file of the "Run a first problem" page: the test file `AsterX/test/Balsara1_shocktube_xdir_ppm.par` with the lines `AsterX::use_resistive = yes` and `AsterX::conductivity_sigma = 1e6` added and its `ODESolvers::method` line changed from `RK4` to `IMEX32L`.

## Known limits in brief

Read KNOWN-LIMITATIONS-resistive.md before you rely on a result. It gives evidence for each item.

- One constant conductivity for the whole grid and the whole run.
- Only the `IdealGas` equation of state and the `IMEX32L`, `IMEX42L` and `ARK436L2SA` integrators. Other settings are refused at start-up.
- Refined runs without subcycling must set `CarpetX::do_reflux = no` and `AsterX::restrict_fluxes = yes` (refused otherwise); `CarpetX::restrict_during_sync = no` prints a warning. Subcycling with more than one refinement level is refused. `ARK436L2SA` needs `CarpetX::use_subcycling = no`, also on one level.
- The suite's two excision tests are short: 20 steps with a uniform electric field on a flat metric, and 10 to 12 steps on a two-level Schwarzschild box (with two more thorns also 10 to 17 steps of a cut-down torus around a spinning hole). Long-time behaviour of resistive runs with excision on Kerr-Schild data is not covered by the suite, and no test measures the electric field in excised cells when `Con2PrimFactory::vwlim_BH` is positive on a curved metric.
- At conductivity 1e6 the Balsara 1 shock tube does not reproduce the ideal result, because of how the resistive flux is built at cell faces. Both runs approach the same solution as cells are added.
- With 400 cells the published resistive Balsara 1 file stops at iteration 527 on a non-finite flux value, while the suite's Balsara 1 setup in the figure above runs to t = 0.4 at 400 cells. A diagnosis after the 0.0.1 release tests traced it to a disturbance at the outer x boundary that grows only with resistivity on, through the linearly extrapolated corner ghost cells the file uses in x and y. Setting the y and z boundaries to `"neumann"` avoided it. No later release has a code fix.
- With `IMEX42L` (since 0.1.0) and `ARK436L2SA`, cells where a stage has no admissible solution, for example in cold atmosphere, take the closed-form electric field at the velocity the solve starts from. Since 0.3.0 the code first tries a solve with the pressure held fixed, and takes that field only if this fails too (METHODS-resistive.md, section 2). AsterX counts such a cell as flagged in `RESISTIVE-COUNTERS` in both cases.
- In a magnetized torus around a spinning black hole at conductivity 1e6, run with the magnetization cap on, one cell on the polar axis failed the resistive recovery on 8 consecutive steps after about 3280 steps, and the run stopped. That was before the tau clamp.
- The tau clamp adds energy to the cells it acts on, and it does not limit the action of the magnetization cap (KNOWN-LIMITATIONS-resistive.md, section 5).
- With an excised black hole at high conductivity the tau clamp keeps adding energy next to the excised region up to 0.2.3. Since 0.3.0 the electric field evolves in the excised cells, which lowers this from 150 to 0.017 in the one run to 200 M made with it. This is the default and was tested over long times on one physical case only. At fourth order on the metric of FishboneMoncriefIDX at spin 0.9375 the default fails: the field in the innermost excised cells grows without bound and the run stopped at 10.4 M. For such a run set `AsterX::resistive_excised_drift_vw = 0` or `AsterX::use_ho_fv = no`; neither was followed over a long run. With 0 the test run first reported a flagged solve at 10.2 M, the tau clamp first acted on a cell outside the excised region at 10.6 M and later as far out as r = 6.4 M, and the field in its excised cells was still growing at 37.5 M, where the run ended (KNOWN-LIMITATIONS-resistive.md, section 5).
- The second-order scheme diffuses the magnetic field. In the magnetically arrested torus the magnetic flux on the horizon, averaged over the 1,000 M of the run, was lower than in an ideal-MHD run with another code; the cause was not established (KNOWN-LIMITATIONS-resistive.md, section 5).
- Torus runs at spin 0.9375 and conductivity 1e4 stopped near 216 M with the excision edge at Kerr-Schild r = 1.0 M and reached 300 M with the edge at 1.05 M. Use 1.05 M at this spin.
- Fourth-order convergence in space and time was shown for smooth problems only: on uniform grids, and on two levels for one resistive wave, where the error next to the level edges falls more slowly (CHANGELOG-resistive.md, section 0.2.2). With `ARK436L2SA` the electric field is third order in time where conductivity times time step is large, and full fourth order needs settings that are not the defaults (KNOWN-LIMITATIONS-resistive.md, section 6).
- Fourth order with mesh refinement and excision has one long run in 0.2.3: a black-hole torus to 100 M, from one start state and on one mesh. It reached its planned end, but it does not show that its result is right. KNOWN-LIMITATIONS-resistive.md, section 4, names the shock settings it needed and its failed cells. A development state of 0.3.0 has three more runs to 100 M, one per integrator, from a second start state (section 6 there). The other runs are short. The suite runs 12 steps on two levels around an excised hole without spin, with both caps acting next to the hole and on both sides of the level boundary; one run went to 40 steps, and two runs with a magnetized inflow went to 160 steps (10 M). During the steps no cell was reset, and in the outputs, which are written after the repair at the end of the step, no cell was above a ceiling (step 12 of the suite run, steps 20 and 40 of the longer run, step 160 of the two inflow runs). Between two repairs a point value can pass its ceiling: in a 20-step run with a moving capped patch the recovery inside the step found values up to 0.1% above it. At the start such a run can print `RESISTIVE-REPAIR-REGRID it=0` with resets. They act on the state that the regrid interpolates onto the new finer level before its initial data are written; the initial data are then written on all levels, and the starting state is not affected (0.2.1 prints such a line too).
- On CPU nodes, fourth-order resistive runs with mesh refinement are slow: most processes wait for the few that interpolate at the edges of the finer levels. Use GPUs or second order (KNOWN-LIMITATIONS-resistive.md, section 6).
- Ideal runs with `use_ho_fv = yes` and mesh refinement still lose their order at the refinement boundary; only resistive runs were changed (KNOWN-LIMITATIONS-resistive.md, section 6).
- The documentation runs did not cover mesh refinement, restarts, the fourth-order option or `IMEX42L`.
- The acceptance suite runs with the magnetization cap off, except for the two-level Schwarzschild test, which uses ceilings of 100 and 1000 (100 and 200 in 0.2.0 and 0.2.1), and one repair test.
- Multi-GPU runs are not yet a released feature (KNOWN-LIMITATIONS-resistive.md, section 6).

## Magnetization cap

Two optional ceilings act in the resistive end-of-step repair. `AsterX::resistive_sigma_max` bounds the magnetization b²/ρ: where it is exceeded, the density is raised to b²/`resistive_sigma_max`. `AsterX::resistive_inv_beta_max` bounds b²/(2p): where it is exceeded, the pressure is raised to b²/(2 `resistive_inv_beta_max`). In a cell the recovery solved, the cap makes one pass, like the ceilings in Con2PrimFactory: it raises the density or pressure from the entering b², updates the velocity along B, which leaves b² unchanged up to round-off, and then limits W v to `Con2PrimFactory::vw_lim`. If that last limit acts on a velocity with a component across B, b² grows (b² = B²(1 − v⊥²), and the limit shrinks v⊥) and the ratios can end well above the ceilings: a constructed cell entering at W = 16 with `vw_lim = 8` ends about four times above both. In a cell the repair resets, the drift speed is limited first, so the ceilings hold there. "Hold" means to rounding, with the ideal-MHD b² and with the metric that the code uses at the cell centre, which it interpolates from the vertices. If you compute the ratios with the exact metric, they can read slightly above the ceilings: up to 1.0009 times in a test around a hole with cells of 0.25 M. Both default to 1e100, which keeps the cap off. With the cap on, each repair reports the number of capped cells and the conserved mass, energy and momentum it added in a `RESISTIVE-CAP` line. On a refined mesh these sums include the coarse cells under a finer level, unlike those of `RESISTIVE-REPAIR`, so they are not the amounts that the run gained. With the fourth-order option (`AsterX::use_ho_fv = yes`) the cap acts on the point values, and the change is then carried over to the cell averages. The black-hole torus runs to 300 M used `resistive_sigma_max = 100` and `resistive_inv_beta_max = 200`. The earlier torus runs, which stopped on the polar axis at conductivity 1e6 and near the outer boundary at conductivity 100, used 100 and 10.

## Advanced settings

You do not need these three in a normal run. All can be changed at a restart. METHODS-resistive.md describes the solve and the repair that they belong to.

| Setting | Default | What it limits | When to change it |
|---|---|---|---|
| `AsterX::resistive_imp_tol` | 1e-12 | The error that the implicit solve accepts: the momentum residual divided by the total energy of the cell | Lower it, for example to 1e-14, for convergence tests in which the error of the scheme itself becomes that small. No accretion run needed another value |
| `AsterX::resistive_imp_max_iter` | 30 | The Newton iterations of one attempt to solve the implicit stage in one cell. An attempt that reaches the limit is not yet a failure: the solver tries another starting guess, and then lowers the stiffness until a solve succeeds and raises it back in steps. Only if these fail too is the cell flagged and left to the end-of-step repair. The limit also holds for the ideal-MHD recovery inside the solve | 30 has not needed to be raised in any of our tests, but it is not proven that 30 is always enough. Raise it, for example to 50, if `cap_hits` in the `RESISTIVE-COUNTERS` log lines is large or grows. It counts the interior cells in which the attempt that the solver returned, accepted or failed, used all iterations. Attempts that were discarded on the way and the solves in ghost cells at fourth order are not counted; METHODS-resistive.md, section 4, gives the cases. In the fourth-order tests of the suite, 143 GPU runs with the limit at 30, no returned interior attempt used all 30 (most of these tests ask for 50). In a magnetically arrested torus at second order and conductivity 1e4, the returned attempt used all 30 in a median of at most 24 solves per step over the first 769 M, on a grid of 17 million cells, and the run finished its 1,000 M. (On a refined grid the counter includes coarse cells covered by a finer level, so it gives an upper bound.) A higher limit was not tried there, and there is no number for a fourth-order torus yet |
| `AsterX::resistive_fail_streak_limit` | 8 | The number of consecutive steps on which one cell above the atmosphere density cut may fail. METHODS-resistive.md, section 10, says which failures count. At the limit the run stops with `RESISTIVE-FAIL-STREAK` | Lower it to stop earlier when you look for the cause of a failure. A higher limit lets the run go on with a cell that is reset at every step |

## Documentation

- Start: "AsterX for Einstein Toolkit users", "Get the code and build", "Turn it on", "Convert an ideal parfile", "Run a first problem".
- Method: "How it is built" and the methods pages; METHODS-resistive.md in this repository for the implicit solve and the end-of-step repair, at the level of a method paper.
- Words: GLOSSARY-resistive.md in this repository for the short terms in the code and for the labels, such as `(c6)`, in older commits and logs.
- Reference: parameters, variables, schedule, functions, files, messages, notation.
- Project: "Known limits", "Versions", "References".
- Site: https://tvh0021.github.io/asterx-resistive-docs/

## Licence

AsterX, CarpetX and the SpacetimeX fork are licensed under the GNU Lesser General Public License, version 3, except where a thorn's README says otherwise. The README of the Z4cow thorn in SpacetimeX lists the GNU General Public License, version 2. Each repository carries the licence text in `LICENSE.md` at its root.

## How to cite

- Resistive mode: T. Ha, "AsterX resistive mode", version 0.3.0 (2027), https://github.com/tvh0021/AsterX, tag `resistive/v0.3.0`. Cite it together with the AsterX paper below.
- AsterX: J. V. Kalinani, L. Ji, L. Ennoggi, F. G. Lopez Armengol, L. Timotheo Sanches, B.-J. Tsao, S. R. Brandt, M. Campanelli, R. Ciolfi, B. Giacomazzo, R. Haas, E. Schnetter, Y. Zlochower, "AsterX: a new open-source GPU-accelerated GRMHD code for dynamical spacetimes", Classical and Quantum Gravity 42, 025016 (2025), doi:10.1088/1361-6382/ad9c11, arXiv:2406.11669.

Other papers cited in the documentation include Ji et al. 2025 (subcycling in CarpetX), Shankar et al. 2023 (GRaM-X) and Cheong et al. 2022 (constrained transport). The full list is on the "References" page.

## AI assistance

The resistive mode was developed with AI assistants: Claude (Anthropic), GPT (OpenAI) and Gemini (Google). Under the author's direction, they wrote code, tests and documentation and reviewed one another's work. The author directed the work and made the release decisions.

## Acknowledgements

We thank the AsterX and CarpetX developers. The methods follow the resistive MHD literature listed on the "References" page of the documentation.

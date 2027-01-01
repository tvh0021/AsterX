# Glossary of resistive mode

This file explains the short terms in the resistive code and documentation, and decodes the labels such as `(c6)` or `K003` found in older commits, run logs and project notes. Code comments use the words. Search this file for a label to get the word, and for a word to get the label.

The equations of the implicit solve and the repair at the end of a step are in METHODS-resistive.md.

## Terms

| Term | Meaning |
|---|---|
| s | Square root of the determinant of the spatial metric |
| densitized | Multiplied by s. In code a leading `d` (`dEx`, `dB`) |
| conserved totals | D, S_i and tau of fluid and electromagnetic field together |
| K, lambda, stiffness | K = h alpha sigma and lambda = K W, with h the implicit part of the time step of a stage. The stage is stiff when they are large |
| IMEX | Implicit-explicit Runge-Kutta integrator. The conduction current is implicit, all else explicit |
| stage base, E_* | The state that the explicit part of a stage hands to the implicit solve, and its electric field |
| frozen-velocity field | The closed-form E that solves Ohm's law in a stage for a given velocity (`efield_fixed_velocity`) |
| implicit hook, stage solve | The solve for E and the primitives in one stage (`AsterX_Resistive_ImplicitStep_Solve`, `stage_solve`) |
| pre-check | Test that the stage base can hold a fluid at all, before the solve starts |
| seed | Velocity that the solve starts from |
| rung | Which attempt of the solve succeeded (`res.rung`): 0 Newton from the current velocity, 1 Newton from the ideal-MHD velocity, 2 stiffness continuation, -1 none |
| stiffness continuation | Solving at smaller K first and raising it step by step |
| solve at held pressure | Fallback of the last resort: solve the momentum equations for the velocity with the pressure fixed (`implicit_stage_hold`). Only with an explicit first stage (`IMEX42L`, `ARK436L2SA`) |
| flagged cell | A cell whose stage solve failed |
| fixed-E recovery (con2prim) | Primitive recovery with the stored E. Outcome 0 closed, 1 adjusted (a floor acted), 2 failed |
| saved primitives | `saved_prims`, the last recovered state of a cell |
| repair | The one routine at the end of each step that changes conserved values: tau clamp, atmosphere reset, caps, failure count |
| tau clamp | Raising the energy of a dense cell just above the smallest value that holds a fluid |
| atmosphere reset | Replacing the fluid of a cell by the atmosphere at rest, E and B kept |
| caps | Optional ceilings on b^2/rho and b^2/(2p). Unrelated to `cap_hits`, which counts solves that used every iteration |
| fail streak | Number of steps in a row in which a cell still failed |
| excised cell | A cell inside a black hole whose fluid is set to a fixed interior state. In resistive runs its E is still computed. By default the fluid there gets the drift velocity E x B / B^2, so Ohm's law relaxes E along B and leaves E across B to Maxwell's equations (up to a speed limit). With `AsterX::resistive_excised_drift_vw = 0` it gets the velocity of `vwlim_BH`, and all of E relaxes toward the value that velocity gives |
| covered cell | A coarse cell under a finer refinement level |
| derived charge | The charge density is the divergence of E, not an evolved variable |
| Psi, psi_E | `Psi` is s times the scalar potential of the gauge. `psi_E` was the cleaning field of the removed evolved charge; where it is still an argument it is 0 |
| IG | Optional record of the gauge source integrated in time (`gauge_register`) |
| HLL, light-cone speeds | The face flux used by resistive runs, with the speeds of light as its wave speeds |
| flux-CT, upwind CT (UCT) | The two forms of the edge electric field that keeps the divergence of B at zero |
| HOFV | Higher-order finite volume (`use_ho_fv`): fourth-order runs, which evolve cell averages |
| point values (`_pv`) | Values at the cell centre, as opposed to cell averages |
| A_d | Operator from point values to cell averages: value plus 1/24 of the sum of the second differences |
| D_d | The way back, by a fixed number of iterations (`n_conspv_iters`) |
| shock mask (`LOflag`) | Cells and faces flagged by the shock detector, treated at low order |
| Ediag, QJoule | Output only: electric field and Joule heating from the mean conduction current of a step |

## Equation tags

The tags come from the equation list of the design phase (December 2026), which is not in this repository. The letter gives the part: a evolution, b Ohm's law, c time stepping, d primitive recovery, e fourth order. The code has moved on since that list, so this table says what each tag stands for today.

| Tag | Words | Today |
|---|---|---|
| (a1) | Evolved variables | `interface.ccl` |
| (a2) | Electric field groups: `dEvec`, `Evec`, `Eflux_*` | `interface.ccl` |
| (a3) | Ampere's law for the densitized E, with its source terms | `resistive_sources.hxx`, `.cxx` |
| (a4) | Flux of E | `resistive_flux.hxx` |
| (a5) | Faraday's law through the vector potential | `rhs.cxx`, `computeBfromA.cxx` |
| (a6) | Lorenz gauge equation | `rhs.cxx`, shared with ideal runs |
| (a7) | Stress-energy of fluid and field, and its 3+1 projections | `resistive_em.hxx`, `resistive_grid.hxx` |
| (a8) | Fluid fluxes and sources | `resistive_flux.hxx`, `resistive_sources.cxx` |
| (a9) | Entropy carried along as an extra variable (`DEnt`) | in the code |
| (a10) | Stress-energy handed to the spacetime solver, and geometric sources | `resistive_tmunu.cxx`, `resistive_em.hxx` |
| (a11) | HLL flux with light-cone speeds | `resistive_fluxes.cxx` |
| (a12) | Edge electric field (flux-CT and upwind CT) | `resistive_edge_emf.*`; upwind CT now also runs at second order with some reconstructions |
| (a13) | Switch of the dissipation speed from light speed to fluid speeds | **Removed.** An old comment in `resistive_sources.cxx` used this tag for the derived charge, (a14-d) |
| (a14-d) | Derived charge | `resistive_charge.hxx` |
| (a14-e) | Evolved charge equation | **Removed** |
| (a15-e) | Which charge enters Ampere's law | **Removed** with the evolved charge |
| (a16-e) | Cleaning equation of the electric field | **Removed.** Old comments also used this tag for the charge mask, which belongs to (a14-d), and for the fourth-order derivative (`resistive_fd.hxx`) |
| (a17-e) | Known costs of the evolved charge | **Removed** |
| (b1) | Covariant Ohm's law | `resistive_ohm.hxx` |
| (b2) | Current, split into convection and conduction | `resistive_ohm.hxx` |
| (b3) | What is explicit and what is implicit | convection explicit, conduction implicit |
| (b4) | Electric field in the fluid frame, and the Joule rate | `comoving_e2` |
| (b5) | One constant scalar conductivity | `conductivity_sigma` |
| (b6) | Ideal limit and relaxation rates | background, no code of its own |
| (b7) | Initial electric field | `initial_E_type`, default E = -v x B |
| (b8) | Diagnostic E and Joule heating | `resistive_diagnostics.cxx` |
| (c1) | Form of an IMEX stage | CarpetX ODESolvers |
| (c2) | Tableau IMEX32L, the default | CarpetX `imex_tableaux.hxx` |
| (c3) | Tableau IMEX42L | CarpetX `imex_tableaux.hxx`; ARK436L2SA came later and has no tag |
| (c4) | What the integrator calls at each stage | CarpetX `odesolvers_solve.cxx` |
| (c5) | The implicit stage equation | `resistive_implicit.*` |
| (c6) | Frozen-velocity field | `efield_fixed_velocity` |
| (c7) | Energy and momentum moved by a stage | identities for checks |
| (c8) | Source of E at a stage with no implicit part | `implicit_rhs_E` |
| (c9) | Stability facts of the tableaux | background |
| (d1) | Subtracting the field from the conserved totals | `resistive_c2p.hxx` |
| (d2) | Fixed-E recovery and its admissibility test | `resistive_c2p.hxx` |
| (d3) | Fixed-E recovery as an ideal recovery with B set to 0 | `resistive_c2p.hxx` |
| (d4) | Unknowns of the stage solve: w = W v | `resistive_implicit.hxx` |
| (d5) | Residual of the stage solve (momentum equations) | `stage_eval` |
| (d6) | Jacobian of the stage solve | `stage_jacobian` |
| (d7) | Solver policy: Newton steps, acceptance, fallbacks | `stage_solve`; later changes are in METHODS-resistive.md |
| (d8) | Four-unknown form for a tabulated equation of state | **Not built** |
| (d9) | What the recovery may write between stages | `resistive_con2prim.cxx` |
| (d10) | Floors and atmosphere in the presence of E | `resistive_repair.cxx` |
| (d11) | Repair at the end of the step | `resistive_repair.cxx` |
| (d12) | E of a failed cell | `resistive_implicit.hxx`; with an explicit first stage it now takes the solve at held pressure |
| (e1) | Operator A_d, point values to cell averages | `hofv_cell_avg_Ad` |
| (e2) | Operator D_d, cell averages to point values | point values of the state |
| (e3) | E is converted in its densitized form | `dEvec`, `dEvec_pv` |
| (e4) | The stage is solved on point values | `resistive_implicit.cxx` |
| (e5) | Adding the change of a stage to the cell average | `AsterX_Resistive_ImplicitStep_Write` |
| (e6) | Checks that a stage closes on itself | tests |
| (e7) | Which states the solve may rely on | `resistive_implicit.cxx` |
| (e8) | Stage-0 source at fourth order | `AsterX_Resistive_ImplicitRHS_Eval` |
| (e9) | Edge value to line average, applied once | `rhs.cxx` |
| (e10) | Shock mask of the conversions | `LOflag` |
| (e11) | Charge density at fourth order, with its shock-face masks | `resistive_init.cxx`, `resistive_charge.hxx` |
| (e12) | Reconstruction of E at fourth order | `resistive_fluxes.cxx` |
| (e13) | Floors and repair at fourth order | `AsterX_Resistive_RepairApplyHO` |

## Other labels

| Label | What it stood for |
|---|---|
| v1, version 1 | The first resistive design: ideal-gas equation of state only, one constant scalar conductivity |
| equation set, sec. 0 | The conventions part of the equation list: signature, index and cross-product rules, densitization |
| Bug A1, HOFV-BC-001 | Fixed bug: the shock indicator was extrapolated into physical ghost cells, where it must be 0 (`computeBfromA.cxx`) |
| Bug A2, HOFV-ORDER-001 | Fixed bug: physical ghosts of the staggered B stayed at their first value while the point values were iterated, which lowered the order (`computeBfromA.cxx`) |
| K7, row K7 | Unit tests of the flux and source kernels |
| row 272 | The routine that gives the source of E at a stage with no implicit part, (c8) |
| row 274 | In resistive runs `AsterX_Con2PrimGroup` only computes B from the vector potential |
| B16 | The check that the number of stages taken matches the tableau (`RESISTIVE-STAGE-MISMATCH`) |
| gpu4 | The work of 2026-12-11 on fourth-order accuracy, IMEX integrators and GPU builds |
| gpu4 E2 (S3) | Fourth-order interpolation of the metric (`metric_order()`) |
| gpu4 S-ghost | Filling the physical ghosts of `dB` from the values their owners hold |
| gpu4 A0, D1 | Two steps of that work: new parameters with refusal of values not built, and the `light` stage base |
| gpu4 B1 | The step that added `ARK436L2SA` and the IMEX test thorn |
| gpu4 ledger K003 | ODESolvers is the only source of the tableau data; client thorns ask for it |
| gpu4 ledger K009 | Subcycling is outside the order tests of that work; `ARK436L2SA` is refused with it |

Codes such as `LG B14` or `t07 Q2` in project notes are entries of the decision log and questions of a design ticket. Both are outside this repository.

# Counterflow flame continuation

For diffusion flames, `two_point_control!` follows the burning and unstable branches by lowering the temperature at two interior locations and solving for both inlet mass fluxes. Start from a converged flame with control disabled. Each accepted point stores its own grid, state, control coordinates and indices, inlet fluxes, peak temperature, maximum strain rate, temperature decrement, and solve time.

```julia
points = two_point_control!(flame; refine_grid=true, ratio=4.0,
    slope=0.1, curve=0.2, prune=0.05, max_points=5000)
last_point = last(points)
z_left = last_point.grid[last_point.left_control_index]
```

The grid stays fixed by default. With `refine_grid=true`, each solve can insert and prune nodes while preserving the two control coordinates. Choose `temperature_decrement_schedule` to replay a recorded schedule, or set `initial_time_step` to tune transient startup. On a failed correction, the driver restores the previous accepted grid and state before trying a smaller temperature decrement. A grid-size limit error propagates to the caller.

Adaptive continuation treats a rise in peak temperature as a failed correction when the previous accepted strain is at most 98% of the largest strain seen. Below `strain_rate_tol` it returns the last accepted point. Otherwise it reduces the decrement by a factor of 0.7 and retries within the consecutive-error limit. A rejected solve consumes a `max_steps` iteration and is recorded alongside cumulative solver work and the exit reason in `two_point_stats(flame)` (while `solver_stats(flame)` holds the last individual `solve!` call). Both solver modes use the guard. Set `reject_branch_reversal=false` for the Cantera tutorial behavior. A prescribed decrement schedule bypasses the guard.

The initial flame seeds the maximum strain. On an unstable-branch restart, the guard can first operate after strain falls 2% below the seed or a subsequent maximum.

`two_point_stats(flame)` returns a named tuple summarizing the most recent `two_point_control!` call on `flame`: `steps` (`accepted_steps + rejected_steps`), `accepted_steps`, `rejected_steps`, `branch_reversals`, `solver_failures`, `grid_changes` (accepted steps whose mesh differed from the previous accepted mesh), cumulative per-solve counters (`newton_calls`, `newton_iterations`, `jacobians`, `fd_jacobians`, `chem_jac_failures`, `residual_evals`, `time_steps`, `time_step_failures`, `steady_failures`), and `termination_reason`. Possible `termination_reason` values are `:not_run`, `:max_steps`, `:schedule_complete`, `:control_temperature_floor`, `:strain_rate_tol`, `:max_consecutive_errors`, `:interrupt`, and `:error`. Control-temperature floor exits and errors raised before `solve!` do not increment `steps` or `rejected_steps`. Invalid continuation arguments validated before stepping leave any previous trace stats unchanged, and a `deepcopy` of `flame` reports `:not_run`.

## One-point flame control

`one_point_control!` follows a converged diffusion, opposed premixed or twin premixed flame by changing one temperature constraint. The default direction lowers the control temperature. Use `direction=1` to raise it from a middle-branch seed. For interior control, the driver selects the grid point nearest the temperature crossing from the chosen inlet. An explicit `control_temperature` selects the first crossing. Otherwise, `control_fraction` sets the crossing as a fraction of the temperature rise from the inlet to the peak.

| Inlet mode | Constraint |
|---|---|
| `mode=:fixed_fuel` | Hold the fuel mass flux and solve for the oxidizer flux. Defaults to `side=:oxidizer`. |
| `mode=:fixed_oxidizer` | Hold the oxidizer mass flux and solve for the fuel flux. Defaults to `side=:fuel`. |
| `mode=:equal_velocity` | Couple the inlet mass fluxes to yield equal reservoir velocities. |
| `mode=:equal_momentum` | Couple the inlet mass fluxes to yield equal reservoir momentum fluxes. This is the opposed-inlet default. |
| `mode=:fixed_ratio` | Use `flux_ratio` for the oxidizer-to-fuel mass flux ratio. The current ratio is the default. |

The keyword `ratio` controls grid refinement. Each accepted point keeps its own grid and state. A trace of 100 solutions on 1,200-node GRI-Mech 3.0 grids uses about 54 MiB for those arrays. `one_point_stats(flame)` reports accepted and rejected solves, grid changes, cumulative solver counters and the termination reason. `solver_stats(flame)` reports the most recent individual solve. On a retriable solve failure, the driver restores the last accepted flame and reduces the decrement. Grid-size errors, invalid arguments and interrupt exceptions propagate after restoration.

### Two-point handoff and twin symmetry

Pass a converged diffusion flame with active two-point control directly to the one-point driver. It releases the second control and starts from the accepted solution without taking an uncontrolled Newton step. With no explicit crossing options, the selected two-point node supplies the initial crossing fraction. For a middle-branch state, a typical upward trace is

```julia
back = one_point_control!(flame; mode=:fixed_ratio, direction=1,
    initial_temperature_decrement=5., max_steps=25, refine_grid=true)
```

A twin flame holds zero oxidizer mass flux with `mode=:fixed_oxidizer`. Use `side=:fuel` for an interior pin or `side=:symmetry` to pin the endpoint temperature. At the plane, the existing zero-gradient energy equation also sets the penultimate node to the pin. The error introduced by representing the resolved symmetry extremum with this two-node plateau depends on the last cell size. On radiating twin flames the peak can sit upstream, so the recorded `control_temperature` and `max_temperature` describe distinct values. The trace records the first fuel mass flux change in `one_point_stats(flame).initial_fuel_flux_change` for checking its initial direction.

For a single correction, use `set_one_point_control!`, followed by `solve!`. With `side=:symmetry`, omitting `temperature` and leaving `decrement=0` pins the current plane temperature. Use a positive initial decrement to start a continuation. Call `disable_one_point_control!` to restore prescribed inlet boundary conditions before similarity scaling, pseudo-arclength continuation or writing an NPZ restart. Diffusion flame CSV profile output is available while control is active.

`extinction_strain_rates(flame)` returns the maximum absolute axial velocity gradient, its fuel- and oxidizer-side maxima, the global inlet strain and the characteristic premixed preheat strain. A twin reports the same maximum on both sides and computes global strain from twice the inlet speed divided by the half-width. The characteristic rate is `nothing` for diffusion and `NaN` when a premixed preheat interval is unresolved. Run `julia --project=. example/flames/chemkin_flame_extinction.jl all` for methane/air opposed by nitrogen, twin interior and symmetry controls, and diffusion handoff and equal-momentum traces.

## Strain, extinction and restart

`strain_rate(flame)` gives the maximum absolute axial velocity gradient in s⁻¹. The `:mean` definition divides the inlet velocity drop by `z[end] - z[1]`, so shifting the grid origin preserves the result. The two potential-flow definitions, `:potential_flow_fuel` and `:potential_flow_oxidizer`, use the pressure curvature at the fuel inlet and density at the named inlet. They raise `DomainError` for positive curvature. Use `strain_rate(flame, :stoichiometric; fuel="H2")` for the absolute gradient at the stoichiometric surface. With O₂ as oxidizer, the molar ratio is `n_C + n_H/4 - n_O/2`, using the fuel's atom counts for elements present in the mechanism. Absent elements contribute zero, which gives Cantera's formula for any oxygen-containing gas. With another oxidizer, specify the oxidizer species and its molar stoichiometric ratio to the fuel.

`scale_counterflow_flame!` adjusts an uncontrolled solution as an initial guess for a new strain or pressure. Call `solve!(flame; auto=false)` after scaling to follow the branch through extinction. A custom `interrupt` can inspect the current accepted state, including during automatic recovery. Its argument counts evaluations within the solve. Throw a custom exception to stop with the last accepted state available for inspection.

```julia
save_flame("branch.npz", flame; overwrite=true)
restore_flame!(flame, "branch.npz")
```

NPZ preserves the native state, grid, inlet conditions, transport settings, and active two-point control coordinates and temperatures. Continue a restored two-point flame with `solve!` after selecting the next targets. For profile output, `save_flame("branch.csv", flame; basis=:mole)` writes mole fractions, density and heat release alongside the flow variables.

For a fixed-grid H₂/O₂ trace, run `example/flames/counterflow_two_point_control.jl`. The runnable examples `example/flames/diffusion_flame_extinction.jl` and `example/flames/diffusion_flame_batch.jl` take a mechanism path. Both reproduce the inlet conditions and similarity scaling in the Cantera H₂/O₂ examples. The extinction sweep warns when a hot iterate fails to converge and uses it to initialize the next strain step. It reports diagnostics from the last converged burning solution. From the repository root, pass `test/data/cantera_flux_gradient_mass/h2o2.yaml` for the stock mechanism and its transport sidecar. [Fiala and Sattelmayer (2014)](https://doi.org/10.1155/2014/484372).

## Pseudo-arclength continuation

`pseudo_arclength!` follows a converged diffusion, opposed premixed, or twin premixed flame. The grid stays fixed by default. Each point stores its grid, state, residual infinity norm, peak temperature, maximum strain rate, and an oriented tangent. The initial tangent comes from the linearized flame equations. Subsequent steps use the secant on the grid of the accepted step.

```julia
curve = pseudo_arclength!(flame; parameter=:inlet_flux_scale, direction=1,
    steps=140, ds=0.05, min_ds=0.002, max_ds=0.5,
    stop_after_turning_points=1, steps_after_turning_point=2)
stats = continuation_stats(flame)
```

Choose `:inlet_flux_scale` to scale both inlet mass fluxes by the same factor. Other supported parameters are `:fuel_mass_flux`, `:oxidizer_mass_flux`, and `:pressure`. For a diffusion flame with two-point control enabled, `:control_temperature` shifts the two selected temperatures together. The initial direction is `1` or `-1`. The physical family and strain-rate diagnostic depend on this choice of parameter. Comparing extinction points requires matching the inlet conditions, grid, and strain definition.

### Predictor and corrector

For an arc step `ds` the Euler predictor advances both the state and the parameter along the tangent. Newton correction starts at that prediction and enforces the flame residual together with the hyperplane through the predictor perpendicular to the scaled tangent. At every accepted state, component `k` has weight `w[k] = state_scale * max(0.05 * maximum(abs, u[k,:]), 1e-7)`. The squared norm is the mean of the squared weighted state increments plus the squared parameter increment divided by `parameter_scale^2`. By default the parameter scale follows `max(abs(p), 1)`. An explicit scale stays fixed throughout the call. The tangent is normalized in the new metric before saving each point. Replicating grid samples leaves this norm unchanged. A nonfinite prediction, nonpositive predicted temperature or nonpositive parameter rejects the step before residual evaluation.

With `jacobian_age=5`, an unshifted tangent or corrector factorization can serve five subsequent Newton updates across accepted steps. A rejected step discards the factorization. Every update evaluates the residual and the finite-difference parameter derivative. A failed search with reused factors retries the iterate with a fresh Jacobian. A reused update that leaves more than half the previous merit also triggers a rebuild. Set `jacobian_age=0` to rebuild for each Newton update. Cantera's steady Newton age limit is 20 and it also refreshes after damping fails on an old Jacobian. [Cantera steady-state settings](https://github.com/Cantera/cantera/blob/25c1ab1c397e2991c77560b1ad5154919a12c733/include/cantera/numerics/SteadyStateSystem.h#L439) and [damping recovery](https://github.com/Cantera/cantera/blob/25c1ab1c397e2991c77560b1ad5154919a12c733/src/oneD/MultiNewton.cpp#L271-L278).

The default `residual_norm=:auto` uses row-scaled residuals for line search. The denominator for equation `i` is `max(1, sum_j(abs(J[i,j] * u[j])))` at the latest Jacobian build. The corrector accepts a raw infinity norm at or below `tolerance`. At an absolute roundoff floor it can also accept a row-scaled norm at or below `min(tolerance, 1e-11)` together with a weighted Newton correction at or below `tolerance`. In both cases the hyperplane residual must be at or below `tolerance * max(1, ds)`. Use `:inf` for the original raw residual and merit, or `:scaled` for a row-scaled bound of `tolerance`. Every point records the raw infinity norm.

Startup first checks the raw residual. If this exceeds tolerance, `:auto` checks the scaled residual against `min(tolerance, 1e-10)`, and `:scaled` checks it against `tolerance`. A fresh trace uses the same Jacobian for its initial tangent. A restart above the raw bound incurs one startup build.

The usual bordered solve uses two band backsolves and a scalar Schur complement. Near a simple fold, cancellation can spoil that elimination even when the bordered matrix is well conditioned. The fallback uses Chan's deflated block elimination. It estimates one left and one right singular vector, solves along the complementary directions, and restores the missing direction and parameter correction through a pivoted two-by-two system. For an exact zero pivot it uses a shifted band factor for the inverse solves and the original Jacobian for products and residuals. It applies one refinement step if the bordered residual relative to the right-hand side exceeds `1e-11`. [Chan (1984)](https://doi.org/10.1137/0905009).

### Adaptive grids

With `refine_grid=true`, the driver checks every `regrid_interval` accepted advances (default 1) using `ratio=4.`, `slope=.1`, `curve=.2`, `prune=.05`, and `max_points=1200`. Each check runs up to `regrid_passes` passes (1–4, default 1) and stops when the refiner leaves the grid unchanged. After each change, a zero-arclength bordered correction brings the interpolated state back onto the solution branch. A fresh Jacobian certifies the residual and supplies the new tangent. The tangent follows the interpolated secant in the updated metric. Near a zero inner product, the unweighted state inner product breaks the tie, followed by the parameter direction.

A failed correction or residual check restores the accepted solution on the preceding grid. After `max(3, regrid_interval)` consecutive failed passes, the remaining trace uses its last good grid. A successful pass resets the failure streak. A grid-size overflow propagates and restores the last returned point's grid, state and parameter. Species values remain unconstrained during Newton iterations, as in the existing flame residual policy.

### Step size, termination, and statistics

After acceptance the step multiplier is `sqrt(target_corrector_iters / iterations)`, limited to `[0.7, 1.25]`. The target defaults to eight with Jacobian reuse (`jacobian_age > 0`) and five with full Newton (`jacobian_age=0`). An explicit target overrides that choice. The next step stays within `[min_ds, max_ds]`. On a fresh trace the bounds default to `ds/16` and `10ds`, which are `0.003125` and `0.5` for the default `ds=0.05`. A failed attempt halves the step down to `min_ds`. Failure at that minimum raises an error with the flame at its last accepted state. The bounded step adaptation and limit-point stop follow the engineering uses of arc-length control. [ANSYS ARCLEN](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/ans_cmd/Hlp_C_ARCLEN.html) and [ARCTRM](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/ans_cmd/Hlp_C_ARCTRM.html).

| Option | Stopping condition |
|---|---|
| `steps` | Maximum number of accepted advances. The returned curve also contains the initial point. |
| `stop_after_turning_points=nothing` | A positive limit counts changes in the sign of accepted parameter increments. `steps_after_turning_point=0` stops at the detected point. A positive value adds that many accepted steps after the most recent turn. |
| `min_temperature=nothing` | The maximum temperature on the grid falls strictly below this value in kelvin. |
| `parameter_bounds=nothing` | The parameter falls outside the inclusive interval `(pmin, pmax)`, with `pmin < pmax`. |

Temperature and parameter checks also apply to the initial point. A stop returns the point that triggered it. A flagged turning point is a sampled sign change, so its location depends on arc step size. The two physical thresholds take precedence when a turning-point limit coincides with a threshold crossing.

`continuation_stats(flame)` returns a named tuple for the most recent trace, including attempts that ended at the minimum step. `steps` counts attempts and equals `accepted_steps + rejected_steps`. `corrector_iters` counts corrector iterations including the final convergence check. `jacobian_evals` counts flame Jacobian builds, `linear_solves` counts band backsolves including tangent initialization and deflation, and `deflated_solves` counts calls to the bordered fallback. `turning_points` counts sign changes during this call. The normal termination reasons are `:steps`, `:turning_points`, `:min_temperature`, and `:parameter_bounds`. A failed minimum step records `:min_ds`. Other errors raised during tracing record `:error`. Before the first trace, counters are zero and the reason is `:not_run`.

The step multiplier uses only the corrector iterations for the arclength advance. Total iteration, Jacobian, and linear-solve counts include remeshing work. `regrids` counts certified grid changes and `regrid_failures` counts rolled-back passes. Turning-point detection uses the parameter increment before remeshing. Temperature and parameter bounds are checked on the returned point after remeshing. Restart begins a new refinement interval and failure streak.

### Checkpoint and restart

Each arclength point owns its grid. Saving an earlier point uses that point's grid and state. The `regrids` and `regrid_failures` fields of `continuation_stats` count work within the trace. On premixed wrappers, `solver_stats(flame).regrids` describes the flame solve separately.

Use `save_continuation_checkpoint(path, flame, point; parameter)` to save the grid, state, parameter, physical tangent, arclength, next step, and metric scales. Resume with `pseudo_arclength!(flame; restart=path, steps=...)`. The v1 loader verifies mechanism, flame kind, species order, and boundary conditions. Checkpoints support pressure and inlet-flux continuation with two-point control disabled. Pass any desired stopping options again on restart. See `example/flames/counterflow_pseudo_arclength.jl`.

The v1 format restores the state and parameter scale and reconstructs component weights from the saved state. Restart uses the saved next step, minimum, and maximum unless the call overrides them. For example, a checkpoint with a maximum step of `0.1` retains that cap on restart. The target comes from the resuming call's `jacobian_age` unless the call specifies `target_corrector_iters`. A point with a reusable chord also stores its linearization state, parameter and age. Restart rebuilds that band once to reproduce the next correction. Earlier v1 files start with a cold cache. Pass an explicit parameter scale again to keep it fixed in the resumed call. Older v1 tangents are normalized in the current metric. Later accepted points can differ from an uninterrupted run, particularly with large arc steps or when resuming across solver versions.

## Literature

Nishioka, M., Law, C. K., and Takeno, T. (1996). “A flame-controlling continuation method for generating S-curve responses with detailed chemistry.” *Combustion and Flame*, 104(3), 328–342. https://doi.org/10.1016/0010-2180(95)00132-8. The paper reports one- and two-point temperature control and hydrogen-radical control for counterflow flames.

Giovangigli, V. and Smooke, M. D. (1987). “Calculation of extinction limits for premixed laminar flames in a stagnation point flow.” *Journal of Computational Physics*, 68(2), 327–345. https://doi.org/10.1016/0021-9991(87)90061-1.

Allgower, E. L. and Georg, K. (2003). *Introduction to Numerical Continuation Methods*. SIAM. https://doi.org/10.1137/1.9780898719154.

Quadarella, E., Guo, J., Cuoci, A., and Im, H. G. (2022). “Flame-controlling continuation method for extinction of counterflow sooting flames with detailed chemistry.” *AIAA SciTech 2022 Forum*. https://doi.org/10.2514/6.2022-2252. The authors cross-check against OpenSMOKE++.

Keller, H. B. (1977). “Numerical solution of bifurcation and nonlinear eigenvalue problems.” In *Applications of Bifurcation Theory*, pp. 359–384. Keller describes the origin of the term pseudo-arclength continuation in his [SIAM interview](https://archive-dsweb.siam.org/The-Magazine/All-Issues/interview-with-herbert-b-keller.html).

Grcar's TWOPNT report describes Jacobian reuse in boundary-value solves. Crisfield discusses modified Newton iteration and step control for structural limit points. [TWOPNT report](https://www.cvd.louisville.edu/Course/Chemical%20Vapour%20Deposition/Manuals/chemkin/twopnt.pdf) and [Crisfield (1981)](https://doi.org/10.1016/0045-7949(81)90108-5).

## BibTeX

```bibtex
@article{Chan_1984,
  author={Chan, Tony F.},
  title={Deflation Techniques and Block-Elimination Algorithms for Solving Bordered Singular Systems},
  journal={SIAM Journal on Scientific and Statistical Computing}, year={1984},
  volume={5}, number={1}, pages={121--134}, doi={10.1137/0905009}
}
@techreport{Grcar_1992,
  author={Grcar, Joseph F.}, title={The TWOPNT Program for Boundary Value Problems},
  institution={Sandia National Laboratories}, number={SAND91-8230},
  year={1992}, note={Version 3.10 of March 1992}
}
@article{Crisfield_1981,
  author={Crisfield, M. A.},
  title={A Fast Incremental/Iterative Solution Procedure That Handles Snap-Through},
  journal={Computers \& Structures}, year={1981}, volume={13}, number={1--3},
  pages={55--62}, doi={10.1016/0045-7949(81)90108-5}
}
@article{Nishioka_1996,
  title={A flame-controlling continuation method for generating S-curve responses with detailed chemistry},
  author={Nishioka, M. and Law, C. K. and Takeno, T.},
  journal={Combustion and Flame}, volume={104}, number={3}, pages={328--342}, year={1996},
  doi={10.1016/0010-2180(95)00132-8}
}
@article{Giovangigli_1987,
  title={Calculation of extinction limits for premixed laminar flames in a stagnation point flow},
  author={Giovangigli, V. and Smooke, M. D.},
  journal={Journal of Computational Physics}, volume={68}, number={2}, pages={327--345}, year={1987},
  doi={10.1016/0021-9991(87)90061-1}
}
@book{Allgower_2003,
  title={Introduction to Numerical Continuation Methods}, author={Allgower, Eugene L. and Georg, Kurt},
  publisher={Society for Industrial and Applied Mathematics}, year={2003},
  doi={10.1137/1.9780898719154}
}
@inproceedings{Quadarella_2022,
  title={Flame-controlling continuation method for extinction of counterflow sooting flames with detailed chemistry},
  author={Quadarella, Erica and Guo, Junjun and Cuoci, Alberto and Im, Hong G.},
  booktitle={AIAA SciTech 2022 Forum}, year={2022}, doi={10.2514/6.2022-2252}
}
```

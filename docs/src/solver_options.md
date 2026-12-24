# Solver options

## Spatial discretization

FreeFlame and BurnerFlame accept :finite_difference and :conservative. The constructor default is :finite_difference. Set discretization=:conservative to use finite-volume species and total-enthalpy balances. Ionized flames also accept both options; their initial conservative solve first uses a frozen finite-difference stage.

## Grid refinement and solve controls

solve! adaptively refines a grid by default. Common controls are:

- ratio, slope, and curve: refinement thresholds.
- prune: remove points whose indicators fall below the threshold; 0 disables pruning.
- max_points and max_time_steps: bounds for the solve.
- initial_time_step, time_step_growth_factor, and time_step_growth_strategy: pseudo-time stepping controls.
- time_step_callback and time_step_regrid: observe or recover from stalled time stepping.
- Premixed flames default to `jacobian_mode=:auto`, which uses the hybrid analytic Jacobian where supported. Select `:finite_difference` for numerical columns or `:analytic` for residual-faithful species columns.
- auto=true: for FreeFlame, use a staged solve and domain expansion; counterflow solvers use their own recovery sequence.

Refinement settings and supported controls vary by flame family. Consult the corresponding constructor and solve! docstrings in the [API reference](api.md).

## Premixed linear solvers

`solve!(flame)` uses the LAPACK banded solver by default. For `FreeFlame` and
`BurnerFlame`, `linear_solver=:block_tridiagonal` stores three neighboring
node blocks per grid point and factors a separate set of diagonal blocks.
This reduces memory use for large mechanisms. Elimination proceeds from the
outlet with pivoting within each diagonal block. The Newton and refinement
settings are unchanged. Ionized flames require `:banded`.

## Cantera-compatible solve switch

`cantera_compatible=true` selects the following settings without changing other
solve keywords. The resolved settings from the latest call are available through
`solver_options(flame)`.

The resolved Newton preset for every listed kind is:

| `NewtonPolicyOptions` field | Value |
| --- | --- |
| `cantera_compatible` | `true` |
| `damping_trials`, `damping_factor`, `damping_acceptance` | `7`, `sqrt(2)`, `:step_or_reduction` |
| `step_bounds`, `norm_denominator`, `flow_weight`, `steady_convergence` | `:cantera`, `:cantera`, `:velocity`, `:weighted_step` |
| `premixed_steady_maxiters`, `counterflow_steady_maxiters`, `premixed_counterflow_steady_maxiters` | `0` (uncapped) |
| `premixed_transient_maxiters`, `premixed_policy_transient_maxiters`, `counterflow_transient_maxiters` | `0` (uncapped) |
| `jacobian_age`, `jacobian_reevaluations` | `20`, `4` |

| Flame kind | Jacobian mode | Staged ladder selected | Existing `auto` default | Solve path |
| --- | --- | --- | --- | --- |
| `FreeFlame` | `:auto` | Yes | `false` | Premixed staged ladder (uniform 12/24/48-point starts, locked-temperature retry, refinement; free-flame domain expansion when needed) |
| `BurnerFlame` (energy-on) | `:auto` | Yes | `false` | Premixed staged ladder without domain expansion |
| `BurnerFlame` (fixed-T profile) | `:auto` | No | `false` | Cantera `auto=False` refinement loop with compatible Newton/Jacobian settings |
| `CounterflowDiffusionFlame` | `:auto` | No | `true` | Counterflow recovery and refinement on each initial grid, with mixture-averaged transport and Soret off before solving with the requested transport |
| `CounterflowPremixedFlame`, `CounterflowTwinPremixedFlame`, `ImpingingJet` | `:auto` | No | `true` | Existing premixed-counterflow recovery sequence |

Diffusion counterflow uses its own transport staging and reports
`last_solve_options.staged_ladder=false`. The field tracks the premixed staged ladder.

Premixed flames use native Newton settings and the native solve path by default.
Their `:auto` Jacobian retains the Cantera free-flame endpoint approximation and
includes adjacent-species derivatives in burner boundary rows. The compatibility
preset (also selected by `auto=true`) omits those burner blocks for eligible
mixture-averaged, mole-gradient solves and selects the Newton settings and solve
path shown above.

## Transport

set_transport!(flame, :mixture_averaged) selects mixture-averaged diffusion. :multicomponent requires MultiTransportData exported from the same mechanism. Set soret=true to include thermal diffusion; this also requires matching multicomponent data. For mixture-averaged transport, flux_gradient_basis=:mole or :mass chooses the gradient basis.

Counterflow diffusion flames can enable optically thin radiation with set_radiation!. Radiation and transport options apply only to flame families that expose them.

### Species multipliers for mixture-averaged transport

Pass `transport_scales` to the `FreeFlame` or `BurnerFlame` constructor, or
to `set_transport!` on either flame or a counterflow diffusion flame. To
increase the ordinary diffusivity of hydrogen by 5% in a flame containing H₂, use

```julia
n = flame.gas.n_species
d = ones(n)
d[findfirst(==("H2"), flame.gas.species_names)] = 1.05
set_transport!(flame, :mixture_averaged;
    transport_scales=(D=d, lambda=ones(n), mu=ones(n)))
```

Each vector must contain one positive finite multiplier per species in mechanism
order. The flame copies all three vectors. `D` acts before mass-flux correction
and leaves the Soret contribution unchanged. `lambda` and `mu` scale pure-species
conductivity and viscosity before mixing. Viscosity also enters Soret diffusion.
The multipliers persist when changing the gradient basis or enabling Soret.
Use `transport_scales=nothing` to clear them or to switch to multicomponent
transport. Ionized flames and catalytic jets do not support these multipliers.

Premixed and counterflow diffusion flame snapshots save and restore the vectors. Restoring
an unscaled snapshot clears any current multipliers. Continuation checkpoints
require matching multipliers on the destination flame.

## Laminar flame speed sensitivities

For a converged `FreeFlame` with `discretization=:conservative`, compute one
logarithmic flame speed derivative per reaction on the converged grid.

```julia
timing = Ref{Any}()
adjoint = Ref{Any}()
s = flame_speed_sensitivities(flame; solver=:auto, update_transport=true,
    falloff_mode=:overall, timing, adjoint_out=adjoint)
```

The adjoint solver is independent of the Newton solver. `:auto` selects
`:block_tridiagonal` for at least 64 equations per node and `:banded` otherwise.
Transport derivatives are included by default. Mixture-averaged transport uses
analytic composition derivatives and six colored temperature probes.
Multicomponent transport uses second-order forward differences. Set
`update_transport=false` to hold transport coefficients fixed.

`:overall` multiplies the net reaction rate. With temperature-cached kinetics,
`:high_p` and `:low_p` split the sensitivity between the pressure limits of
falloff reactions. For other reactions the high-pressure derivative equals
the overall one and the low-pressure derivative is zero.

`timing[]` reports Jacobian, factorization, solve, projection and total times
in seconds, dimensions, solver, residual and refinement status. The independent
state-shaped arrays in `adjoint[]` satisfy `J' * vec(phi_u) = vec(rhs)`, where
`rhs` is the gradient of log flame speed. For a transport parameter θ,
evaluate `-dot(adjoint[].phi_u, dF)` with the residual derivative `dF` taken at
fixed state and grid. Keep the returned precision for this contraction.
Iterative refinement can promote `phi_u` to `BigFloat`.

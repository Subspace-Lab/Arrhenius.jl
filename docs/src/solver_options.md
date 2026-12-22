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

### Species multipliers for mixture-averaged counterflow

For example, to increase the ordinary diffusivity of hydrogen by 5% in a
counterflow flame containing H₂, use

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
transport. Catalytic jets do not support these multipliers.

Counterflow diffusion flame snapshots save and restore the vectors. Restoring
an unscaled snapshot clears any current multipliers. Continuation checkpoints
require matching multipliers on the destination flame.

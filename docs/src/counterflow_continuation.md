# Counterflow flame continuation

Temperature control follows a burning flame through a turn in inlet flux by solving for the flux at a prescribed interior temperature. Start with a converged diffusion, opposed premixed, or twin premixed flame. The temperature-control drivers use a fixed grid by default. Pass `refine_grid=true` to adapt the mesh after each solve. The solver retains the control coordinates during refinement.

## One-point control

Equation (14.23) imposes `T[jc] = Tctrl` at the selected node. On each side the pressure curvature is constant. Its discrete equations connect neighboring nodes toward the control point, giving one curvature value across the grid. The solved inlet mass flux also enters the species-flux boundary condition. [Chemkin Theory Manual §14.6.1](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/chemkin_th/pgfId-1186983.html)

| Mode | Prescribed condition | Default control side |
|---|---|---|
| `:fixed_fuel` | Fuel flux stays fixed and oxidizer flux responds | Oxidizer |
| `:fixed_oxidizer` | Oxidizer flux stays fixed and fuel flux responds | Fuel |
| `:equal_velocity` | Equal inlet speed magnitudes | Fuel |
| `:equal_momentum` | Equal inlet momentum fluxes | Fuel |
| `:fixed_ratio` | Oxidizer mass flux divided by fuel mass flux equals `ratio` | Fuel |

For the coupled modes, the auxiliary oxidizer mass flux is constant along the grid. Equation (14.24) relates it to the fuel mass flux by a factor of ``\rho_o/\rho_f``, ``\sqrt{\rho_o/\rho_f}``, or the supplied ratio, respectively. Densities use the specified inlet compositions, temperatures and pressure. Omitting `ratio` in `:fixed_ratio` captures the inlet flux ratio at the start of the trace. Diffusion and opposed premixed flames default to `:equal_momentum`. A twin flame uses `:fixed_oxidizer` with zero mass flux at its symmetry plane.

```julia
curve = one_point_control!(flame; mode=:fixed_fuel, side=:oxidizer, max_steps=30)
last_point = last(curve)
rates = extinction_strain_rates(flame)
disable_one_point_control!(flame)
```

To impose a single constraint, call `set_one_point_control!(flame; temperature, mode, side, decrement)`, then `solve!(flame; refine_grid=false)`. The setter picks the nearest interior node at the selected crossing and subtracts the signed decrement from that node's temperature. The driver selects a crossing for each attempt. Its schedule accepts positive step magnitudes in kelvin. `direction=-1` lowers the local temperature and `direction=1` raises it. Each accepted point records the actual imposed temperature, signed decrement, control coordinate and index, grid, state, both inlet fluxes, strain rates and solve time. Adaptive retries restore the last accepted state and grid. On reaching the retry limit the driver returns the accepted portion of the curve. With a supplied `temperature_decrement_schedule`, a failed solve raises an error.

With the fuel flux fixed on the upper diffusion-flame branch, lowering a fuel-side control temperature reduces global strain. Lowering an oxidizer-side control temperature increases it. This sign rule concerns the local control temperature and the global strain, so use `side=:oxidizer` to increase strain with a positive decrement. [Chemkin Theory Manual §14.6.1](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/chemkin_th/pgfId-1186983.html)

## Two-point control and middle-branch handoff

For a diffusion flame, `two_point_control!` lowers the temperatures at two interior nodes on opposite sides of the peak while solving for both inlet fluxes. Equation (14.25) replaces the inlet ratio constraint with the second temperature constraint. The default spacing and temperature-step adaptation follow Cantera's diffusion-flame continuation example. Use `temperature_decrement_schedule` to replay a recorded schedule. The returned points include both constrained temperatures, their coordinates and indices, peak temperature and strain, inlet fluxes, grid, state and solve time. [Chemkin Theory Manual §14.6.2](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/chemkin_th/pgfId-1188883.html)

Once the two-point trace has reached a converged middle-branch solution, keep the inlet ratio at that state and raise the local temperature to trace toward the fold.

```julia
disable_two_point_control!(flame)
back = one_point_control!(flame; mode=:fixed_ratio, direction=1, max_steps=18,
    initial_control_spacing=.998, unstable_control_spacing=.999,
    initial_temperature_decrement=8., max_temperature_decrement=12.)
```

The handoff uses the solved fluxes and physical profile. In the methane diffusion example the crossing close to the temperature peak lets an increase in the imposed temperature raise the peak temperature across the fold. A converged flame with two-point control still enabled can also be passed directly to the one-point driver. Use the disable functions before switching constraints manually. Version 1 checkpoints support uncontrolled flux or pressure continuation. Disable one-point control before using `pseudo_arclength!`.

## Extinction strain rates

`extinction_strain_rates(flame)` returns the four diagnostics shown in CHEMKIN Tutorials Manual §2.3.10 and the maximum absolute axial velocity gradient over the full mesh, `max_axial_strain_rate`. All rates are in s⁻¹. [CHEMKIN Figures 2-55 to 2-57](https://personal.ems.psu.edu/~radovic/ChemKin_Tutorial.pdf#page=92)

| CHEMKIN rate | Julia field | Definition for opposed premixed jets |
|---|---|---|
| KGlobal | `global_strain_rate` | Sum of inlet speed magnitudes divided by nozzle separation. |
| KExt | `characteristic_strain_rate` | Largest absolute forward velocity difference per unit distance upstream of the preheat velocity minimum, before thermal expansion. An unresolved minimum gives `NaN`. |
| KFuel | `fuel_max_strain_rate` | Maximum absolute nodal velocity gradient from the fuel inlet through the temperature peak. |
| KOxid | `oxidizer_max_strain_rate` | Maximum absolute nodal velocity gradient from the temperature peak through the opposing inlet. |

The nodal gradient uses a centered secant at interior nodes and one-sided differences at the boundaries. The temperature peak separates the two search regions in Julia. The tutorial defines the sides by the stagnation plane and plots first-order differences. The two divisions can select different nodes when the downstream gradient peak lies between the temperature maximum and the stagnation plane. For symmetric twins both side maxima use the reactant half, the global rate uses twice the inlet speed divided by the stored inlet-to-symmetry distance, and KExt follows `twin_flame_diagnostics`. Diffusion flames return `nothing` for KExt. [CHEMKIN Tutorials Manual, pp. 91–93](https://personal.ems.psu.edu/~radovic/ChemKin_Tutorial.pdf#page=91)

## Methane/air reproduction

Run `julia --project=. example/flames/chemkin_flame_extinction.jl all` for all three cases (the default), or select `premixed_n2`, `twin`, or `diffusion`. All use mixture-averaged transport and GRI-Mech 3.0 at one atmosphere.

`premixed_n2` reproduces the inlet conditions for the extinction curve in Theory Manual Figure 14.3. Stoichiometric methane/air enters the left nozzle at 0.80 m/s and pure nitrogen enters the right nozzle at equal momentum flux. Both streams are at 296 K and the nozzles are 1.4 cm apart. Fuel-side one-point control (`mode=:equal_momentum, side=:fuel`) traces the burning solution through the fold. The tutorial's 17-species methane mechanism reaches KExt ≈ 550 s⁻¹, KGlobal = 289.42 s⁻¹ and a peak temperature near 1780 K. The example prints all four rates along the 53-species GRI-Mech branch. [Tutorial §2.3.10](https://personal.ems.psu.edu/~radovic/ChemKin_Tutorial.pdf#page=85) [Theory Manual Figure 14.3](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/chemkin_th/pgfId-i88430.html)

After increasing the fuel inlet speed to 2.1 m/s on the stable branch, the GRI-Mech example reached its largest fuel flux and KExt at one-point step 8. On this 407-node mesh, Tmax was 1827.67 K and KGlobal, KExt, KFuel and KOxid were 310.48, 588.65, 2748.10 and 1513.82 s⁻¹. The KExt interval starts at 0.544 cm, before the velocity minimum at 0.571 cm. The fuel and nitrogen gradient peaks occur at 0.603 and 0.700 cm. At step 35, Tmax had fallen to 1674.96 K and KExt to 391.37 s⁻¹.

The independent `twin` example has a stoichiometric feed at 296 K and a 10 mm inlet-to-symmetry distance. Starting from 10 kg m⁻² s⁻¹, it reached its largest inlet mass flux at step 13 of 45, with a peak temperature of 1809.97 K. The `diffusion` example uses separate methane and air inlets at 300 K, 20 mm apart.

On a shared 149-node diffusion-flame mesh, the two-point maximum axial strain was 1389.7060 s⁻¹ at 1792.8350 K in Arrhenius and 1389.6814 s⁻¹ at 1792.8332 K in Cantera 4.0.0a2 (`726522be4`). With adaptive refinement in both codes (ratio 4, slope 0.20, curve 0.30, prune 0), the sampled maxima were 1534.3070 and 1534.3607 s⁻¹, both on 173 nodes. The relative strain differences were 0.00177% on the fixed mesh and 0.00350% with matched refinement. A finer Cantera run (slope 0.10, curve 0.20) reached 1567.19 s⁻¹ on 257 nodes.

The fixed-ratio handoff from the 28th accepted two-point state on the shared mesh started at 1685.15 K and 269.79 s⁻¹ global strain. Raising the near-peak control temperature led to a global-strain maximum of 320.23 s⁻¹ at 1779.94 K. The next point had a higher peak temperature of 1791.80 K and lower global strain of 319.23 s⁻¹, placing the return trace on the upper branch.

A separate 239-node equal-momentum trace started on the burning branch at a fuel flux of 2.3 kg m⁻² s⁻¹. With the control point close to the temperature peak (spacings 0.99998 and 0.99999, initial decrement 5 K, maximum 8 K), global strain reached 323.31 s⁻¹ at step 6 and fell to 163.48 s⁻¹ at step 32 as the flame cooled. Fixed fuel follows a different branch. At the same fuel flux an oxidizer-side trace reached 333.56 s⁻¹ on a 139-node mesh before its retry limit, leaving the fixed-fuel turning point unresolved.

## Pseudo-arclength continuation

`pseudo_arclength!` follows a converged diffusion, opposed premixed, or twin premixed flame on its current grid. Each point stores its state, residual infinity norm, peak temperature, maximum strain rate, and an oriented tangent. The initial tangent comes from the linearized flame equations. Subsequent steps use the secant between accepted points.

```julia
curve = pseudo_arclength!(flame; parameter=:inlet_flux_scale, direction=1,
    steps=140, ds=0.05, min_ds=0.002, max_ds=0.1,
    stop_after_turning_points=1, steps_after_turning_point=2)
stats = continuation_stats(flame)
```

Choose `:inlet_flux_scale` to scale both inlet mass fluxes by the same factor. Other supported parameters are `:fuel_mass_flux`, `:oxidizer_mass_flux`, and `:pressure`. For a diffusion flame with two-point control enabled, `:control_temperature` shifts the two selected temperatures together. The initial direction is `1` or `-1`. The physical family and strain-rate diagnostic depend on this choice of parameter. Comparing extinction points requires matching the inlet conditions, grid, and strain definition.

### Predictor and corrector

For an arc step `ds` the Euler predictor advances both the state and the parameter along the tangent. Newton correction starts at that prediction and enforces the flame residual together with the hyperplane through the predictor perpendicular to the scaled tangent. The parameter scale defaults to the larger of the initial parameter magnitude and one. The default `state_scale=1` multiplies the component weights. A nonfinite prediction, nonpositive predicted temperature or nonpositive parameter rejects the step before residual evaluation.

The first correction that needs a Newton update builds and factors the banded flame Jacobian. With `jacobian_age=5` a factorization serves up to five updates within one arc attempt. Every update recomputes the residual and finite-difference parameter derivative. A failed backtracking search using reused factors retries the same iterate with fresh factors. If a reused update leaves more than half the previous combined residual norm, the next update also rebuilds. Set `jacobian_age=0` for a fresh Jacobian at every Newton update. This age applies only to the continuation corrector. Cantera's steady Newton age limit is 20 and it also refreshes after damping fails on an old Jacobian. [Cantera steady-state settings](https://github.com/Cantera/cantera/blob/25c1ab1c397e2991c77560b1ad5154919a12c733/include/cantera/numerics/SteadyStateSystem.h#L439) and [damping recovery](https://github.com/Cantera/cantera/blob/25c1ab1c397e2991c77560b1ad5154919a12c733/src/oneD/MultiNewton.cpp#L271-L278).

The usual bordered solve uses two band backsolves and a scalar Schur complement. Near a simple fold, cancellation can spoil that elimination even when the bordered matrix is well conditioned. The fallback uses Chan's deflated block elimination. It estimates one left and one right singular vector, solves along the complementary directions, and restores the missing direction and parameter correction through a pivoted two-by-two system. For an exact zero pivot it uses a shifted band factor for the inverse solves and the original Jacobian for products and residuals. It applies one refinement step if the bordered residual relative to the right-hand side exceeds `1e-11`. [Chan (1984)](https://doi.org/10.1137/0905009).

### Step size, termination, and statistics

After acceptance the step multiplier is `sqrt(target_corrector_iters / iterations)`, limited to `[0.7, 1.25]`. The default target is five. The next step stays within `[min_ds, max_ds]`. A failed attempt halves the step down to `min_ds`. Failure at that minimum raises an error with the flame at its last accepted state. The bounded step adaptation and limit-point stop follow the engineering uses of arc-length control. [ANSYS ARCLEN](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/ans_cmd/Hlp_C_ARCLEN.html) and [ARCTRM](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/ans_cmd/Hlp_C_ARCTRM.html).

| Option | Stopping condition |
|---|---|
| `steps` | Maximum number of accepted advances. The returned curve also contains the initial point. |
| `stop_after_turning_points=nothing` | A positive limit counts changes in the sign of accepted parameter increments. `steps_after_turning_point=0` stops at the detected point. A positive value adds that many accepted steps after the most recent turn. |
| `min_temperature=nothing` | The maximum temperature on the grid falls strictly below this value in kelvin. |
| `parameter_bounds=nothing` | The parameter falls outside the inclusive interval `(pmin, pmax)`, with `pmin < pmax`. |

Temperature and parameter checks also apply to the initial point. A stop returns the point that triggered it. A flagged turning point is a sampled sign change, so its location depends on arc step size. The two physical thresholds take precedence when a turning-point limit coincides with a threshold crossing.

`continuation_stats(flame)` returns a named tuple for the most recent trace, including attempts that ended at the minimum step. `steps` counts attempts and equals `accepted_steps + rejected_steps`. `corrector_iters` counts corrector iterations including the final convergence check. `jacobian_evals` counts flame Jacobian builds, `linear_solves` counts band backsolves including tangent initialization and deflation, and `deflated_solves` counts calls to the bordered fallback. `turning_points` counts sign changes during this call. The normal termination reasons are `:steps`, `:turning_points`, `:min_temperature`, and `:parameter_bounds`. A failed minimum step records `:min_ds`. Other errors raised during tracing record `:error`. Before the first trace, counters are zero and the reason is `:not_run`.

### Checkpoint and restart

Use `save_continuation_checkpoint(path, flame, point; parameter)` to save the grid, state, parameter, physical tangent, arclength, next step, and metric scales. Resume with `pseudo_arclength!(flame; restart=path, steps=...)`. The v1 loader verifies mechanism, flame kind, species order, and boundary conditions. Checkpoints support pressure and inlet-flux continuation with two-point control disabled. Pass any desired stopping options again on restart. See `example/flames/counterflow_pseudo_arclength.jl`.

The restored point is exact. The v1 format stores a scalar state scale and reconstructs component weights from the restart state. Later accepted points can differ from an uninterrupted run, particularly with large arc steps or when resuming across solver versions.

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

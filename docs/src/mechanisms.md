# Mechanisms and preprocessing

`CreateSolution("mechanism.yaml")` parses gas species, thermodynamics, and supported reaction data from YAML in Julia. The input path is composed from separate native kinetics, YAML thermo/species, and optional transport-fit readers. A `.yaml.npz` sidecar is optional and supplies pre-fitted transport properties when present. Cantera and Python are not required to load gas chemistry.

Native gas kinetics support elementary and three-body Arrhenius reactions, Lindemann and Troe falloff, pressure-dependent Arrhenius (PLOG) rates, linear-Burke/Lindemann mixture rules, Blowers–Masel rates, explicit reaction orders, and NASA7, NASA9, Shomate, and constant-cp thermodynamic models. SRI, Tsang, chemically-activated, and Chebyshev rate forms are not supported by the native reader.

YAML phase definitions may select local or imported species and reaction sections. Imported files are resolved relative to the mechanism file; optional data_paths can provide additional search directories:

~~~julia
gas = CreateSolution("mechanism.yaml"; data_paths=["shared-data"])
~~~

Transport sidecars are optional for chemistry but should be regenerated after changing the mechanism or an imported YAML file when fitted transport data are needed. For multicomponent diffusion or Soret diffusion, export matching collision-integral data with mechanism/export_multicomponent.py; see [flame transport](flames.md#transport). Use `kinetics_reader=:sidecar` only when comparing against legacy kinetics arrays.

## Reaction reduction

`reduce_reactions` writes a separate, smaller reaction list after checking a caller-defined observable at each operating point. This example uses the final water mass fraction from an isothermal batch reactor. Run it from the repository root with the optional [reactor example environment](reactors.md).

```julia
using Arrhenius
import SciMLBase, OrdinaryDiffEqBDF

function trial_bdf(problem; kwargs...)
    f = SciMLBase.ODEFunction(problem.f; jac=problem.jac, tgrad=problem.tgrad)
    ode = SciMLBase.ODEProblem(f, problem.u0, problem.tspan, problem.p)
    outside_domain(u, p, t) = !all(isfinite, u) || u[end] <= 0 ||
        minimum(view(u, 1:length(u)-1)) < -1e-13
    return SciMLBase.solve(ode, OrdinaryDiffEqBDF.QNDF(); isoutofdomain=outside_domain, kwargs...)
end

points = [(temperature=1100.0, time=0.002), (temperature=1400.0, time=0.001)]
function water_mass_fraction(gas, point)
    reactor = IdealGasReactor(gas; temperature=point.temperature, pressure=one_atm,
        mole_fractions=Dict("H2" => 2, "O2" => 1, "AR" => 4),
        constraint=:constant_volume, energy=:isothermal)
    solution = solve_reactor(reactor, (0.0, point.time); integrator=trial_bdf,
        reltol=1e-10, abstol=1e-15, save_everystep=false)
    SciMLBase.successful_retcode(solution) || return nothing
    return reactor_properties(reactor, solution.u[end]).mass_fractions[species_index(gas, "H2O")]
end

report = reduce_reactions(joinpath("mechanism", "h2o2.yaml"), "reduced.yaml";
    operating_points=points, quantity=water_mass_fraction, atol=1e-4, rtol=0.01)
if report.output !== nothing
    reduced = CreateSolution(report.output)
end
```

Each trial reloads the candidate YAML and compares its observable to the **full mechanism** with `atol + rtol*abs(reference)` at every point. Give either tolerance as a scalar or one value per point. Return `nothing` from the callback to reject a trial at an unsuccessful point. The report lists each attempted removal, its measured errors, and the original one-based reaction indexes. A successful result keeps all species and retains the surviving reaction entries in source order. The greedy result depends on that order, and the error bound applies only to the supplied observable and points.

The selected phase must be a local ideal gas using the root reaction list. Give `phase` explicitly if the input has multiple phases. The output contains only the selected phase. Independent elementary reactions are eligible individually. Marked elementary duplicates with the same net participant set are tried together, and groups with mixed flags, colliders, shared reactants and products, or specialized rates are kept. Use `candidates` to restrict the trials to complete eligible groups. An absent destination is required, and it remains absent when no deletion passes. The chemistry output is a standalone YAML file. Transport fits from an input sidecar are outside the rewrite.

## Mechanism audit and refits

Mechanism checks and an opt-in NASA7 continuity refit are available in Julia:

~~~julia
report = audit_mechanism("mechanism.yaml")
report.issues
refit_nasa7_continuity("mechanism.yaml", "mechanism-refit.yaml")
~~~

The audit checks balance, unused species, duplicate candidates, NASA polynomial continuity, negative pre-exponential declarations, collision-limit screens, broad transport parameter ranges, and PLOG rate underflow risks. PLOG findings report tabulated pressure bounds and use the intersection of participating species' thermo ranges when available; where ranges are absent, the temperature field is left undeclared. Collision and transport thresholds are heuristic review flags. Duplicate groups are candidates and may include false positives because the screen does not fully reproduce Cantera's rate-type and third-body comparisons.

The refit adjusts each high-temperature NASA7 `cp/R` polynomial by constrained least squares so `cp/R` and its first derivative match at `Tmid`, then anchors `h/RT` and `s/R` there. It writes a separate YAML file and reports the largest changes to `cp/R`, `h/RT`, `s/R`, and `g/RT`. By default, each species is refused if any dimensionless change exceeds 0.05; use `force=true` only after reviewing the reported deltas. Refused species retain their original coefficients. The output removes `note` annotation fields because YAML.jl does not preserve multiline note indentation.

### Common-midpoint NASA7 refit

For a single shared NASA7 split temperature, use the opt-in refit:

```julia
report, output = refit_nasa7_common_tmid("mechanism.yaml", "mechanism-common-tmid.yaml")
```

It requires the chosen `Tmid` to lie inside the shared interval of all supported NASA7 species. It jointly fits both `cp/R` segments, enforces value and first-derivative continuity, preserves `h/RT` and `s/R` at each species' lower temperature bound, and anchors their continuity at the shared midpoint. The report gives maximum absolute changes in `cp/R`, `h/RT`, `s/R`, and `g/RT`. By default, each species is refused if any change exceeds 0.05; refused species retain their original data and midpoint. `force=true` overrides this safeguard explicitly. The output is separate; unsupported NASA7 layouts are listed as skipped. The fit is an opt-in least-squares transformation, so inspect its reported changes before using the generated mechanism.

Mechanism-audit context: Killingsworth et al. describe automated kinetic-mechanism analysis and debugging in [Combustion and Flame 221 (2020), 170–179](https://doi.org/10.1016/j.combustflame.2020.06.010); related Cantera enhancement discussion: [ChemCheck issue #42](https://github.com/Cantera/enhancements/issues/42).

```bibtex
@article{Killingsworth2020CloudMechanismAnalysis,
  author  = {Killingsworth, Nick J. and McNenly, Matthew J. and Whitesides, Russell A. and Wagnon, Scott W.},
  title   = {Cloud based tool for analysis of chemical kinetic mechanisms},
  journal = {Combustion and Flame},
  volume  = {221},
  pages   = {170--179},
  year    = {2020},
  doi     = {10.1016/j.combustflame.2020.06.010}
}
```

### PLOG-to-Chebyshev export

An optional refit writes a separate Cantera mechanism and does not alter its input:

```julia
report, output = refit_plog_to_chebyshev(
    "mechanism.yaml", "mechanism-chebyshev.yaml", 12;
    temperature_range=(300.0, 2500.0), temperature_order=6,
    pressure_order=4, max_log10_error=0.05)
```

The fitter evaluates summed PLOG Arrhenius terms with log-sum-exp, fits the Chebyshev surface over the requested temperature/pressure box, and checks maximum absolute `log10(k)` error on a denser validation grid. It writes the refit only when the error is within the stated bound, unless `force=true` is supplied. The output uses Cantera's Chebyshev format; the native reader still rejects Chebyshev rates. This fit does not support collider-specific or Linear-Burke PLOG reactions.

The Chebyshev representation over a stated `(T,P)` box follows Venkatesh et al. ([AIChE Journal 43 (1997), 1331–1340](https://doi.org/10.1002/aic.690430522)). The rate-refit design was informed by the differentiable PLOG-to-Troe software [KiRATE](https://github.com/CRECKMODELING/KiRATE) at commit [`d5e8e12df9e9bb3073bba1378e74b8bdbcee4177`](https://github.com/CRECKMODELING/KiRATE/tree/d5e8e12df9e9bb3073bba1378e74b8bdbcee4177).

```bibtex
@article{Venkatesh1997PressureTemperatureKinetics,
  author  = {Venkatesh, Prasana K. and Chang, Albert Y. and Dean, Anthony M. and Cohen, Morrel H. and Carr, Robert W.},
  title   = {Parameterization of pressure- and temperature-dependent kinetics in multiple well reactions},
  journal = {AIChE Journal},
  volume  = {43},
  number  = {5},
  pages   = {1331--1340},
  year    = {1997},
  doi     = {10.1002/aic.690430522}
}
```

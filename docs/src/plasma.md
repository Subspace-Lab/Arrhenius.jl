# Plasma API

Low-temperature plasma chemistry lives in the `Arrhenius.Plasma` submodule: the electron energy distribution (EEDF) model and solver, the plasma state, and plasma reactors.

```@autodocs
Modules = [Arrhenius.Plasma]
```

## Fixed-volume electron and gas energy

`FixedVolumePlasmaEnergyReactor` evolves the electron kinetic energy and
heavy-species internal energy of a `PlasmaState` at fixed volume and species
amounts. Electron temperature follows from electron kinetic energy and
electron number. Gas temperature is recovered from the species thermochemistry
over the intersection of the populated heavy species' temperature ranges.
Gas internal energy includes formation energy.

~~~julia
using Arrhenius
include("example/reactors/surface_solver.jl")

reactor = FixedVolumePlasmaEnergyReactor(plasma_state;
    volume=0.01, elastic_conductance=1e-3, absorbed_power=20.0,
    inelastic_power=1.2, wall_power=0.8)
solution = solve_reactor(reactor, (0.0, 6e-6);
    integrator=native_surface_bdf, reltol=1e-9, abstol=1e-13)
report = reactor_properties(reactor, solution.u[end])
~~~

Specify volume in m³, elastic conductance in W/K and powers in W. Power inputs
are constants or functions of time in seconds. Elastic exchange adds
`G * (Te - T)` to the gas and removes the same energy from electrons.
The inelastic and wall losses each accumulate in their own ledger. The
sum of electron, gas and lost energy minus absorbed energy is conserved.
A positive electron population is required. Zero electron kinetic energy
is a valid state and permits subsequent heating.

Use a caller-owned integrator with the callbacks from `reactor_problem`,
including its accepted-state domain check. The optional
`example/reactors/surface_solver.jl` adapter accepts these callbacks and
returns an adaptive QNDF solution. For time-dependent pulses, specify
integrator stop times at power switches or restart at a switch using
`initial_state=solution.u[end]`. The entire state includes the accumulated
energy transfers.

This model accepts prescribed transfers at fixed composition. A matched
discharge would additionally determine collision and wall-loss powers, change
species populations, and update electron kinetics with a consistent EEDF
closure. The existing `PlasmaEnergyReactor` continues to support constant
pressure with independently prescribed electron temperature.

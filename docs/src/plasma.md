# Plasma API

Low-temperature plasma chemistry lives in the `Arrhenius.Plasma` submodule: the electron energy distribution (EEDF) model and solver, the plasma state, and plasma reactors.

To match an absorbed Joule power density at the current gas state, pass a
reduced-field bracket to [`set_absorbed_power_density!`](@ref). In this example
`target` is in W/m³ and the bracket spans 2 to 2.5 Td.

```julia
state = PlasmaState(mechanism)
set_absorbed_power_density!(state, target; bracket=(2e-21, 2.5e-21))
power = plasma_properties(state).joule_heating
```

The bracket selects one side of the EEDF solver's low-field threshold.
On a prepared `PlasmaEnergyRHS`, the same function accepts the current
reactor state vector and refreshes its collision rates at the matched field.
Its enthalpy source is the electron Joule power density times the reactor
volume. This sets a fixed-gas operating point. An electron energy balance
with collisional and wall losses requires additional state and source models.

```@autodocs
Modules = [Arrhenius.Plasma]
```

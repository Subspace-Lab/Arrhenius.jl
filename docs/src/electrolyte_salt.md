# Porous-electrolyte salt transport

`PorousElectrolyteSaltTransport` evolves electrolyte salt concentration
through the negative electrode, separator, and positive electrode at fixed
porosities and effective diffusivities. It uses one shared diffusive flux
per face and zero flux at both current collectors. The source is
`(1-t₊)jᵥ/F`, where `t₊` is constant throughout the electrolyte and
`jᵥ` is the prescribed volumetric electrolyte current in A/m³. For an
applied areal current density `I`, the model uses `+I/Lₙ` in the negative
electrode, zero in the separator, and `−I/Lₚ` in the positive electrode.
The effective diffusivities already include the porous-medium transport
correction. [Dimensional SPMe, Eqs. 48c–h](https://arxiv.org/html/1905.12553#S7)

The example applies 18 mA across a geometric cell area of 0.001 m². Divide
the circuit current by this area to obtain the prescribed 18 A/m². Use the
optional `example/reactors` environment for the QNDF adapter.

~~~julia
using Arrhenius
include("example/reactors/surface_solver.jl")

electrolyte = PorousElectrolyteSaltTransport(
    thicknesses=(90e-6, 25e-6, 70e-6),
    porosities=(0.31, 0.52, 0.37),
    effective_diffusivities=(4.8e-11, 1.26e-10, 7.6e-11),
    transference_number=0.38, cells_per_layer=32)
areal_current = 0.018/0.001
options = (integrator=native_surface_bdf, reltol=1e-9, abstol=1e-7)
pulse = solve_electrolyte_salt(electrolyte, (0.0, 80.0);
    initial_concentration=1000.0, current_density=areal_current, options...)
rest = solve_electrolyte_salt(electrolyte, (80.0, 480.0);
    initial_concentration=pulse.u[end], current_density=0.0, options...)
electrolyte_salt_properties(electrolyte, rest.u[end])
~~~

The pore-volume-weighted salt inventory per geometric area is
`Σ εₖ Δxₖ cₖ` in mol/m². Multiply by the cell area to obtain moles. In the
example it starts at 0.0668 mol/m² and is conserved during the pulse and
the rest. Reported concentrations are in mol/m³ of electrolyte. The
total lithium-ion flux adds the prescribed migration term `t₊ iₑ/F` to
the diffusive flux. Pass the areal current at the reported state to evaluate
that migration term.

A current may also be provided as a callable of time in seconds. To
resolve a discontinuity, use the two-stage call above or give the
integrator the switch time. The model stops representing a physical
concentration solution if prescribed extraction depletes a layer. The
provided domain check can reject negative steps.

This is the salt equation with a prescribed, spatially uniform current
source in each electrode. Full DFN requires concentration-dependent
electrolyte properties as applicable, electrolyte and solid potentials,
solid-particle diffusion, and reaction kinetics linking local
concentrations and potentials to current. [DFN equations](https://docs.pybamm.org/en/v25.6.0/source/examples/notebooks/models/DFN.html)

```@docs
PorousElectrolyteSaltTransport
electrolyte_salt_problem
solve_electrolyte_salt
electrolyte_salt_properties
```

# Zero-dimensional reactors

IdealGasReactor defines a homogeneous closed reactor at constant pressure or volume, with adiabatic or isothermal energy treatment. It provides the state equations and Jacobian independently of any ODE package. Pass the problem to an integrator through solve_reactor.

## Constant-pressure ignition

From the repository root, activate example/reactors and run this example. The optional environment includes SciMLBase and OrdinaryDiffEqBDF; the helper selects QNDF and connects the Arrhenius Jacobian to the integrator.

~~~julia
using Arrhenius
include("example/reactors/ode_solver.jl")

gas = CreateSolution("mechanism/h2o2.yaml")
reactor = IdealGasReactor(gas; temperature=1001.0, pressure=one_atm,
    mole_fractions=Dict("H2" => 2, "O2" => 1, "AR" => 4))
solution = solve_reactor(reactor, (0.0, 0.001); integrator=native_bdf,
    reltol=1e-8, abstol=1e-14)
final = reactor_properties(reactor, solution.u[end])
println((temperature_K=final.temperature, pressure_Pa=final.pressure))
~~~

reactor_properties reports thermodynamic state and conserved quantities so callers can inspect integration drift. Arrhenius.jl does not select a mandatory integrator. See the [reactor examples](examples.md#reactors).

## Closed constant-volume internal-energy state

`InternalEnergyReactor` is an opt-in closed, rigid, adiabatic ideal-gas model.
Its state is `[Y; e]`, where `e` is specific internal energy (J/kg), including
formation energy, and can be negative. The existing `IdealGasReactor` keeps
its temperature state and defaults. Flows, walls, surfaces, constant pressure,
and nonideal thermodynamics are outside the new type's scope.

~~~julia
using Arrhenius
include("example/reactors/ode_solver.jl")
gas = CreateSolution("test/cantera_parity/fixtures/cantera-726522be/h2o2.yaml";
                     phase="ohmech")
r = InternalEnergyReactor(gas; temperature=1100.0, pressure=10one_atm,
    mole_fractions=Dict("H2"=>1.0, "O2"=>0.5, "AR"=>8.0))
sol = solve_reactor(r, (0.0,1.0); integrator=native_bdf,
                    reltol=1e-9, abstol=1e-15)
p = reactor_properties(r, sol.u[end])
~~~

Temperature is recovered from the fixed-composition energy equation before
calling the existing chemistry RHS. The species Jacobian is transformed from
temperature to energy coordinates; the last derivative and Jacobian row are
zero. No mass-fraction normalization or output projection is applied. As with
other mutable RHS workspaces, create independent problems for concurrent solves.

`p.internal_energy` is independently reconstructed from temperature and
composition; `p.integrated_internal_energy` is the stored state coordinate.
Compare them to check inversion error. Zero energy derivative does not promise
bitwise conservation under floating-point BDF arithmetic. For total energy in
joules, multiply specific energy by the initial mass (initial density times
volume). The reactor's equation uses specific quantities and does not introduce
a volume API.

The inversion follows Cantera `726522be` `Reactor.cpp:92–131`'s expansion factor
1.2, 48-bit temperature-bracket target and 100-step bound. A safeguarded
Newton/bisection implementation replaces Boost's root finder; its convergence
and cost are measured separately in ForgeKinetic #90. It requires positive
finite heat capacity and throws on failed bracketing or convergence. The
optional adapter retains QNDF defaults and the existing `-1e-13` trial mass
fraction floor; it tests recovered temperature positivity rather than energy
positivity. No existing solver branch is changed.

Run the existing #59 initialization physical-state regression separately:

~~~sh
julia --project=example/reactors test/cantera_parity/internal_energy_initialization.jl
~~~

It compares mass, volume, reconstructed total energy and all species fractions
after one second to pinned Cantera UV equilibrium and native UV equilibrium,
using the original per-component absolute `1e-7` bound. It does not establish
upstream object-lifecycle API equivalence or full-trajectory accuracy. The
existing 44-scenario optional suite and coverage inventory are unchanged.

Configuration ownership: construction copies the source reactor's mass-fraction
and reaction-multiplier arrays without renormalizing or recomputing density.
Later mutation of those source arrays does not affect the new reactor. Mechanism
data remain shared and read-only. Direct mutation through `r.thermal` is unsupported;
construct a new reactor to change its configuration.

For this model, `native_bdf` accepts `linear_solver=:auto` and `:dense`; both use
the supplied dense Jacobian and ordinary QNDF. Only known physical-domain and
temperature-inversion failures are classified as domain rejections; unrelated
programming exceptions propagate with their original message.

In the fixed #59 benchmark, warm solve samples increased from about 9 ms for the
temperature model to 19–23 ms for the energy model (median ratio 2.12), primarily
paying for temperature recovery. These single-host samples are not a universal
performance guarantee. Stored energy drifted 254 Float64 ULPs (2.91e-8 J total);
independently reconstructed energy drifted 2.94e-8 J, within the original 1e-7 J
physical bound. This is bounded physical error, not exact floating conservation.
The custom root inverse does not implement Cantera's separate full-temperature-
range fallback; failed bracketing/convergence throws.

ForgeKinetic's dedicated internal-energy CI job rebuilds the pinned public patch
chain and runs the original physical-state regression plus ownership/adapter
guards on every PR. The ODE dependencies remain in the separate locked reactor
environment; the default package test entry retains the lightweight API guards.

The internal-energy domain predicate marks only its explicit finite-state,
finite-energy, positive inverse-molecular-weight and finite positive heat-capacity
checks. Those marked failures and the existing temperature-inversion failure are
recoverable at this predicate boundary. An unrelated `DomainError`, like other
programming exceptions, propagates unchanged; classification never matches error
messages. Public property/RHS/Jacobian calls retain their existing exception types.
This does not add recovery around exceptions thrown directly by an ODE RHS or
Jacobian callback, or change any other reactor adapter. The physical `1e-7 J`
criterion and the default temperature-coordinate limitation of #59 remain unchanged.

## Prescribed droplet evaporation

An [`EvaporatingDropletParcel`](@ref) represents already separated spherical
droplets of one liquid with a common initial diameter. The prescribed law
`D² = D₀² - K(t - t₀)` applies until extinction. The remaining liquid mass
is `m₀(D/D₀)³`. The input `K` has units m²/s. This is the steady evaporation
limit from [NASA/TM–2004-212910, Eq. 28](https://ntrs.nasa.gov/api/citations/20040084641/downloads/20040084641.pdf#page=14).

The following setup adds vapor and latent cooling to the native reactor
network. Run it from the repository root with the optional `example/reactors`
environment described above.

~~~julia
using Arrhenius
include("example/reactors/network_solver.jl")

gas = CreateSolution("mechanism/h2o2.yaml")
cylinder = WellStirredReactor(gas; temperature=650.0, pressure=1.2e5,
    mole_fractions=Dict("AR" => 1.0), volume=5e-4, chemistry=false)
parcel = EvaporatingDropletParcel(initial_mass=1e-5, initial_diameter=40e-6,
    evaporation_constant=4e-7, latent_heat=2.30e6, start_time=0.001)
feed = droplet_evaporation_feed(parcel, gas; vapor_species="H2O", vapor_temperature=360.0)
network = ReactorNetwork(merge((; cylinder), feed.nodes); flows=feed.flows, walls=feed.walls)
model = MovingWallNetwork(network; walls=())
tspan = (0.0, 0.006)
stops = [t for t in (parcel.start_time, parcel.extinction_time) if tspan[1] < t < tspan[2]]
result = solve_moving_wall(model, tspan; integrator=native_network_bdf, tstops=stops,
    reltol=1e-10, abstol=1e-14)
gas_state = moving_wall_diagnostics(model, result.u[end], result.t[end])
parcel_state = droplet_evaporation(parcel, result.t[end])
~~~

The gas receives the vapor's enthalpy at the prescribed interface temperature
and supplies the latent heat. With negligible liquid displaced volume, the
remaining liquid energy is `liquid_mass * (h_vapor - latent_heat)` using the
same enthalpy reference as the gas. Add this to the gas internal energy and
the piston work ledger for a closed, otherwise adiabatic gas-plus-liquid
balance. For mass, add the remaining liquid to the gas mass. `latent_energy`
is already included in the gas energy balance through the heat-transfer wall.
The prescribed inputs approximate a fixed transport environment. Jet breakup,
gas entrainment, droplet heating, and transport feedback need separate models.

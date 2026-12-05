"""
    FixedVolumePlasmaEnergyReactor(state; volume=1.0, elastic_conductance,
                                  absorbed_power=0, inelastic_power=0, wall_power=0)

Evolve electron kinetic energy and heavy-species internal energy at fixed
volume (m³) and fixed species amounts from a `PlasmaState`. The elastic
transfer from electrons to the heavy gas is
`elastic_conductance * (Te - T)` in W, with conductance in W/K.

The three powers are nonnegative numbers in W or callables `power(t)` with
time in seconds. Absorbed power enters the electrons. Inelastic and wall
power leave the electrons for separate energy ledgers. The inelastic ledger
represents prescribed energy transferred out of sensible energy. Species
reactions, wall particle fluxes, and EEDF evolution are outside this model.
"""
struct FixedVolumePlasmaEnergyReactor{A,I,W}
    mechanism::PlasmaMechanism
    species_amounts::Vector{Float64}
    volume::Float64
    elastic_conductance::Float64
    absorbed_power::A
    inelastic_power::I
    wall_power::W
    electron_heat_capacity::Float64
    initial_electron_energy::Float64
    initial_gas_temperature::Float64
    initial_gas_energy::Float64
    initial_gas_heat_capacity::Float64
    gas_temperature_bounds::Tuple{Float64,Float64}
    gas_energy_bounds::Tuple{Float64,Float64}
end

function _energy_power_value(value, name)
    value isa Real && isfinite(value) && value >= 0 ||
        throw(ArgumentError("$name must be finite and nonnegative"))
    return value
end

_energy_power_input(value::Real, name) = _energy_power_value(Float64(value), name)
_energy_power_input(callback, name) = callback

_energy_power_at(value::Real, t, name) = value
_energy_power_at(callback, t, name) = _energy_power_value(callback(t), name)

function _fixed_volume_heavy_energy!(workspace, m, amounts, T)
    h, cp, entropy = workspace
    # All thermochemistry evaluated here is on the gas-temperature coordinate.
    # The electron entry is excluded. Its kinetic energy has its own coordinate.
    _plasma_species_thermo!(h, cp, entropy, m, T, T)
    energy, capacity = zero(T), zero(T)
    for k in eachindex(amounts)
        (k == m.electron_index || iszero(amounts[k])) && continue
        energy += amounts[k] * (h[k] - R*T)
        capacity += amounts[k] * (cp[k] - R)
    end
    isfinite(energy) && isfinite(capacity) && capacity > 0 ||
        throw(DomainError(T, "finite heavy-species internal energy and positive heat capacity required"))
    return energy, capacity
end

function FixedVolumePlasmaEnergyReactor(s::PlasmaState; volume=1.0, elastic_conductance,
                                        absorbed_power=0.0, inelastic_power=0.0, wall_power=0.0)
    m = s.mechanism
    m.thermal === nothing && throw(ArgumentError("plasma species thermochemistry required"))
    V = _plasma_positive(volume, "volume")
    conductance = _energy_power_input(Float64(elastic_conductance), "elastic conductance")
    powers = (_energy_power_input(absorbed_power, "absorbed power"),
        _energy_power_input(inelastic_power, "inelastic power"),
        _energy_power_input(wall_power, "wall power"))
    amounts = (s.density*V) .* s.mass_fractions ./ m.MW
    all(n -> isfinite(n) && n >= 0, amounts) ||
        throw(ArgumentError("finite nonnegative initial species amounts required"))
    electron_amount = _plasma_positive(amounts[m.electron_index], "electron amount")
    electron_capacity = _plasma_positive(1.5R*electron_amount, "electron heat capacity")
    electron_energy = _plasma_positive(electron_capacity*plasma_properties(s).Te, "initial electron energy")
    active = [k for k in eachindex(amounts) if k != m.electron_index && amounts[k] > 0]
    isempty(active) && throw(ArgumentError("at least one populated heavy species is required"))
    ranges = m.thermal.thermo.Trange
    lower = maximum(ranges[k,1] for k in active)
    upper = minimum(ranges[k,3] for k in active)
    lower < upper && lower <= s.temperature <= upper ||
        throw(ArgumentError("initial gas temperature must be within the populated heavy-species thermo ranges"))
    workspace = ntuple(_ -> zeros(m.n_species), 3)
    initial_energy, initial_capacity = _fixed_volume_heavy_energy!(workspace, m, amounts, s.temperature)
    minimum_energy, _ = _fixed_volume_heavy_energy!(workspace, m, amounts, lower)
    maximum_energy, _ = _fixed_volume_heavy_energy!(workspace, m, amounts, upper)
    minimum_energy <= initial_energy <= maximum_energy && minimum_energy < maximum_energy ||
        throw(ArgumentError("initial gas energy must be bracketed by the heavy-species thermo range"))
    return FixedVolumePlasmaEnergyReactor(m, amounts, V, conductance, powers...,
        electron_capacity, electron_energy, s.temperature, initial_energy, initial_capacity,
        (lower,upper), (minimum_energy,maximum_energy))
end

"""
    reactor_state(reactor::FixedVolumePlasmaEnergyReactor)

Return `[electron_energy, gas_internal_energy, inelastic_energy, wall_energy,
absorbed_energy]` in joules. The initial ledger entries are zero.
"""
reactor_state(r::FixedVolumePlasmaEnergyReactor) =
    [r.initial_electron_energy, r.initial_gas_energy, 0.0, 0.0, 0.0]

struct _FixedVolumePlasmaEnergyRHS{R}
    reactor::R
    thermo_workspace::NTuple{3,Vector{Float64}}
end

reactor_rhs(r::FixedVolumePlasmaEnergyReactor) =
    _FixedVolumePlasmaEnergyRHS(r, ntuple(_ -> zeros(r.mechanism.n_species), 3))

function _fixed_volume_gas_temperature!(rhs::_FixedVolumePlasmaEnergyRHS, target)
    r = rhs.reactor
    lo, hi = r.gas_temperature_bounds
    low_energy, high_energy = r.gas_energy_bounds
    isfinite(target) && low_energy <= target <= high_energy ||
        throw(DomainError(target, "heavy-species internal energy is outside the thermochemical range"))
    T = clamp(r.initial_gas_temperature +
        (target-r.initial_gas_energy)/r.initial_gas_heat_capacity, lo, hi)
    # Reuse the 48-bit temperature criterion and 100-evaluation budget from
    # InternalEnergyReactors, with the mechanism's fit interval as the bracket.
    for _ in 1:100
        energy, cv = _fixed_volume_heavy_energy!(rhs.thermo_workspace, r.mechanism, r.species_amounts, T)
        residual = energy-target
        correction = residual/cv
        # Require an energy residual as well as a small bracket. A fit
        # discontinuity can produce a narrow sign-changing bracket with no root.
        energy_tolerance = 2.0^-47 * max(abs(target), abs(energy), cv*T)
        abs(residual) <= energy_tolerance && return T, cv
        hi-lo <= 2.0^-47*lo && break
        if residual > 0
            hi = T
        else
            lo = T
        end
        next = T-correction
        T = lo < next < hi ? next : lo+(hi-lo)/2
    end
    throw(DomainError(target, "no converged heavy-species internal-energy root in the thermo range"))
end

function (rhs::_FixedVolumePlasmaEnergyRHS)(du, u, p, t)
    length(du) == length(u) == 5 || throw(DimensionMismatch("plasma energy state length"))
    r = rhs.reactor
    T, _ = _fixed_volume_gas_temperature!(rhs, u[2])
    Te = u[1]/r.electron_heat_capacity
    isfinite(Te) || throw(DomainError(u[1], "finite electron temperature required"))
    elastic = r.elastic_conductance * (Te-T)
    inelastic = _energy_power_at(r.inelastic_power, t, "inelastic power")
    wall = _energy_power_at(r.wall_power, t, "wall power")
    absorbed = _energy_power_at(r.absorbed_power, t, "absorbed power")
    du[1] = absorbed-elastic-inelastic-wall
    du[2] = elastic
    du[3] = inelastic
    du[4] = wall
    du[5] = absorbed
    return nothing
end

function reactor_jacobian!(J, u, rhs::_FixedVolumePlasmaEnergyRHS, t=0)
    size(J) == (5,5) && length(u) == 5 || throw(DimensionMismatch("plasma energy Jacobian shape"))
    r = rhs.reactor
    _, cv = _fixed_volume_gas_temperature!(rhs, u[2])
    elastic = r.elastic_conductance
    fill!(J, 0)
    J[2,1] = elastic/r.electron_heat_capacity
    J[2,2] = -elastic/cv
    J[1,1], J[1,2] = -J[2,1], -J[2,2]
    return nothing
end

function _fixed_volume_energy_outside_domain(r, u)
    return length(u) != 5 || any(x -> !isfinite(x), u) ||
        u[1] < 0 || !isfinite(u[1]/r.electron_heat_capacity) ||
        !(r.gas_energy_bounds[1] <= u[2] <= r.gas_energy_bounds[2]) ||
        min(u[3], u[4], u[5]) < 0
end

"""
    reactor_properties(reactor::FixedVolumePlasmaEnergyReactor, u=reactor_state(reactor))

Report the two temperatures (K), pressure (Pa), species amounts (kmol),
electron number density (m⁻³), mean electron energy (eV), and energy
coordinates (J). `energy_balance` is the sum of electron, gas, inelastic
and wall energy minus absorbed energy. It equals its initial value
throughout an exact integration.
"""
function reactor_properties(rhs::_FixedVolumePlasmaEnergyRHS, u)
    r = rhs.reactor
    _fixed_volume_energy_outside_domain(r, u) && throw(DomainError(u, "invalid fixed-volume plasma energy state"))
    electron_energy, gas_internal_energy, inelastic_energy, wall_energy, absorbed_energy = u
    T, gas_heat_capacity = _fixed_volume_gas_temperature!(rhs, gas_internal_energy)
    Te = electron_energy/r.electron_heat_capacity
    electron_index = r.mechanism.electron_index
    electron_amount = r.species_amounts[electron_index]
    heavy_amount = sum(r.species_amounts[k] for k in eachindex(r.species_amounts) if k != electron_index)
    P = R*(electron_amount*Te+heavy_amount*T)/r.volume
    electron_number = electron_amount*_EEDF_AVOGADRO_KMOL
    electron_number_density = electron_number/r.volume
    mean_electron_energy = electron_energy/(electron_number*_EEDF_ELECTRON_CHARGE)
    energy_balance = electron_energy+gas_internal_energy+inelastic_energy+wall_energy-absorbed_energy
    return (; T, Te, P, volume=r.volume, species_amounts=copy(r.species_amounts),
        electron_number_density, mean_electron_energy, gas_heat_capacity,
        electron_heat_capacity=r.electron_heat_capacity, electron_energy, gas_internal_energy,
        inelastic_energy, wall_energy, absorbed_energy, energy_balance)
end

reactor_properties(r::FixedVolumePlasmaEnergyReactor, u=reactor_state(r)) =
    reactor_properties(reactor_rhs(r), u)

"""
    reactor_problem(reactor::FixedVolumePlasmaEnergyReactor, tspan; initial_state=reactor_state(reactor))

Return the ODE callbacks including an analytic state Jacobian and an
accepted-state domain check. Pass a previously accepted full state to restart.
For discontinuous prescribed powers, restart at the switches or give the
integrator its corresponding stop times.
"""
function reactor_problem(r::FixedVolumePlasmaEnergyReactor, tspan; initial_state=reactor_state(r))
    length(tspan) == 2 && all(isfinite, tspan) && tspan[2] > tspan[1] ||
        throw(ArgumentError("finite increasing integration interval required"))
    u0 = collect(Float64, initial_state)
    _fixed_volume_energy_outside_domain(r, u0) &&
        throw(ArgumentError("invalid initial fixed-volume plasma energy state"))
    rhs = reactor_rhs(r)
    return (f=rhs, jac=(J,u,p,t)->reactor_jacobian!(J,u,rhs,t), tgrad=nothing,
        u0=u0, tspan=(float(tspan[1]), float(tspan[2])), p=nothing,
        isoutofdomain=(u,p,t)->_fixed_volume_energy_outside_domain(r,u))
end

function solve_reactor(r::FixedVolumePlasmaEnergyReactor, tspan;
                       integrator, initial_state=reactor_state(r), kwargs...)
    return integrator(reactor_problem(r,tspan; initial_state); kwargs...)
end

export FixedVolumePlasmaEnergyReactor

"""
    PrescribedBurnTwoZone(; mass, gas_constant, gamma, temperature,
                            heat_release, volume, burn_rate, start_time=0.0)

A closed cylinder with unburned and burned zones at a common pressure.
Both zones use the same calorically perfect gas with specific gas constant
`gas_constant` (J/kg/K) and ratio of specific heats `gamma`. The initial
charge is entirely unburned and follows an isentrope as its mass is
transferred. `heat_release` adds energy in J per kg transferred to the
burned zone. The initial temperature is in K and trapped mass is in kg.

Supply the cylinder `volume` as a constant in m³ or a function returning
`(volume, volume_rate)` in m³ and m³/s. The rate must be the derivative of
the volume for the pressure work and first-law diagnostic to agree. Supply
`burn_rate` as the prescribed
nonnegative derivative of burned mass fraction in s⁻¹, as a constant or a
function. Callbacks use absolute time in seconds. End the burn or set the
rate to zero before the integral exceeds one. The model resolves mass
transfer, pressure, zone temperatures and piston work from these inputs.
"""
struct PrescribedBurnTwoZone{V,B}
    mass::Float64
    gas_constant::Float64
    gamma::Float64
    temperature::Float64
    heat_release::Float64
    volume::V
    burn_rate::B
    start_time::Float64
    initial_volume::Float64
    initial_pressure::Float64
end

_two_zone_volume(volume::Real, t) = (volume, zero(volume))
_two_zone_volume(volume, t) = volume(t)
_two_zone_rate(rate::Real, t) = rate
_two_zone_rate(rate, t) = rate(t)

function _two_zone_volume_at(volume, t)
    value, rate = _two_zone_volume(volume, t)
    isfinite(value) && value > 0 && isfinite(rate) ||
        throw(DomainError((value, rate), "positive finite cylinder volume and finite volume rate required"))
    return value, rate
end

function PrescribedBurnTwoZone(; mass, gas_constant, gamma, temperature,
                               heat_release, volume, burn_rate, start_time=0.0)
    mass, gas_constant, gamma, temperature, heat_release, start_time =
        Float64.((mass, gas_constant, gamma, temperature, heat_release, start_time))
    all(x -> isfinite(x) && x > 0, (mass, gas_constant, temperature)) ||
        throw(ArgumentError("positive finite mass, gas constant, and temperature required"))
    isfinite(gamma) && gamma > 1 || throw(ArgumentError("finite gamma greater than one required"))
    isfinite(heat_release) && heat_release >= 0 ||
        throw(ArgumentError("finite nonnegative heat release required"))
    isfinite(start_time) || throw(ArgumentError("finite cylinder start time required"))
    initial_volume = Float64(first(_two_zone_volume_at(volume, start_time)))
    initial_pressure = mass*gas_constant*temperature/initial_volume
    isfinite(initial_pressure) && initial_pressure > 0 ||
        throw(ArgumentError("positive finite initial cylinder pressure required"))
    return PrescribedBurnTwoZone(mass, gas_constant, gamma, temperature, heat_release,
                                 volume, burn_rate, start_time, initial_volume, initial_pressure)
end

"""
    two_zone_burn_state(model)

Return an independent initial state `[x_b, eta, W_out]`. The dimensionless
pressure coordinate is `eta = p*V^gamma/(p0*V0^gamma)-1`. `W_out` is the
cumulative piston work in joules, positive for expansion.
"""
two_zone_burn_state(::PrescribedBurnTwoZone) = zeros(3)

# Match the absolute mass-fraction roundoff allowance in the reactor
# example integrator. Positive trace burned masses remain physical zones.
const _two_zone_fraction_tolerance = 1e-13

function _two_zone_isoutofdomain(u)
    length(u) == 3 && all(isfinite, u) || return true
    x, eta, _ = u
    return !(-_two_zone_fraction_tolerance <= x <= 1+_two_zone_fraction_tolerance) ||
           eta < 0 || (x <= 0 && eta > 0)
end

"""
    two_zone_burn_problem(model, tspan; initial_state=nothing)

Prepare native ODE callbacks for a caller-owned integrator. The pressure
coordinate evolves without differencing the volume callback. The work
coordinate independently integrates `p*dV/dt`. When restarting, pass the
previous final state, its absolute end time and the same model to preserve
the reference isentrope and work history.
"""
function two_zone_burn_problem(model::PrescribedBurnTwoZone, tspan; initial_state=nothing)
    length(tspan) == 2 && all(isfinite, tspan) && model.start_time <= tspan[1] < tspan[2] ||
        throw(ArgumentError("finite increasing tspan at or after the cylinder start required"))
    if isnothing(initial_state)
        tspan[1] == model.start_time ||
            throw(ArgumentError("restart requires the earlier final state"))
        initial_state = two_zone_burn_state(model)
    end
    _two_zone_isoutofdomain(initial_state) && throw(ArgumentError("invalid two-zone cylinder state"))
    gamma = model.gamma
    heat_scale = (gamma-1)*model.heat_release/(model.gas_constant*model.temperature)

    function rhs(du, u, p, t)
        volume, volume_rate = _two_zone_volume_at(model.volume, t)
        burn_rate = _two_zone_rate(model.burn_rate, t)
        isfinite(burn_rate) && burn_rate >= 0 ||
            throw(DomainError(burn_rate, "finite nonnegative burn rate required"))
        volume_ratio = volume/model.initial_volume
        du[1] = burn_rate
        du[2] = heat_scale*volume_ratio^(gamma-1)*burn_rate
        du[3] = model.initial_pressure*volume_ratio^(-gamma)*(1+u[2])*volume_rate
        return nothing
    end
    function jacobian(J, u, p, t)
        volume, volume_rate = _two_zone_volume_at(model.volume, t)
        fill!(J, 0)
        J[3,2] = model.initial_pressure*(volume/model.initial_volume)^(-gamma)*volume_rate
        return nothing
    end
    return (f=rhs, jac=jacobian, tgrad=nothing, u0=collect(Float64, initial_state),
            tspan=(float(tspan[1]),float(tspan[2])), p=nothing,
            isoutofdomain=(u,p,t) -> _two_zone_isoutofdomain(u))
end

"""
    solve_two_zone_burn(model, tspan; integrator, initial_state=nothing, kwargs...)

Integrate the prescribed burn with the caller's `integrator(problem; kwargs...)`
and return its solution unchanged.
"""
function solve_two_zone_burn(model::PrescribedBurnTwoZone, tspan; integrator,
                             initial_state=nothing, kwargs...)
    return integrator(two_zone_burn_problem(model, tspan; initial_state); kwargs...)
end

"""
    two_zone_burn_diagnostics(model, u, t=model.start_time)

Report common pressure (Pa), cylinder volume (m³), masses (kg), zone
temperatures (K), internal energy, heat input and work output (J), and the
mass, volume and first-law residuals. An absent zone has zero mass, volume
and internal energy and a temperature of `nothing`. The reported burned
fraction rounds endpoint overshoot within 1e-13 to the physical bound.
"""
function two_zone_burn_diagnostics(model::PrescribedBurnTwoZone, u, t=model.start_time)
    _two_zone_isoutofdomain(u) && throw(ArgumentError("invalid two-zone cylinder state"))
    isfinite(t) && t >= model.start_time || throw(ArgumentError("invalid cylinder diagnostic time"))
    volume, _ = _two_zone_volume_at(model.volume, t)
    x = clamp(u[1], 0, 1)
    eta, work_output = u[2], u[3]
    gamma = model.gamma
    log_pressure_ratio = log1p(eta) - gamma*log(volume/model.initial_volume)
    pressure = model.initial_pressure*exp(log_pressure_ratio)
    unburned_temperature = model.temperature*exp((gamma-1)/gamma*log_pressure_ratio)
    isfinite(pressure) && pressure > 0 && isfinite(unburned_temperature) && unburned_temperature > 0 ||
        throw(DomainError((pressure, unburned_temperature), "positive finite pressure and temperature required"))
    # Directly subtracting the unburned volume from the cylinder volume
    # loses the newly burned zone when x and eta are below machine precision.
    thermal_log = log1p(eta)/gamma
    excess = expm1(thermal_log)
    volume_scale = volume/exp(thermal_log)
    cv = model.gas_constant/(gamma-1)
    burned_mass = model.mass*x
    unburned_mass = model.mass*(1-x)
    burned_temperature = iszero(x) ? nothing : unburned_temperature*(1+excess/x)
    isnothing(burned_temperature) || isfinite(burned_temperature) ||
        throw(DomainError(burned_temperature, "finite burned-zone temperature required"))
    burned_volume = volume_scale*(x+excess)
    unburned_volume = volume_scale*(1-x)
    unburned_energy = unburned_mass*cv*unburned_temperature
    burned_energy = iszero(x) ? 0.0 : burned_mass*cv*burned_temperature
    internal_energy = burned_energy + unburned_energy
    initial_energy = model.mass*cv*model.temperature
    heat_input = model.heat_release*burned_mass
    burned = (mass=burned_mass, volume=burned_volume, temperature=burned_temperature,
              internal_energy=burned_energy)
    unburned = (mass=unburned_mass, volume=unburned_volume,
                temperature=x == 1 ? nothing : unburned_temperature,
                internal_energy=unburned_energy)
    return (; pressure, volume, burned_fraction=x, burned, unburned, internal_energy,
             heat_input, work_output, mass_residual=burned_mass+unburned_mass-model.mass,
             volume_residual=burned_volume+unburned_volume-volume,
             energy_residual=(internal_energy-initial_energy)+work_output-heat_input)
end

export PrescribedBurnTwoZone, two_zone_burn_state, two_zone_burn_problem
export solve_two_zone_burn, two_zone_burn_diagnostics

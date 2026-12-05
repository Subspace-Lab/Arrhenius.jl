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

function _two_zone_span(model, tspan)
    length(tspan) == 2 && all(isfinite, tspan) && model.start_time <= tspan[1] < tspan[2] ||
        throw(ArgumentError("finite increasing tspan at or after the cylinder start required"))
    return (float(tspan[1]), float(tspan[2]))
end

function _two_zone_derivatives!(du, burn_rate, heat_scale, gamma, volume_ratio, pressure, volume_rate)
    du[1] = burn_rate
    du[2] = heat_scale*volume_ratio^(gamma-1)*burn_rate
    du[3] = pressure*volume_rate
    return nothing
end

_two_zone_heat_scale(model) =
    (model.gamma-1)*model.heat_release/(model.gas_constant*model.temperature)

"""
    two_zone_burn_problem(model, tspan; initial_state=nothing)

Prepare native ODE callbacks for a caller-owned integrator. The pressure
coordinate evolves without differencing the volume callback. The work
coordinate independently integrates `p*dV/dt`. When restarting, pass the
previous final state, its absolute end time and the same model to preserve
the reference isentrope and work history.
"""
function two_zone_burn_problem(model::PrescribedBurnTwoZone, tspan; initial_state=nothing)
    times = _two_zone_span(model, tspan)
    if isnothing(initial_state)
        tspan[1] == model.start_time ||
            throw(ArgumentError("restart requires the earlier final state"))
        initial_state = two_zone_burn_state(model)
    end
    _two_zone_isoutofdomain(initial_state) && throw(ArgumentError("invalid two-zone cylinder state"))
    gamma = model.gamma
    heat_scale = _two_zone_heat_scale(model)

    function rhs(du, u, p, t)
        volume, volume_rate = _two_zone_volume_at(model.volume, t)
        burn_rate = _two_zone_rate(model.burn_rate, t)
        isfinite(burn_rate) && burn_rate >= 0 ||
            throw(DomainError(burn_rate, "finite nonnegative burn rate required"))
        volume_ratio = volume/model.initial_volume
        pressure = model.initial_pressure*volume_ratio^(-gamma)*(1+u[2])
        return _two_zone_derivatives!(du, burn_rate, heat_scale, gamma, volume_ratio,
                                      pressure, volume_rate)
    end
    function jacobian(J, u, p, t)
        volume, volume_rate = _two_zone_volume_at(model.volume, t)
        fill!(J, 0)
        J[3,2] = model.initial_pressure*(volume/model.initial_volume)^(-gamma)*volume_rate
        return nothing
    end
    return (f=rhs, jac=jacobian, tgrad=nothing, u0=collect(Float64, initial_state),
            tspan=times, p=nothing,
            isoutofdomain=(u,p,t) -> _two_zone_isoutofdomain(u))
end

function _two_zone_thermal_state(model, eta, volume)
    gamma = model.gamma
    log_pressure_ratio = log1p(eta) - gamma*log(volume/model.initial_volume)
    pressure = model.initial_pressure*exp(log_pressure_ratio)
    unburned_temperature = model.temperature*exp((gamma-1)/gamma*log_pressure_ratio)
    isfinite(pressure) && pressure > 0 && isfinite(unburned_temperature) && unburned_temperature > 0 ||
        throw(DomainError((pressure, unburned_temperature), "positive finite pressure and temperature required"))
    # Subtraction from the cylinder volume would lose a trace burned zone.
    thermal_log = log1p(eta)/gamma
    return (; pressure, unburned_temperature, excess=expm1(thermal_log),
            volume_scale=volume/exp(thermal_log))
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
    pressure, unburned_temperature, excess, volume_scale = _two_zone_thermal_state(model, eta, volume)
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

"""
    SphericalFlameTwoZone(; mass, gas_constant, gamma, temperature, heat_release,
                            volume, seed_fraction, spark_energy, burning_speed,
                            wall_distance, start_time=0.0)

A closed common-pressure cylinder with a finite ignition seed and an
unconfined spherical premixed front. Use the same trapped charge, volume
and constant-property inputs as [`PrescribedBurnTwoZone`](@ref), evaluated
immediately before ignition at `start_time`. Ignition converts
`seed_fraction` of the trapped mass at fixed volume. Its chemical heat and
the additional net spark energy deposited in the gas (`spark_energy`, J)
are deposited once. The initial state represents the mechanically relaxed
gas immediately after that impulse.

Supply a nonnegative fresh-gas-relative `burning_speed` in m/s, as a
constant or a function `(T_unburned, pressure)` in K and Pa. The burned mass
rate is the fresh gas density times this speed and the spherical area
recovered from the actual burned volume. Supply the nearest-wall
`wall_distance` from the ignition site in m, as a constant or a continuous
function of absolute time in s. It must be positive and smaller than
the radius of a sphere of cylinder volume. Use a terminating
wall-clearance event with the integrator.

This early-flame model assumes a mechanically relaxed kernel and uniform
zones. Ignition viability, stretch, turbulence, quench and the shape of a
front after wall contact require additional models.
"""
struct SphericalFlameTwoZone{C<:PrescribedBurnTwoZone,S,D}
    cylinder::C
    seed_fraction::Float64
    spark_energy::Float64
    burning_speed::S
    wall_distance::D
end

function SphericalFlameTwoZone(; mass, gas_constant, gamma, temperature, heat_release,
                                volume, seed_fraction, spark_energy, burning_speed,
                                wall_distance, start_time=0.0)
    cylinder = PrescribedBurnTwoZone(; mass, gas_constant, gamma, temperature, heat_release,
                                     volume, burn_rate=0.0, start_time)
    seed, spark = Float64(seed_fraction), Float64(spark_energy)
    isfinite(seed) && 0 < seed < 1 || throw(ArgumentError("seed_fraction must be in (0, 1)"))
    isfinite(spark) && spark >= 0 || throw(ArgumentError("finite nonnegative spark_energy required"))
    burning_speed isa Real && _spherical_burning_speed(burning_speed, temperature, cylinder.initial_pressure)
    model = SphericalFlameTwoZone(cylinder, seed, spark, burning_speed, wall_distance)
    state = two_zone_burn_state(model)
    _two_zone_isoutofdomain(state) && throw(ArgumentError("invalid post-ignition cylinder state"))
    _spherical_flame_clearance(model, state, cylinder.start_time) > 0 ||
        throw(ArgumentError("ignition seed must lie strictly inside the nearest wall"))
    return model
end

function two_zone_burn_state(model::SphericalFlameTwoZone)
    cylinder = model.cylinder
    seed_eta = _two_zone_heat_scale(cylinder)*model.seed_fraction
    spark_eta = (cylinder.gamma-1)*model.spark_energy/(cylinder.initial_pressure*cylinder.initial_volume)
    return [model.seed_fraction, seed_eta+spark_eta, 0.0]
end

_spherical_value(value::Real, args...) = value
_spherical_value(callback, args...) = callback(args...)

function _spherical_burning_speed(speed, temperature, pressure)
    value = _spherical_value(speed, temperature, pressure)
    value isa Real && isfinite(value) && value >= 0 ||
        throw(DomainError(value, "finite nonnegative fresh-gas-relative speed required"))
    return value
end

_sphere_radius(volume) = cbrt(volume/(4π/3))

function _spherical_front_radius(x, thermal)
    radius = _sphere_radius(thermal.volume_scale*(x+thermal.excess))
    radius > 0 && isfinite(radius) ||
        throw(DomainError(radius, "positive finite flame radius required"))
    return radius
end

function _spherical_wall_clearance(model, radius, volume, t)
    distance = _spherical_value(model.wall_distance, t)
    distance isa Real && isfinite(distance) && 0 < distance < _sphere_radius(volume) ||
        throw(DomainError(distance, "wall distance must be positive and below the cylinder-equivalent radius"))
    return distance-radius
end

function _spherical_flame_clearance(model, u, t)
    cylinder = model.cylinder
    volume, _ = _two_zone_volume_at(cylinder.volume, t)
    thermal = _two_zone_thermal_state(cylinder, u[2], volume)
    return _spherical_wall_clearance(model, _spherical_front_radius(u[1], thermal), volume, t)
end

"""
    two_zone_burn_problem(model::SphericalFlameTwoZone, tspan; initial_state=nothing)

Prepare the spherical front ODE from the post-ignition state or a checkpoint
strictly before wall contact. The returned `wall_clearance(u, p, t)` is
positive before contact, zero at contact and negative beyond. The caller's
integrator must terminate at its first zero and choose time steps that
resolve any motion in `wall_distance`. Trial evaluations can straddle the
event. The reactor does not prescribe a post-contact continuation.
"""
function two_zone_burn_problem(model::SphericalFlameTwoZone, tspan; initial_state=nothing)
    cylinder = model.cylinder
    times = _two_zone_span(cylinder, tspan)
    ignition = two_zone_burn_state(model)
    if times[1] == cylinder.start_time
        isnothing(initial_state) || initial_state == ignition ||
            throw(ArgumentError("the start state must match the post-ignition state"))
        initial_state = ignition
    elseif isnothing(initial_state)
        throw(ArgumentError("restart requires the earlier final state"))
    end
    _two_zone_isoutofdomain(initial_state) && throw(ArgumentError("invalid two-zone cylinder state"))
    ignition[1] <= initial_state[1] < 1 && initial_state[2] >= ignition[2] ||
        throw(ArgumentError("restart state must follow the ignition seed and precede full burn"))
    wall_clearance(u, p, t) = _spherical_flame_clearance(model, u, t)
    wall_clearance(initial_state, nothing, times[1]) > 0 ||
        throw(ArgumentError("start or restart must precede wall contact"))
    heat_scale = _two_zone_heat_scale(cylinder)

    function rhs(du, u, p, t)
        volume, volume_rate = _two_zone_volume_at(cylinder.volume, t)
        thermal = _two_zone_thermal_state(cylinder, u[2], volume)
        radius = _spherical_front_radius(u[1], thermal)
        speed = _spherical_burning_speed(model.burning_speed, thermal.unburned_temperature,
                                        thermal.pressure)
        # rho_u/m = 1/volume_scale on the unburned isentrope.
        burn_rate = (4π*radius^2/thermal.volume_scale)*speed
        isfinite(burn_rate) || throw(DomainError(burn_rate, "finite burned fraction rate required"))
        return _two_zone_derivatives!(du, burn_rate, heat_scale, cylinder.gamma,
                                      volume/cylinder.initial_volume, thermal.pressure, volume_rate)
    end
    return (f=rhs, jac=nothing, tgrad=nothing, u0=collect(Float64, initial_state),
            tspan=times, p=nothing, isoutofdomain=(u,p,t) -> _two_zone_isoutofdomain(u),
            wall_clearance=wall_clearance)
end

"""
    solve_two_zone_burn(model, tspan; integrator, initial_state=nothing, kwargs...)

Integrate with the caller's `integrator(problem; kwargs...)` and return its
solution. For a spherical front, the integrator must honor the
wall-clearance stopping condition.
"""
function solve_two_zone_burn(model::Union{PrescribedBurnTwoZone,SphericalFlameTwoZone}, tspan; integrator,
                             initial_state=nothing, kwargs...)
    return integrator(two_zone_burn_problem(model, tspan; initial_state); kwargs...)
end

"""
    two_zone_burn_diagnostics(model::SphericalFlameTwoZone, u, t)

Report both zone balances, the front radius and remaining wall clearance in m.
`heat_input` includes `chemical_heat_input` and the one-time `spark_energy`.
"""
function two_zone_burn_diagnostics(model::SphericalFlameTwoZone, u, t=model.cylinder.start_time)
    report = two_zone_burn_diagnostics(model.cylinder, u, t)
    front_radius = _sphere_radius(report.burned.volume)
    clearance = _spherical_wall_clearance(model, front_radius, report.volume, t)
    return (; report..., front_radius, wall_clearance=clearance,
            chemical_heat_input=report.heat_input, spark_energy=model.spark_energy,
            heat_input=report.heat_input+model.spark_energy,
            energy_residual=report.energy_residual-model.spark_energy)
end

export PrescribedBurnTwoZone, SphericalFlameTwoZone, two_zone_burn_state, two_zone_burn_problem
export solve_two_zone_burn, two_zone_burn_diagnostics

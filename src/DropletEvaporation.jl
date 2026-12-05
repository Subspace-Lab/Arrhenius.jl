"""
    EvaporatingDropletParcel(; initial_mass, initial_diameter, evaporation_constant,
                             latent_heat, start_time=0.0)

A monodisperse liquid parcel with a prescribed constant-K D² evaporation law.
The initial mass is in kg, the initial diameter in m, the evaporation constant
in m²/s, the latent heat in J/kg, and the start time in seconds. The droplet
count and liquid density are constant during evaporation, so the remaining
liquid mass scales with the cube of the diameter.

The source starts at `start_time` and ends at `extinction_time`. A zero
evaporation constant gives zero transfer and an infinite extinction time.
"""
struct EvaporatingDropletParcel
    initial_mass::Float64
    initial_diameter::Float64
    latent_heat::Float64
    start_time::Float64
    lifetime::Float64
    extinction_time::Float64
    peak_vapor_rate::Float64

    function EvaporatingDropletParcel(; initial_mass, initial_diameter, evaporation_constant,
                                       latent_heat, start_time=0.0)
        mass, diameter, constant, latent, start = Float64.((initial_mass, initial_diameter,
            evaporation_constant, latent_heat, start_time))
        isfinite(mass) && mass >= 0 || throw(ArgumentError("initial mass must be finite and nonnegative"))
        isfinite(diameter) && diameter > 0 || throw(ArgumentError("initial diameter must be positive and finite"))
        isfinite(constant) && constant >= 0 || throw(ArgumentError("evaporation constant must be finite and nonnegative"))
        isfinite(latent) && latent >= 0 || throw(ArgumentError("latent heat must be finite and nonnegative"))
        isfinite(start) || throw(ArgumentError("start time must be finite"))

        if iszero(constant)
            return new(mass, diameter, latent, start, Inf, Inf, 0.0)
        end
        lifetime = (diameter / sqrt(constant))^2
        stop = start + lifetime
        isfinite(lifetime) && lifetime > 0 && isfinite(stop) && stop > start ||
            throw(ArgumentError("evaporation duration must span a positive finite time interval"))
        peak_rate = 1.5 * (mass / lifetime)
        all(isfinite, (peak_rate, latent * peak_rate, latent * mass)) ||
            throw(ArgumentError("evaporation rate and latent heat transfer must be finite"))
        return new(mass, diameter, latent, start, lifetime, stop, peak_rate)
    end
end

"""
    droplet_evaporation(parcel, time)

Evaluate the parcel's diameter (m), remaining liquid and cumulative vapor mass
(kg), and instantaneous vapor mass rate (kg/s). `latent_energy` and `latent_power`
are the cumulative (J) and instantaneous (W) heat removed from the gas when
the parcel is attached through [`droplet_evaporation_feed`](@ref).
The source is active at the onset and zero at and after extinction.
"""
function droplet_evaporation(parcel::EvaporatingDropletParcel, time)
    t = Float64(time)
    isfinite(t) || throw(ArgumentError("parcel evaluation time must be finite"))
    mass, diameter = parcel.initial_mass, parcel.initial_diameter
    if t < parcel.start_time || isinf(parcel.lifetime)
        return (diameter=diameter, liquid_mass=mass, vapor_mass=0.0, vapor_mass_rate=0.0,
                latent_energy=0.0, latent_power=0.0)
    end
    if t >= parcel.extinction_time
        return (diameter=0.0, liquid_mass=0.0, vapor_mass=mass, vapor_mass_rate=0.0,
                latent_energy=parcel.latent_heat * mass, latent_power=0.0)
    end

    age = min((t - parcel.start_time) / parcel.lifetime, 1.0)
    squared_diameter_ratio = 1 - age
    diameter_ratio = sqrt(squared_diameter_ratio)
    liquid = mass * (squared_diameter_ratio * diameter_ratio)
    # Factor 1 - diameter_ratio^3 to retain small vapor masses near onset.
    vapor = mass * (age * (1 + squared_diameter_ratio / (1 + diameter_ratio)))
    rate = parcel.peak_vapor_rate * diameter_ratio
    return (diameter=diameter * diameter_ratio, liquid_mass=liquid, vapor_mass=vapor,
            vapor_mass_rate=rate, latent_energy=parcel.latent_heat * vapor,
            latent_power=parcel.latent_heat * rate)
end

"""
    droplet_evaporation_feed(parcel, gas; vapor_species, vapor_temperature,
                             cylinder=:cylinder, vapor_node=:droplet_vapor)

Return `nodes`, `flows`, and `walls` for a [`ReactorNetwork`](@ref).
The named vapor reservoir supplies the pure gas species at `vapor_temperature`
(K). Its nominal pressure is one atmosphere. The mass-flow controller adds
vapor enthalpy to the cylinder and the heat-transfer wall removes the latent
power from it. Include these fixed heat walls in the base network when wrapping
it in a [`MovingWallNetwork`](@ref).

This is a prescribed evaporation model with fixed vapor temperature and negligible
liquid displaced volume. When integrating, include a stop at `parcel.start_time`
and at finite `parcel.extinction_time` if they lie inside the time span.
"""
function droplet_evaporation_feed(parcel::EvaporatingDropletParcel, gas::Solution;
                                  vapor_species, vapor_temperature,
                                  cylinder::Symbol=:cylinder, vapor_node::Symbol=:droplet_vapor)
    vapor_node != cylinder || throw(ArgumentError("vapor and cylinder nodes must differ"))
    vapor = Reservoir(gas; temperature=vapor_temperature, pressure=one_atm,
                      mole_fractions=Dict(String(vapor_species) => 1.0))
    flow = MassFlowController(vapor_node, cylinder;
        mdot=t -> droplet_evaporation(parcel, t).vapor_mass_rate)
    heat = HeatTransferWall(cylinder, vapor_node; area=1.0,
        heat_flux=t -> droplet_evaporation(parcel, t).latent_power)
    return (nodes=NamedTuple{(vapor_node,)}((vapor,)), flows=(flow,), walls=(heat,))
end

export EvaporatingDropletParcel, droplet_evaporation, droplet_evaporation_feed

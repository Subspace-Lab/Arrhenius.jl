"""
    PartiallyStirredReactor(gas; temperature, pressure=one_atm, mass,
                           residence_time, mixing_time=Inf,
                           inlet_mass_fractions, inlet_weights=nothing)

An isothermal, constant-pressure ideal-gas ensemble of equal-mass particles.
The nominal mass flow is `mass/residence_time` in kg/s. Replacement has
independent exponential waiting times per particle with mean `residence_time`.
`mixing_time` is the mean interval between molecular mixing encounters for
one particle. The two event processes are independent. Use `Inf` to disable
either process.

Provide one inlet as a vector or species dictionary, or multiple inlets as
the columns of a species-by-inlet matrix. `inlet_weights` are relative
mass-flow shares and default to equal shares. Temperature is in K, pressure
in Pa, mass in kg and times in seconds. Volume can change with composition.
"""
struct PartiallyStirredReactor{R<:IdealGasReactor}
    parcel::R
    mass::Float64
    residence_time::Float64
    mixing_time::Float64
    inlet_mass_fractions::Matrix{Float64}
    inlet_cumulative_weights::Vector{Float64}
end

function PartiallyStirredReactor(gas::Solution; temperature, pressure=one_atm,
                                mass, residence_time, mixing_time=Inf,
                                inlet_mass_fractions, inlet_weights=nothing)
    mass, residence_time, mixing_time = Float64.((mass, residence_time, mixing_time))
    isfinite(mass) && mass > 0 || throw(ArgumentError("positive finite reactor mass required"))
    residence_time > 0 || throw(ArgumentError("positive residence time required"))
    mixing_time > 0 || throw(ArgumentError("positive mixing time required"))
    inlets = _pasr_compositions(gas, inlet_mass_fractions)
    count = size(inlets, 2)
    weights = isnothing(inlet_weights) ? ones(count) : Float64.(collect(inlet_weights))
    length(weights) == count || throw(DimensionMismatch("one weight per inlet required"))
    total_weight = sum(weights)
    all(x -> isfinite(x) && x >= 0, weights) && isfinite(total_weight) && total_weight > 0 ||
        throw(ArgumentError("finite nonnegative inlet weights with a positive total required"))
    weights ./= total_weight
    cumulative_weights = cumsum(weights)
    # Use the exact endpoint for draws arbitrarily close to one.
    cumulative_weights .= min.(cumulative_weights, 1.0)
    cumulative_weights[findlast(>(0), weights):end] .= 1.0
    parcel = IdealGasReactor(gas; temperature, pressure, mass_fractions=inlets*weights,
                             constraint=:constant_pressure, energy=:isothermal)
    return PartiallyStirredReactor(parcel, mass, residence_time, mixing_time, inlets,
                                 cumulative_weights)
end

function _pasr_compositions(gas, composition)
    if composition isa AbstractMatrix
        size(composition, 2) > 0 || throw(ArgumentError("at least one composition column required"))
        result = Matrix{Float64}(undef, gas.n_species, size(composition, 2))
        for (i, column) in enumerate(eachcol(composition))
            result[:, i] .= _reactor_composition(gas, column, Float64)
        end
        return result
    end
    return reshape(_reactor_composition(gas, composition, Float64), :, 1)
end

function _pasr_advance_particle!(Y, last, particle, time, reactor, dynamics, integrator, options)
    duration = time - last[particle]
    if dynamics !== nothing && duration > 0
        state = vcat(view(Y, :, particle), reactor.parcel.temperature)
        solution = integrator((; dynamics..., u0=state, tspan=(0.0, duration)); options...)
        !isempty(solution.t) && solution.t[end] == duration && !isempty(solution.u) ||
            throw(ArgumentError("parcel integrator must return the endpoint in solution.t and solution.u"))
        endpoint = solution.u[end]
        length(endpoint) == length(state) || throw(DimensionMismatch("wrong parcel state length"))
        all(isfinite, endpoint) || throw(DomainError(endpoint, "finite parcel state required"))
        Y[:, particle] .= view(endpoint, 1:size(Y, 1))
    end
    last[particle] = time
    return nothing
end

"""
    solve_pasr(reactor, tspan; particles, rng, initial_mass_fractions=nothing,
               integrator=nothing, chemistry=true, kwargs...)

Simulate the independent renewal and mixing events on `tspan`. A renewal chooses
a particle uniformly, records its outlet mass and age, then replaces it with an
inlet composition drawn by mass-flow share. A mixing event selects two distinct
particles uniformly. Each particle moves the same uniform random fraction of
the way towards their pair mean, conserving every species across the pair.

Initial compositions default to the mass-weighted inlet mixture. Supply a
single composition or a species-by-particle matrix to override it. Initial
particle ages are zero. When chemistry is active, the caller's integrator
receives a native reactor problem for each particle's elapsed interval and
must save its endpoint in `solution.t` and `solution.u`. Extra keywords go to
that integrator. Set `chemistry=false` to run without one.

The result contains the final particle mass fractions and ages, species and
mean composition, event counts, mean outlet age (`NaN` for no renewals),
cumulative inlet and outlet species masses in kg, net species mass changes
from chemistry, and residual mass and element balances in kg and kmol.
The chemistry integrator's state is used without projection.
"""
function solve_pasr(reactor::PartiallyStirredReactor, tspan;
                    particles::Integer, rng::AbstractRNG, initial_mass_fractions=nothing,
                    integrator=nothing, chemistry::Bool=true, kwargs...)
    length(tspan) == 2 || throw(ArgumentError("tspan must contain start and end times"))
    start, stop = Float64.(tspan)
    duration = stop - start
    isfinite(start) && isfinite(duration) && duration > 0 ||
        throw(ArgumentError("finite increasing tspan required"))
    particles > 0 || throw(ArgumentError("at least one particle required"))
    isfinite(reactor.mixing_time) && particles == 1 &&
        throw(ArgumentError("pair mixing requires at least two particles"))

    gas = reactor.parcel.gas
    initial = isnothing(initial_mass_fractions) ? reactor.parcel.mass_fractions : initial_mass_fractions
    Y = _pasr_compositions(gas, initial)
    if initial isa AbstractMatrix
        size(Y, 2) == particles || throw(DimensionMismatch("one composition column per particle required"))
    else
        Y = repeat(Y; outer=(1, particles))
    end
    chemistry_active = chemistry && gas.n_reactions > 0
    chemistry_active && isnothing(integrator) &&
        throw(ArgumentError("an endpoint-saving integrator is required for parcel chemistry"))
    dynamics = chemistry_active ? reactor_problem(reactor.parcel, (0.0, duration)) : nothing

    renewal_rate = particles / reactor.residence_time
    mixing_rate = particles / reactor.mixing_time / 2
    event_rate = renewal_rate + mixing_rate
    isfinite(event_rate) || throw(ArgumentError("total particle event rate must be finite"))
    parcel_mass = reactor.mass / particles
    parcel_mass > 0 || throw(ArgumentError("particle mass is below floating-point resolution"))
    initial_species_mass = parcel_mass .* vec(sum(Y; dims=2))
    inlet_species_mass = zeros(gas.n_species)
    outlet_species_mass = zeros(gas.n_species)
    inlet_events = zeros(Int, size(reactor.inlet_mass_fractions, 2))
    last_chemistry_time = zeros(particles)
    birth_time = zeros(particles)
    options = (; kwargs...)
    mixing_events = 0
    total_outlet_age = 0.0
    time = 0.0
    while event_rate > 0
        next_time = time + randexp(rng) / event_rate
        next_time > duration && break
        next_time > time || throw(ArgumentError("events are closer together than floating-point time resolution"))
        time = next_time
        first_particle = rand(rng, 1:particles)
        _pasr_advance_particle!(Y, last_chemistry_time, first_particle, time, reactor,
                                dynamics, integrator, options)
        if rand(rng) < renewal_rate / event_rate
            inlet = searchsortedlast(reactor.inlet_cumulative_weights, rand(rng)) + 1
            entering = view(reactor.inlet_mass_fractions, :, inlet)
            leaving = view(Y, :, first_particle)
            inlet_events[inlet] += 1
            inlet_species_mass .+= parcel_mass .* entering
            outlet_species_mass .+= parcel_mass .* leaving
            leaving .= entering
            total_outlet_age += time - birth_time[first_particle]
            birth_time[first_particle] = time
        else
            second_particle = rand(rng, 1:(particles - 1))
            second_particle >= first_particle && (second_particle += 1)
            _pasr_advance_particle!(Y, last_chemistry_time, second_particle, time, reactor,
                                    dynamics, integrator, options)
            fraction = rand(rng) / 2
            for k in axes(Y, 1)
                transfer = fraction * (Y[k, second_particle] - Y[k, first_particle])
                Y[k, first_particle] += transfer
                Y[k, second_particle] -= transfer
            end
            mixing_events += 1
        end
    end
    for particle in 1:particles
        _pasr_advance_particle!(Y, last_chemistry_time, particle, duration, reactor,
                                dynamics, integrator, options)
    end

    final_species_mass = parcel_mass .* vec(sum(Y; dims=2))
    chemistry_species_mass = final_species_mass .- initial_species_mass .- inlet_species_mass .+
                             outlet_species_mass
    renewals = sum(inlet_events)
    return (; time=stop, species_names=copy(gas.species_names), particle_mass_fractions=Y,
             particle_ages=duration .- birth_time,
             mean_mass_fractions=final_species_mass ./ reactor.mass, particle_mass=parcel_mass,
             inlet_species_mass, outlet_species_mass, chemistry_species_mass,
             mass_residual=sum(chemistry_species_mass),
             element_residual=gas.ele_matrix * (chemistry_species_mass ./ gas.MW),
             renewals, mixing_events, inlet_events,
             mean_outlet_age=renewals > 0 ? total_outlet_age / renewals : NaN)
end

export PartiallyStirredReactor, solve_pasr

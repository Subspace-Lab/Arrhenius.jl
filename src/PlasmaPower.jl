function _plasma_power_operating_point(m,p,power_density,bracket,options,
                                       power_rtol,power_atol,max_bisections)
    m.thermal === nothing &&
        throw(ArgumentError("absorbed power requires a Boltzmann plasma mechanism"))
    q = Float64(power_density)
    isfinite(q) && q >= 0 || throw(ArgumentError("power density must be finite and nonnegative"))
    lo,hi = Float64.(bracket)
    zero_bracket = q == 0 && lo == 0 && hi == 0
    isfinite(hi) && (0 <= lo < hi || zero_bracket) ||
        throw(ArgumentError("reduced field bracket must be finite, increasing, and nonnegative"))
    isfinite(power_rtol) && 0 < power_rtol < 1 ||
        throw(ArgumentError("power_rtol must be between zero and one"))
    isfinite(power_atol) && power_atol >= 0 ||
        throw(ArgumentError("power_atol must be finite and nonnegative"))
    max_bisections > 0 || throw(ArgumentError("max_bisections must be positive"))
    threshold = options.low_field_threshold
    isfinite(threshold) && threshold >= 0 ||
        throw(ArgumentError("low_field_threshold must be finite and nonnegative"))

    N = p.rho * sum(p.Y ./ m.MW) * _EEDF_AVOGADRO_KMOL
    isfinite(N) && N > 0 || throw(DomainError(N,"positive finite number density required"))
    Xe = p.X[m.electron_index]
    isfinite(Xe) && Xe >= 0 ||
        throw(DomainError(Xe,"nonnegative finite electron mole fraction required"))
    q > 0 && Xe == 0 &&
        throw(DomainError(q,"positive power requires a positive electron density"))
    q == 0 && lo != 0 &&
        throw(DomainError(q,"zero power requires zero in the reduced field bracket"))

    fallback_branch = lo <= threshold
    fallback_branch == (hi <= threshold) ||
        throw(ArgumentError("reduced field bracket crosses the EEDF fallback threshold"))

    # Round an endpoint inward if converting to the stored absolute field
    # would otherwise place it on the other side of the EEDF threshold.
    elec_lo,elec_hi = lo*N,hi*N
    isfinite(elec_hi) ||
        throw(ArgumentError("reduced field bracket has a nonfinite absolute field"))
    if fallback_branch && elec_hi/N > threshold
        elec_hi = prevfloat(elec_hi)
    elseif !fallback_branch && elec_lo/N <= threshold
        elec_lo = nextfloat(elec_lo)
    end
    (elec_lo < elec_hi || zero_bracket) ||
        throw(ArgumentError("reduced field bracket has no finite absolute field interval"))
    (elec_lo/N <= threshold) == (elec_hi/N <= threshold) == fallback_branch ||
        throw(ArgumentError("reduced field bracket has no representable interval on its branch"))

    model = m.thermal.eedf_model
    input = _accepted_eedf_state(model; T=p.T, P=p.P,
        mole_fractions=Dict(zip(m.species_names,p.X)),
        molecular_weights=Dict(zip(m.species_names,m.MW)),
        reduced_field=elec_lo/N, number_density=N)
    function evaluate(E)
        state = EEDFState(input.T,input.P,input.mole_fractions,input.molecular_weights,
            E/N,input.frequency,N)
        result = _solve_accepted_eedf(model,state;options)
        result.converged || throw(ErrorException("Boltzmann EEDF did not converge"))
        mu = result.mobility
        isfinite(mu) && mu > 0 || throw(DomainError(mu,"positive finite electron mobility required"))
        power = _plasma_joule_density(N,Xe,mu,E)
        isfinite(power) || throw(DomainError(power,"nonfinite Joule power density"))
        return (electric_field=E,eedf=result,power=power)
    end
    tolerance = power_atol + power_rtol*q
    isfinite(tolerance) || throw(ArgumentError("power residual tolerance must be finite"))
    left = evaluate(elec_lo)
    abs(left.power-q) <= tolerance && return left
    right = evaluate(elec_hi)
    abs(right.power-q) <= tolerance && return right
    below = left.power < q
    below != (right.power < q) ||
        throw(DomainError(q,"target power is not bracketed by the endpoint powers"))
    for _ in 1:max_bisections
        E = elec_lo + (elec_hi-elec_lo)/2
        elec_lo < E < elec_hi || break
        candidate = evaluate(E)
        abs(candidate.power-q) <= tolerance && return candidate
        if (candidate.power < q) == below
            elec_lo = E
        else
            elec_hi = E
        end
    end
    throw(ErrorException("reduced field inversion did not meet the power residual tolerance"))
end

"""
    set_absorbed_power_density!(state, power_density; bracket, options=TwoTermOptions(),
                                power_rtol=options.rtol, power_atol=0.0, max_bisections=64)
    set_absorbed_power_density!(rhs::PlasmaEnergyRHS, u, power_density; bracket, kwargs...)

Set the field and electron distribution so that electron Joule power density
matches `power_density` in W/m³ at the supplied gas state. For a prepared
reactor RHS, `u` is its accepted state; the existing heat source then equals
the matched density times the current reactor volume.

Supply a reduced-field bracket in V·m² wholly within the Maxwellian fallback
or the Boltzmann branch selected by `options.low_field_threshold`. A bracket
selects an operating point and may have more than one root. The zero-power
target selects zero field and also allows the bracket `(0, 0)`. Each trial
solves the existing EEDF from its default initial condition. Bisection and
endpoint acceptance compare the computed power residual with
`power_atol + power_rtol*power_density`, subject to floating-point roundoff.
An invalid bracket, a target outside the endpoint powers and tolerance, or a
failed solve leaves the supplied state or RHS unchanged.

Gas state and stored electron temperature are held fixed for the inversion.
Between explicit calls the field and mobility are frozen; the reactor's
power density can change as its electron density evolves.
"""
function set_absorbed_power_density!(s::PlasmaState,power_density;
        bracket::Tuple{Real,Real}, options=TwoTermOptions(),
        power_rtol=options.rtol,power_atol=0.0,max_bisections::Integer=64)
    point = _plasma_power_operating_point(s.mechanism,plasma_properties(s),
        power_density,bracket,options,power_rtol,power_atol,max_bisections)
    s.eedf = point.eedf
    s.electric_field = point.electric_field
    return s
end

function set_absorbed_power_density!(rhs::PlasmaEnergyRHS,u,power_density;
        bracket::Tuple{Real,Real}, options=TwoTermOptions(),
        power_rtol=options.rtol,power_atol=0.0,max_bisections::Integer=64)
    r = rhs.reactor
    trial = _PlasmaThermoRateWorkspace(r.mechanism,Float64)
    T,rho,_,Y = _plasma_energy_state!(trial,r,u,rhs.last_temperature)
    gas = (T=T,P=r.pressure,rho=rho,X=trial.X,Y=Y)
    point = _plasma_power_operating_point(r.mechanism,gas,power_density,
        bracket,options,power_rtol,power_atol,max_bisections)
    _plasma_collision_rates!(trial.collision_rates,trial.collision_integrand,
        r.mechanism,point.eedf)
    all(isfinite,trial.collision_rates) ||
        throw(DomainError(trial.collision_rates,"nonfinite collision rates at power target"))

    copyto!(rhs.workspace.collision_rates,trial.collision_rates)
    rhs.eedf = point.eedf
    rhs.mobility = point.eedf.mobility
    rhs.electric_field = point.electric_field
    rhs.last_temperature = T
    return rhs
end

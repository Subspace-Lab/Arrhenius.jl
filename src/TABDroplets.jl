export TABDroplet, tab_deformation, tab_breakup_time

"""
    TABDroplet(; diameter, liquid_density, gas_density, surface_tension,
                liquid_viscosity, slip_speed)

Taylor analogy breakup (TAB) oscillator for one initially spherical drop at
rest in its deformation coordinate. At time zero the drop sees a step to a
prescribed constant gas–liquid slip speed. Diameter (m), liquid and gas
densities (kg/m³), surface tension (N/m), liquid viscosity (Pa·s), and slip
speed (m/s) remain fixed. Viscosity and slip speed may be zero.

The resulting `weber_number` uses diameter, `natural_frequency` is in s⁻¹,
and `damping_ratio` is dimensionless. See O'Rourke and Amsden,
[SAE 872089](https://doi.org/10.4271/872089), equations (2)–(10).
"""
struct TABDroplet
    weber_number::Float64
    natural_frequency::Float64
    damping_ratio::Float64

    function TABDroplet(; diameter::Real, liquid_density::Real, gas_density::Real,
                       surface_tension::Real, liquid_viscosity::Real, slip_speed::Real)
        d, ρl, ρg, σ, μ, speed = Float64.((diameter, liquid_density, gas_density,
                                          surface_tension, liquid_viscosity, slip_speed))
        for (name, value) in ((:diameter, d), (:liquid_density, ρl), (:gas_density, ρg),
                              (:surface_tension, σ))
            isfinite(value) && value > 0 || throw(ArgumentError("$name must be finite and positive"))
        end
        for (name, value) in ((:liquid_viscosity, μ), (:slip_speed, speed))
            isfinite(value) && value >= 0 || throw(ArgumentError("$name must be finite and nonnegative"))
        end

        radius = d / 2
        weber = ((ρg * d / σ) * speed) * speed
        frequency = sqrt((8 * (σ / ρl) / radius) / radius) / sqrt(radius)
        damping = (((2.5 * (μ / ρl)) / radius) / radius) / frequency
        isfinite(weber) && isfinite(frequency) && frequency > 0 && isfinite(2 * damping) ||
            throw(ArgumentError("TAB coefficients must be representable as Float64"))
        return new(weber, frequency, damping)
    end
end

# Response to unit forcing and its derivative in nondimensional time τ = ω₀t.
# Carry the complement separately to resolve late crossings near steady state.
function _tab_step(τ, ζ)
    if τ < 1e-3 / (1 + ζ)
        # Taylor expansion of S″ + 2ζS′ + S = 1 about the zero initial state.
        # Group 2ζτ and τ² to avoid subtracting first-order terms for small τ.
        α, τ² = 2ζ * τ, τ^2
        c₄ = α^2 - τ²
        c₅ = 2α * τ² - α^3
        c₆ = α^4 - 3α^2 * τ² + τ²^2
        step = τ² * (0.5 - α / 6 + c₄ / 24 + c₅ / 120 + c₆ / 720)
        rate = τ * (1 - α / 2 + c₄ / 6 + c₅ / 24 + c₆ / 120)
        return step, rate, 1 - step
    end
    if ζ < 1
        decay = exp(-ζ * τ)
        iszero(decay) && return 1.0, 0.0, 0.0
        β = sqrt((1 - ζ) * (1 + ζ))
        phase = β * τ
        sin_term = sin(phase) / β
        remaining = decay * (cos(phase) + ζ * sin_term)
        step = -expm1(-ζ * τ) + decay * (2 * sin(phase / 2)^2 - ζ * sin_term)
        return step, decay * sin_term, remaining
    end

    half_gap = sqrt(ζ - 1) * sqrt(ζ + 1)
    slow = inv(ζ + half_gap)
    decay = exp(-slow * τ)
    iszero(decay) && return 1.0, 0.0, 0.0
    gap = 2half_gap
    kernel = iszero(gap) ? τ : -expm1(-gap * τ) / gap
    return -expm1(-slow * τ) - decay * (slow * kernel),
           decay * kernel, decay * (1 + slow * kernel)
end

"""
    tab_deformation(drop::TABDroplet, time::Real)

Return `(deformation, deformation_rate)` at elapsed `time` (s) after the slip
step. Deformation is the equatorial displacement divided by half the radius.
Its rate is in s⁻¹. The response describes the intact droplet and can be
continued mathematically beyond breakup onset.
"""
function tab_deformation(drop::TABDroplet, time::Real)
    t = Float64(time)
    isfinite(t) && t >= 0 || throw(ArgumentError("time must be finite and nonnegative"))
    τ = t * drop.natural_frequency
    isfinite(τ) || throw(ArgumentError("nondimensional time must be finite"))
    step, rate = _tab_step(τ, drop.damping_ratio)
    forcing = drop.weber_number / 24
    return (deformation=forcing * step,
            deformation_rate=(forcing * rate) * drop.natural_frequency)
end

function _tab_elapsed_time(drop, τ)
    onset = τ / drop.natural_frequency
    isfinite(onset) && onset > 0 || throw(OverflowError("TAB onset is outside the elapsed time range"))
    return onset
end

"""
    tab_breakup_time(drop::TABDroplet)

Return the first time (s) at which deformation reaches one on its way above
one. Return `nothing` when there is no upward crossing, including tangency or
asymptotic approach. The result marks onset for an existing drop under
prescribed slip. Fragmentation and parcel transport are separate models.
"""
function tab_breakup_time(drop::TABDroplet)
    ζ = drop.damping_ratio
    weber = drop.weber_number
    if ζ < 1
        β = sqrt((1 - ζ) * (1 + ζ))
        peak = π / β
        # With a unit steady deformation the crossing is the first zero of
        # the oscillating tail, even when its amplitude is below roundoff.
        weber == 24 && return _tab_elapsed_time(drop, (π - atan(β, ζ)) / β)
        weber * exp(-ζ * peak) > 24 - weber || return nothing
    else
        peak = Inf
        weber > 24 || return nothing
    end

    forcing = weber / 24
    relative_offset = (weber - 24) / weber
    function at_or_above_onset(τ)
        step, _, remaining = _tab_step(τ, ζ)
        return forcing < 2 ? relative_offset >= remaining : forcing * step >= 1
    end

    # The first rising interval ends at the first peak when underdamped.
    # For a monotone response, grow the finite bracket until it crosses one.
    lower, upper = 0.0, 1.0
    while upper < peak && !at_or_above_onset(upper)
        lower = upper
        upper = min(2upper, peak)
    end
    isfinite(upper) || throw(OverflowError("TAB onset exceeds the nondimensional time range"))
    while true
        middle = lower + (upper - lower) / 2
        if !(lower < middle < upper)
            return _tab_elapsed_time(drop, upper)
        end
        if at_or_above_onset(middle)
            upper = middle
        else
            lower = middle
        end
    end
end

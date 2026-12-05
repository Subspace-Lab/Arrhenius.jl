export lambertian_wafer_deposition

"""
    lambertian_wafer_deposition(radii; gap, wafer_radius, emission_rate,
                                sticking, molar_volume, duration)

Compute the deposited film from a small planar evaporation source facing a
parallel, centered circular wafer. The source emits `emission_rate` (mol/s)
into its forward hemisphere with a Lambertian angular distribution. Supply the
source-to-wafer `gap`, `wafer_radius`, and the sample `radii` in meters. The
constant `sticking` probability lies in [0, 1], `molar_volume` is the film's
solid molar volume (m³/mol), and `duration` is in seconds.

The returned vectors `incident_flux` and `deposition_flux` are in mol/(m² s),
with corresponding `growth_rate` (m/s) and film thickness added during the
exposure, `thickness` (m). The whole-wafer rates
`intercepted_rate`, `deposited_rate`, `unretained_rate`, and
`off_wafer_rate` are in mol/s. The emitted rate is partitioned into deposited,
unretained, and off-wafer portions independently of the sample locations.

The source aperture is treated as infinitesimal. Transport is ballistic and
unobstructed, and vapor that fails to stick is counted on first encounter only.
The model uses a single film species and fixed geometry.

# Example

```julia
using Arrhenius

film = lambertian_wafer_deposition([0.0, 0.04, 0.08];
    gap=0.08, wafer_radius=0.08, emission_rate=5e-6,
    sticking=0.72, molar_volume=1.1e-5, duration=50.0)

film.thickness .* 1e9  # approximately [98.48, 63.03, 24.62] nm
film.deposited_rate   # approximately 1.8e-6 mol/s
```

See J. M. González-Leal, [Optics Express 15, 5451–5459 (2007)](https://doi.org/10.1364/OE.15.005451),
equations (1)–(4).
"""
function lambertian_wafer_deposition(radii::AbstractVector{<:Real}; gap::Real,
        wafer_radius::Real, emission_rate::Real, sticking::Real,
        molar_volume::Real, duration::Real)
    isfinite(gap) && gap > 0 || throw(ArgumentError("gap must be finite and positive"))
    isfinite(wafer_radius) && wafer_radius > 0 ||
        throw(ArgumentError("wafer radius must be finite and positive"))
    isfinite(emission_rate) && emission_rate >= 0 ||
        throw(ArgumentError("emission rate must be finite and nonnegative"))
    0 <= sticking <= 1 || throw(ArgumentError("sticking probability must lie in [0, 1]"))
    isfinite(molar_volume) && molar_volume > 0 ||
        throw(ArgumentError("film molar volume must be finite and positive"))
    isfinite(duration) && duration >= 0 ||
        throw(ArgumentError("duration must be finite and nonnegative"))
    all(radius -> 0 <= radius <= wafer_radius, radii) ||
        throw(ArgumentError("sample radii must lie within the wafer"))

    incident_flux = map(radii) do radius
        distance = hypot(gap, radius)
        projected_cosine = gap / distance
        (emission_rate / π) * projected_cosine^2 / distance / distance
    end
    deposition_flux = sticking .* incident_flux
    growth_rate = molar_volume .* deposition_flux
    thickness = duration .* growth_rate

    edge_distance = hypot(gap, wafer_radius)
    intercepted_rate = emission_rate * (wafer_radius / edge_distance)^2
    off_wafer_rate = emission_rate * (gap / edge_distance)^2
    deposited_rate = sticking * intercepted_rate
    unretained_rate = (1 - sticking) * intercepted_rate
    return (; incident_flux, deposition_flux, growth_rate, thickness,
        intercepted_rate, deposited_rate, unretained_rate, off_wafer_rate)
end

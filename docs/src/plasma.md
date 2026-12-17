# Plasma API

`Arrhenius.Plasma` provides an electron energy distribution (EEDF) model and
solver, plasma states and reactors, and access to the shared
[axisymmetric finite-volume solver](@ref axisymmetric-transport).

## Axisymmetric ion transport

Run the example from the repository root with the package environment. It
needs no mechanism files or external data.

~~~sh
julia --project=. example/transport/axisymmetric_ions.jl
~~~

The example prints the outward ion flux over a 150 mm radius wafer. It checks
that production balances bulk loss, wafer collection, and losses on the
remaining walls. The example prescribes the source and drift and uses a Robin
boundary with different collection speeds on the wafer and surrounding ring.
Predicting an inductively coupled plasma discharge would also require a model
for power deposition, ionization, and the sheath.

To try another source, pass a function of radius and height in meters that
returns the ion production rate in m⁻³ s⁻¹.

~~~julia
include("example/transport/axisymmetric_ions.jl")
result = wafer_ion_profile((r, z) -> 1e19 * exp(-(r / 0.10)^2))
result.wafer_loss / result.generated  # fraction collected by the wafer
~~~

The density in `result.density` is in m⁻³. Each entry in `result.wafer_flux`
is the outward flux in m⁻² s⁻¹ at the corresponding radius in `result.wafer_r`.
The wafer lies on the bottom face, so the example negates the axial flux
before multiplying by each ring's area to obtain ions per second.

## Plasma API reference

```@autodocs
Modules = [Arrhenius.Plasma]
```

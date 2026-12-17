# API

The API reference is generated from exported Arrhenius.jl docstrings. It includes constructors, solver functions, thermodynamic and transport methods, and diagnostics.

~~~@autodocs
Modules = [Arrhenius]
Private = false
Order = [:constant, :type, :function]
~~~

For usage paths, see [reactors](reactors.md), [flames](flames.md), and the [examples index](examples.md).

## [Axisymmetric finite-volume transport](@id axisymmetric-transport)

`Arrhenius.FiniteVolumes` solves steady transport of a scalar `u` with a
prescribed source `S` and first-order loss rate `k`. The same functions are
available through `Arrhenius` and `Arrhenius.Plasma`. The
[Axisymmetric transport examples](@ref) cover ion collection and hydrogen–air mixing.

~~~math
\frac{1}{r}\frac{\partial(r J_r)}{\partial r}
+\frac{\partial J_z}{\partial z}+ku=S,
\qquad \mathbf{J}=\mathbf{v}u-D\nabla u .
~~~

`g = AxisymmetricGrid(r_faces, z_faces)` takes increasing face coordinates in
meters, starting at zero in radius. Spacing may vary. A cell field has size
`(nz, nr)` with entry `[i, j]` at `(g.z[i], g.r[j])`. Each axial face has area
``\pi(r_+^2-r_-^2)`` for bounding radii ``r_-,r_+``. Multiply by ``\Delta z``
for the cell volume. Radial faces have area ``2\pi r_f\Delta z``, zero on the axis.

`op = transport_operator(g; diffusion=D, loss=k)` accepts scalars or cell
fields for diffusivity `D` (m²/s) and loss rate `k` (s⁻¹). Diffusivity must
be positive. Supply `radial_velocity` and `axial_velocity` (m/s) as scalars
or face arrays.

[JFVTool.jl v1](https://github.com/FiniteVolumeTransportPhenomena/JFVTool.jl)
provides the cylindrical mesh, cell volumes, and distance-weighted harmonic
diffusivity at interior faces. The transport operator shares its Scharfetter–Gummel
coefficients with the Arrhenius two-term electron energy solver. The axisymmetric
code computes face areas, applies the wall laws below, and assembles a sparse
system with equal and opposite contributions from each interior face.

At `bottom`, `top`, and `outer`, the boundary condition sets the total outward
flux independently of the interior drift. Supply scalars or one value per
face along that boundary.

- `FluxBoundary(q)` prescribes outward flux `q`, zero by default.
- `ValueBoundary(b)` fixes the face value at `b` across half a cell.
- `RobinBoundary(a, b)` sets ``J_{\rm out}=a(u_{\rm wall}-b)`` with speed
  ``a`` (m/s) and default reference ``b=0``. For center-to-wall distance
  ``\delta``, the half-cell diffusion resistance gives
  ``J_{\rm out}=a(u_{\rm cell}-b)/(1+a\delta/D)``.

`u = solve_transport(op, S)` accepts a scalar or cell field in units of `u`
per second. Reuse `op` when only the source changes. A lossless problem with
only prescribed fluxes has no unique solution. `flux = transport_fluxes(op, u)`
returns flux per unit area toward increasing coordinates. The radial and
axial arrays have sizes `(nz, nr + 1)` and `(nz + 1, nr)`. Multiply each by
`g.radial_areas` or `g.axial_areas` once to get rates over the full revolution.

For related discretizations, see [FiPy's cylindrical mesh](https://github.com/usnistgov/fipy/blob/5a5ac4b187c06173235ab15ead3c9440d6f20ee2/fipy/meshes/cylindricalUniformGrid2D.py#L30-L58),
which uses per-radian measures, and the [VoronoiFVM.jl axisymmetric transport example](https://github.com/WIAS-PDELib/VoronoiFVM.jl/blob/0e89c506fe5e16a9313599b26735a85ffc9e140e/examples/Example205_StagnationPoint.jl#L48-L99).

~~~@autodocs
Modules = [Arrhenius.FiniteVolumes]
Private = false
Order = [:type, :function]
~~~

## Plasma module

Plasma functionality is organized under `Arrhenius.Plasma`. The EEDF solver,
plasma mechanism and state readers, plasma rate and thermochemistry functions,
and plasma reactor types are available there. Existing top-level names remain
available for compatibility, for example `Arrhenius.solve_eedf` and
`Arrhenius.Plasma.solve_eedf` refer to the same function. Plasma composes the
core ideal-gas thermochemistry, kinetics and reactor APIs. Surface kinetics and
coverage thermochemistry are available through `Arrhenius.Plasma` as well as
`Arrhenius`; their implementations remain owned by the core module.

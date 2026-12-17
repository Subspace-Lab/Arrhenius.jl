module FiniteVolumes

import JFVTool
using SparseArrays: SparseMatrixCSC, sparse!

export AxisymmetricGrid, FluxBoundary, ValueBoundary, RobinBoundary
export transport_operator, solve_transport, transport_fluxes

# _sg_coefficients is shared with the two-term EEDF solver. This function
# was translated from Cantera's EEDFTwoTermApproximation in PlasmaEEDF.jl.
#
# Copyright (c) 2001-2009, California Institute of Technology
# All rights reserved.
#
# Copyright (c) 2009 Sandia Corporation. Under the terms of
# Contract AC04-94AL85000 with Sandia Corporation, the U.S. Government
# retains certain rights in this software.
#
# Copyright (c) 2011-2026, Cantera Developers
# All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#
# - Redistributions of source code must retain the above copyright notice,
#   this list of conditions and the following disclaimer.
#
# - Redistributions in binary form must reproduce the above copyright notice,
#   this list of conditions and the following disclaimer in the documentation
#   and/or other materials provided with the distribution.
#
# - Neither the name of the California Institute of Technology, Sandia
#   Corporation nor the names of other contributors may be used to endorse or
#   promote products derived from this software without specific prior written
#   permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
# ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE
# LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
# CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
# SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
# INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
# CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
# ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
# POSSIBILITY OF SUCH DAMAGE.

function _sg_coefficients(W::Float64, D::Float64, h::Float64)
    z = W*h/D
    isfinite(z) || throw(ErrorException("non-finite Scharfetter-Gummel Peclet number"))
    if abs(z) < 1e-7
        common = D/h
        z2 = z*z
        return common*(1 + z/2 + z2/12), -common*(1 - z/2 + z2/12)
    end
    a0 = W / (-expm1(-z))
    a1 = W / (-expm1(z))
    return a0, a1
end

function _faces(x, name)
    x isa AbstractVector{<:Real} && length(x) >= 2 ||
        throw(ArgumentError("$name must be a vector of at least two real coordinates"))
    faces = Vector{Float64}(x)
    all(isfinite, faces) && all(>(0), diff(faces)) ||
        throw(ArgumentError("$name must be finite and strictly increasing"))
    return faces
end

"""
    AxisymmetricGrid(r_faces, z_faces)

Cell-centered grid of a full cylinder backed by JFVTool. Face coordinates
must increase strictly, with the first radius at zero. The vectors `r` and `z`
contain cell midpoints.
For `nr` radial and `nz` axial intervals, `volumes` has size `(nz, nr)`,
`radial_areas` has size `(nz, nr+1)`, and `axial_areas` has size `(nz+1, nr)`.
All geometric measures include the full azimuthal integral.
"""
struct AxisymmetricGrid
    mesh::JFVTool.MeshStructure{JFVTool.Cylindrical2D,Float64}
    r_faces::Vector{Float64}
    z_faces::Vector{Float64}
    r::Vector{Float64}
    z::Vector{Float64}
    volumes::Matrix{Float64}
    radial_areas::Matrix{Float64}
    axial_areas::Matrix{Float64}

    function AxisymmetricGrid(r_faces, z_faces)
        rf, zf = _faces(r_faces, "r_faces"), _faces(z_faces, "z_faces")
        iszero(first(rf)) || throw(ArgumentError("r_faces must start at the axis r = 0"))
        # JFVTool stores (r, z) and includes one ghost layer on each side.
        mesh = JFVTool.createMeshCylindrical2D(rf, zf)
        r, z = mesh.cellcenters.x, mesh.cellcenters.y
        # At a large axial offset, adding the two faces can overflow.
        for i in eachindex(z)
            isfinite(z[i]) || (z[i] = zf[i] / 2 + zf[i+1] / 2)
        end
        volumes = permutedims(JFVTool.internalCells(JFVTool.cellVolume(mesh)))
        rings = 2π .* r .* mesh.cellsize.x[2:end-1]
        radial = mesh.cellsize.y[2:end-1] .* transpose(2π .* rf)
        axial = repeat(transpose(rings), length(zf), 1)
        all(v -> isfinite(v) && v > 0, volumes) && all(isfinite, radial) &&
            all(isfinite, axial) || throw(ArgumentError("unrepresentable grid measures"))
        return new(mesh, rf, zf, r, z, volumes, radial, axial)
    end
end

"""
    FluxBoundary(outward)

Prescribe the total outward flux per unit area. A positive value removes
material. Supply a scalar or one value per boundary face.
"""
struct FluxBoundary{T}
    outward::T
end

"""
    ValueBoundary(value)

Prescribe the field at the wall. The outward flux is diffusive across the
adjacent half cell. Supply a scalar or one value per boundary face.
"""
struct ValueBoundary{T}
    value::T
end

"""
    RobinBoundary(rate, reference=0.0)

Impose outward flux `rate * (u_wall - reference)` in series with diffusion
through the adjacent half cell. Each argument may be a real or complex scalar
or a vector with one entry per boundary face.
"""
struct RobinBoundary{T,U}
    rate::T
    reference::U
end
RobinBoundary(rate) = RobinBoundary(rate, 0.0)

function _field(x, dims, name; real_only=false)
    if !(x isa Number)
        x isa AbstractArray && size(x) == dims ||
            throw(DimensionMismatch("$name must be a scalar or have size $dims"))
    end
    eltype(x) <: Number || throw(ArgumentError("$name must be numeric"))
    real_only && !(eltype(x) <: Real) && throw(ArgumentError("$name must be real"))
    T = eltype(x) <: Real ? Float64 : ComplexF64
    data = x isa Number ? fill(T(x), dims) : convert(Array{T}, x)
    all(isfinite, data) || throw(ArgumentError("$name must be finite"))
    return data
end

# Eliminate the wall value once. Outward flux = rate * u_cell - rhs.
function _wall(b::FluxBoundary, conductance)
    flux = _field(b.outward, size(conductance), "outward flux")
    return (rate=zero(flux), rhs=-flux)
end

function _wall(b::ValueBoundary, conductance)
    value = _field(b.value, size(conductance), "wall value")
    return (rate=conductance, rhs=conductance .* value)
end

# Form the ratio with magnitude at most one, even in the fixed-value limit.
_series_rate(k, g) = abs(k) <= g ? k / (1 + k / g) : g / (1 + g / k)

function _wall(b::RobinBoundary, conductance)
    k = _field(b.rate, size(conductance), "Robin rate")
    ref = _field(b.reference, size(conductance), "Robin reference")
    rate = _series_rate.(k, conductance)
    all(isfinite, rate) || throw(ArgumentError("singular Robin boundary condition"))
    return (rate=rate, rhs=rate .* ref)
end

# Coefficients of the two adjacent unknowns in the oriented flux per unit area.
struct _Face
    left::Float64
    right::Float64
    velocity::Float64
end

function _face(velocity, diffusivity, hleft, hright, dleft, dright)
    # JFVTool's harmonic mean multiplies the two diffusivities. If the
    # product overflows or loses precision, scale both half-cell resistances.
    h = hleft + hright
    product = dleft * dright
    if 0 < diffusivity < Inf && product >= floatmin(Float64) && 2h * product >= floatmin(Float64)
        conductance = diffusivity / h
    else
        d = min(dleft, dright)
        conductance = d / (hleft * (d / dleft) + hright * (d / dright))
    end
    pe = abs(velocity / conductance)
    if pe > log(floatmax(Float64))
        # expm1(pe) overflows before v * exp(-pe) underflows. At this
        # magnitude 1 - exp(-pe) rounds to 1; scale in two stages.
        decay = exp(-pe / 2)
        downwind = -velocity * decay * decay
        return velocity > 0 ? _Face(velocity, downwind, velocity) :
                              _Face(downwind, velocity, velocity)
    end
    left, right = _sg_coefficients(velocity, conductance, 1.0)
    return _Face(left, right, velocity)
end

function _flux(f::_Face, left, right)
    # The coefficients sum to v. Keep the smaller (downwind) coefficient
    # explicit so weak drift and exponentially small backflow both survive.
    v = f.velocity
    return v >= 0 ? v * left + f.right * (right - left) :
                    v * right + f.left * (left - right)
end

struct _TransportOperator{T,B}
    grid::AxisymmetricGrid
    matrix::SparseMatrixCSC{T,Int}
    rhs::Vector{T}
    radial::Matrix{_Face}
    axial::Matrix{_Face}
    walls::B
    anchored::Bool
end

"""
    transport_operator(g; diffusion, loss=0.0, radial_velocity=0.0, axial_velocity=0.0,
                       outer=FluxBoundary(0.0), bottom=FluxBoundary(0.0), top=FluxBoundary(0.0))

Assemble `div(v*u - D*grad(u)) + loss*u = source` on an [`AxisymmetricGrid`](@ref).
The sparse system is `op.matrix * vec(u) = op.rhs + vec(g.volumes .* source)`.

Positive real `diffusion` and possibly complex `loss` are scalars or cell
matrices. Real velocities are scalars or matrices matching the corresponding
face areas. Interior Scharfetter–Gummel fluxes use distance-weighted harmonic
diffusivity. The axis has zero flux. Each other boundary specifies the entire
flux, independently of velocity, via [`FluxBoundary`](@ref), [`ValueBoundary`](@ref)
or [`RobinBoundary`](@ref). Boundary vectors run along z on the outer wall and
along r on the two ends.
"""
function transport_operator(g::AxisymmetricGrid; diffusion, loss=0.0,
                            radial_velocity=0.0, axial_velocity=0.0,
                            outer=FluxBoundary(0.0), bottom=FluxBoundary(0.0),
                            top=FluxBoundary(0.0))
    D = _field(diffusion, size(g.volumes), "diffusion"; real_only=true)
    all(>(0), D) || throw(ArgumentError("diffusion must be positive"))
    k = _field(loss, size(g.volumes), "loss")
    vr = _field(radial_velocity, size(g.radial_areas), "radial_velocity"; real_only=true)
    vz = _field(axial_velocity, size(g.axial_areas), "axial_velocity"; real_only=true)
    hr = g.mesh.cellsize.x[2:end-1] ./ 2
    hz = g.mesh.cellsize.y[2:end-1] ./ 2
    # Only interior faces use the harmonic mean. Wall laws use the adjacent cell.
    diffusivity = JFVTool.createCellVariable(g.mesh, 0.0)
    diffusivity.value[2:end-1, 2:end-1] .= transpose(D)
    faces = JFVTool.harmonicMean(diffusivity)
    Dr, Dz = faces.xvalue::Matrix{Float64}, faces.yvalue::Matrix{Float64}
    walls = (outer=_wall(outer, D[:, end] ./ hr[end]),
             bottom=_wall(bottom, D[1, :] ./ hz[1]),
             top=_wall(top, D[end, :] ./ hz[end]))
    T = promote_type(eltype(k), map(w -> eltype(w.rhs), walls)...)
    anchored = !iszero(k) || any(w -> !iszero(w.rate), walls)

    nz, nr = size(D)
    n = length(D)
    cells = LinearIndices(D)
    radial = Matrix{_Face}(undef, nz, nr - 1)
    axial = Matrix{_Face}(undef, nz - 1, nr)
    # The first n triplets hold the diagonal. Each face adds two off-diagonals.
    # sparse! reuses these arrays for the final compressed matrix.
    rows = collect(1:n)
    cols = copy(rows)
    entries = vec(T.(k .* g.volumes))
    rhs = zeros(T, n)
    for a in (rows, cols, entries)
        sizehint!(a, n + 2 * (length(radial) + length(axial)))
    end

    function interior!(i, j, area, f)
        # Exactly one integrated flux leaves i and enters j.
        a, b = area * f.left, area * f.right
        entries[i] += a
        entries[j] -= b
        push!(rows, i, j)
        push!(cols, j, i)
        push!(entries, b, -a)
    end

    for j in 1:nr-1, i in 1:nz
        f = _face(vr[i, j+1], Dr[j+1, i], hr[j], hr[j+1], D[i, j], D[i, j+1])
        radial[i, j] = f
        interior!(cells[i, j], cells[i, j+1], g.radial_areas[i, j+1], f)
    end
    for j in 1:nr, i in 1:nz-1
        f = _face(vz[i+1, j], Dz[j, i+1], hz[i], hz[i+1], D[i, j], D[i+1, j])
        axial[i, j] = f
        interior!(cells[i, j], cells[i+1, j], g.axial_areas[i+1, j], f)
    end

    function boundary!(indices, areas, wall)
        for (j, cell) in enumerate(indices)
            entries[cell] += areas[j] * wall.rate[j]
            rhs[cell] += areas[j] * wall.rhs[j]
        end
    end
    boundary!(cells[:, end], g.radial_areas[:, end], walls.outer)
    boundary!(cells[1, :], g.axial_areas[1, :], walls.bottom)
    boundary!(cells[end, :], g.axial_areas[end, :], walls.top)
    all(isfinite, entries) && all(isfinite, rhs) ||
        throw(ArgumentError("non-finite transport coefficients"))
    matrix = sparse!(rows, cols, entries, n, n)
    return _TransportOperator(g, matrix, rhs, radial, axial, walls, anchored)
end

"""
    solve_transport(op, source)

Solve a system assembled by [`transport_operator`](@ref) for a real or complex
volumetric source (scalar or cell matrix). Return a matrix in `(z, r)` order.
Without a loss term or a boundary that fixes the field, the pure flux system
has no unique solution.
"""
function solve_transport(op::_TransportOperator, source)
    volumes = op.grid.volumes
    s = _field(source, size(volumes), "source")
    op.anchored || throw(ArgumentError("pure flux boundaries and zero loss give no unique solution"))
    rhs = op.rhs + vec(volumes .* s)
    all(isfinite, rhs) || throw(ArgumentError("non-finite integrated source"))
    u = op.matrix \ rhs
    all(isfinite, u) || throw(ErrorException("non-finite transport solution"))
    return reshape(u, size(volumes))
end

"""
    transport_fluxes(op, u)

Return `(radial, axial)` as a named tuple of fluxes per unit area at all faces,
positive toward increasing r and z. The outward bottom flux is
`-fluxes.axial[1, :]`. Multiply each array by its corresponding face areas to
obtain integrated rates.
"""
function transport_fluxes(op::_TransportOperator, u)
    g, walls = op.grid, op.walls
    field = _field(u, size(g.volumes), "u")
    T = promote_type(eltype(op.matrix), eltype(field))
    radial = zeros(T, size(g.radial_areas))
    axial = zeros(T, size(g.axial_areas))
    @views begin
        radial[:, 2:end-1] .= _flux.(op.radial, field[:, 1:end-1], field[:, 2:end])
        axial[2:end-1, :] .= _flux.(op.axial, field[1:end-1, :], field[2:end, :])
        radial[:, end] .= walls.outer.rate .* field[:, end] .- walls.outer.rhs
        axial[1, :] .= walls.bottom.rhs .- walls.bottom.rate .* field[1, :]
        axial[end, :] .= walls.top.rate .* field[end, :] .- walls.top.rhs
    end
    return (; radial, axial)
end

end # module FiniteVolumes

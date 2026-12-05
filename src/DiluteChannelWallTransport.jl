"""
    DiluteChannelWallTransport(; half_gap, diffusivity, wall_rate_coefficient,
                               axial_velocity, cells)

Steady axial marching for a dilute species between a planar wall and the channel
symmetry plane. The balance is `u(y) ∂c/∂x = D ∂²c/∂y²`, with fixed diffusivity
in m²/s. The wall at `y=0` consumes the species at `wall_rate_coefficient * c_wall`, with
coefficient in m/s. The symmetry plane at `y=half_gap` has zero transverse flux.
`half_gap` and the uniform cell-center coordinates `cell_centers` are in metres.

Supply a positive axial velocity in m/s as a scalar, one value per cell, or a
callable evaluated at each cell center from the wall outward. Velocity and
transport properties are prescribed independently of the species balance.
"""
struct DiluteChannelWallTransport
    cell_centers::Vector{Float64}
    axial_weights::Vector{Float64}
    transverse_transfer::Float64
    wall_transfer::Float64
    wall_concentration_fraction::Float64
end

function DiluteChannelWallTransport(; half_gap::Real, diffusivity::Real,
        wall_rate_coefficient::Real, axial_velocity, cells::Integer)
    gap, diffusion, kinetics = Float64(half_gap), Float64(diffusivity), Float64(wall_rate_coefficient)
    all(value -> isfinite(value) && value > 0, (gap, diffusion)) ||
        throw(ArgumentError("half_gap and diffusivity must be positive and finite"))
    isfinite(kinetics) && kinetics >= 0 ||
        throw(ArgumentError("wall_rate_coefficient must be finite and nonnegative"))
    cells >= 1 || throw(ArgumentError("at least one transverse cell required"))

    width = gap / cells
    centers = width .* collect(0.5:1:(cells-0.5))
    velocity = if axial_velocity isa Real
        fill(Float64(axial_velocity), cells)
    elseif axial_velocity isa AbstractVector
        collect(Float64, axial_velocity)
    else
        map(y -> Float64(axial_velocity(y)), centers)
    end
    length(velocity) == cells || throw(DimensionMismatch("one axial velocity per cell required"))
    weights = width .* velocity
    all(value -> isfinite(value) && value > 0, weights) ||
        throw(ArgumentError("axial cell velocities and weights must be positive and finite"))

    transverse_transfer = diffusion / width
    half_cell_transfer = 2 * transverse_transfer
    isfinite(half_cell_transfer) && half_cell_transfer > 0 ||
        throw(ArgumentError("transverse transfer must be positive and finite"))
    # The half-cell diffusion resistance is in series with the wall resistance.
    # Scale by the smaller coefficient to retain its kinetic or diffusive limit.
    if kinetics <= half_cell_transfer
        wall_concentration_fraction = inv(1 + kinetics / half_cell_transfer)
        wall_transfer = kinetics * wall_concentration_fraction
    else
        ratio = half_cell_transfer / kinetics
        wall_concentration_fraction = ratio / (1 + ratio)
        wall_transfer = half_cell_transfer / (1 + ratio)
    end
    isfinite((2 * transverse_transfer + wall_transfer) / minimum(weights)) ||
        throw(ArgumentError("channel transport coefficients must be finite"))
    return DiluteChannelWallTransport(centers, weights, transverse_transfer,
        wall_transfer, wall_concentration_fraction)
end

"""
    channel_wall_problem(channel, axial_length; inlet_concentration)

Return an in-place ODE problem in axial distance from the inlet to `axial_length`
(m). The first states are transverse cell-average concentrations in mol/m³.
Provide a uniform inlet scalar or one concentration per cell. The last state
starts at zero and integrates uptake into the wall in mol/s per metre of
channel width. The callbacks follow the `reactor_problem` calling convention
and include the exact state Jacobian. Pass `isoutofdomain` to the integrator to
reject negative or nonfinite states. The RHS accepts signed trial values.
"""
function channel_wall_problem(channel::DiluteChannelWallTransport, axial_length::Real;
        inlet_concentration)
    endpoint = Float64(axial_length)
    isfinite(endpoint) && endpoint > 0 || throw(ArgumentError("axial_length must be positive and finite"))
    weights = channel.axial_weights
    n = length(weights)
    concentrations = inlet_concentration isa Real ? fill(Float64(inlet_concentration), n) :
        collect(Float64, inlet_concentration)
    length(concentrations) == n || throw(DimensionMismatch("one inlet concentration per cell required"))
    all(value -> isfinite(value) && value >= 0, concentrations) ||
        throw(ArgumentError("inlet concentrations must be finite and nonnegative"))
    u0 = vcat(concentrations, 0.0)

    function rhs!(du, u, p, x)
        length(du) == length(u) == n+1 || throw(DimensionMismatch("channel wall state"))
        uptake = channel.wall_transfer * u[1]
        incoming = -uptake
        for j in 1:n-1
            outgoing = channel.transverse_transfer * (u[j] - u[j+1])
            du[j] = (incoming - outgoing) / weights[j]
            incoming = outgoing
        end
        du[n] = incoming / weights[n]
        du[end] = uptake
        return nothing
    end

    function jacobian!(J, u, p, x)
        size(J) == (n+1, n+1) || throw(DimensionMismatch("channel wall Jacobian"))
        fill!(J, 0)
        for j in 1:n-1
            left = channel.transverse_transfer / weights[j]
            right = channel.transverse_transfer / weights[j+1]
            J[j, j] -= left
            J[j, j+1] += left
            J[j+1, j] += right
            J[j+1, j+1] -= right
        end
        J[1, 1] -= channel.wall_transfer / weights[1]
        J[end, 1] = channel.wall_transfer
        return nothing
    end

    tgrad!(du, u, p, x) = (fill!(du, 0); nothing)
    isoutofdomain(u, p, x) = any(value -> !isfinite(value) || value < 0, u)
    return (f=rhs!, jac=jacobian!, tgrad=tgrad!, u0, tspan=(0.0, endpoint), p=nothing, isoutofdomain)
end

"""
    solve_channel_wall(channel, axial_length; inlet_concentration, integrator, kwargs...)

Pass the channel balance to the caller's `integrator(problem; kwargs...)` and
return its solution. `problem` is the named tuple from [`channel_wall_problem`](@ref).
"""
function solve_channel_wall(channel::DiluteChannelWallTransport, axial_length::Real;
        inlet_concentration, integrator, kwargs...)
    return integrator(channel_wall_problem(channel, axial_length; inlet_concentration); kwargs...)
end

"""
    channel_wall_diagnostics(channel, u)

Return the reconstructed wall concentration (mol/m³), local uptake flux
(mol/(m²·s)), axial species throughput and integrated wall uptake (mol/(m·s)). Positive uptake removes species from the gas. The
sum of axial throughput and integrated uptake is conserved along the channel.
"""
function channel_wall_diagnostics(channel::DiluteChannelWallTransport, u)
    n = length(channel.axial_weights)
    length(u) == n+1 || throw(DimensionMismatch("channel wall state"))
    axial = dot(channel.axial_weights, @view(u[1:n]))
    return (wall_concentration_mol_m3=channel.wall_concentration_fraction * u[1],
        wall_flux_mol_m2_s=channel.wall_transfer * u[1], axial_throughput_mol_m_s=axial,
        integrated_wall_uptake_mol_m_s=u[end], total_throughput_mol_m_s=axial + u[end])
end

export DiluteChannelWallTransport, channel_wall_problem, solve_channel_wall, channel_wall_diagnostics

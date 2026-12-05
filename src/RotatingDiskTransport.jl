"""
    RotatingDiskFlow

The constant-property, incompressible laminar similarity flow over an infinite
rotating disk, returned by [`solve_rotating_disk_flow`](@ref). `eta` is height
scaled by `sqrt(kinematic_viscosity/angular_speed)`. The dimensionless radial,
azimuthal, and normal velocities are `radial`, `azimuthal`, and `normal`.
The two gradient arrays hold derivatives with respect to `eta`.
"""
struct RotatingDiskFlow
    angular_speed::Float64
    kinematic_viscosity::Float64
    eta::Vector{Float64}
    radial::Vector{Float64}
    azimuthal::Vector{Float64}
    normal::Vector{Float64}
    radial_gradient::Vector{Float64}
    azimuthal_gradient::Vector{Float64}
    iterations::Int
    residual::Float64
end

function _disk_flow_rhs(state)
    radial, swirl, normal, radial_gradient, swirl_gradient = state
    return [radial_gradient, swirl_gradient, -2 * radial,
        radial^2 - swirl^2 + normal * radial_gradient,
        2 * radial * swirl + normal * swirl_gradient]
end

function _disk_flow_jacobian(state)
    radial, swirl, normal, radial_gradient, swirl_gradient = state
    result = zeros(5, 5)
    result[1, 4] = result[2, 5] = 1.0
    result[3, 1] = -2.0
    result[4, :] = [2 * radial, -2 * swirl, radial_gradient, normal, 0.0]
    result[5, :] = [2 * swirl, 2 * radial, swirl_gradient, 0.0, normal]
    return result
end

function _disk_flow_system(state, step)
    n = size(state, 2)
    residual = Vector{Float64}(undef, 5*n)
    rows, columns, entries = Int[], Int[], Float64[]
    # Simpson integration of the ODE with its Hermite midpoint is fourth order.
    for panel in 1:n-1
        left, right = @view(state[:, panel]), @view(state[:, panel+1])
        fleft, fright = _disk_flow_rhs(left), _disk_flow_rhs(right)
        midpoint = (left + right) / 2 + (step/8) * (fleft - fright)
        derivative = _disk_flow_jacobian(midpoint)
        jac_left, jac_right = _disk_flow_jacobian(left), _disk_flow_jacobian(right)
        left_block = -I - (step/6) * (jac_left + 4 * derivative * (I/2 + (step/8) * jac_left))
        right_block = I - (step/6) * (jac_right + 4 * derivative * (I/2 - (step/8) * jac_right))
        offset = 5 * (panel-1)
        residual[offset+1:offset+5] = right - left - (step/6) *
            (fleft + 4 * _disk_flow_rhs(midpoint) + fright)
        for col in 1:5, row in 1:5
            push!(rows, offset+row, offset+row)
            push!(columns, offset+col, offset+5+col)
            push!(entries, left_block[row, col], right_block[row, col])
        end
    end
    offset = 5 * (n-1)
    radial, swirl, normal, radial_gradient, swirl_gradient = @view state[:, end]
    residual[offset+1:end] = [state[1, 1], state[2, 1]-1, state[3, 1],
        radial_gradient-normal*radial, swirl_gradient-normal*swirl]
    # In the outer flow F and G decay as exp(H∞*eta) to leading order.
    append!(rows, offset .+ [1, 2, 3, 4, 4, 4, 5, 5, 5])
    append!(columns, [1, 2, 3, offset+1, offset+3, offset+4, offset+2, offset+3, offset+5])
    append!(entries, [1.0, 1.0, 1.0, -normal, -radial, 1.0, -normal, -swirl, 1.0])
    return residual, sparse(rows, columns, entries, 5*n, 5*n)
end

"""
    solve_rotating_disk_flow(; angular_speed, kinematic_viscosity, points=129,
                             similarity_extent=16, tolerance=1e-11, max_iterations=20,
                             linear_solver=...)

Solve the von Kármán boundary value problem for an unconfined laminar disk with
positive `angular_speed` in rad/s and `kinematic_viscosity` in m²/s. The disk is
impermeable and no-slip. The remote radial and azimuthal velocities decay with
a constant inward normal velocity. A uniform similarity grid with fourth-order
collocation and Newton's method enforces the wall and asymptotic outer boundary
conditions. `tolerance` applies to the infinity norm of the discrete residual.
A supplied `linear_solver(A, b)` returns the solution of each Newton system.

Use [`rotating_disk_velocities`](@ref) to recover dimensional velocities, and
compare results on longer or finer grids when changing the similarity domain.
"""
function solve_rotating_disk_flow(; angular_speed::Real, kinematic_viscosity::Real,
        points::Integer=129, similarity_extent::Real=16, tolerance::Real=1e-11,
        max_iterations::Integer=20, linear_solver=(A, b) -> A \ b)
    omega, viscosity, extent = Float64(angular_speed), Float64(kinematic_viscosity), Float64(similarity_extent)
    all(value -> isfinite(value) && value > 0, (omega, viscosity, extent, tolerance)) ||
        throw(ArgumentError("disk speed, viscosity, similarity extent and tolerance must be positive and finite"))
    points >= 3 && max_iterations >= 1 || throw(ArgumentError("at least three points and one Newton iteration required"))
    eta = collect(range(0., extent; length=points))
    step = eta[2]
    step > 0 || throw(ArgumentError("similarity grid spacing must be positive"))
    decay = exp.(-eta)
    state = zeros(5, points)
    state[1, :] = 0.5 .* eta .* decay
    state[2, :] = decay
    state[3, :] = (1 .+ eta) .* decay .- 1
    state[4, :] = 0.5 .* (1 .- eta) .* decay
    state[5, :] = -decay
    for iteration in 0:max_iterations
        residual, jacobian = _disk_flow_system(state, step)
        largest = norm(residual, Inf)
        isfinite(largest) || error("rotating-disk flow Newton residual is nonfinite")
        if largest <= tolerance
            state[3, end] < 0 || error("rotating-disk outer velocity must be inward")
            return RotatingDiskFlow(omega, viscosity, eta, state[1, :], state[2, :],
                state[3, :], state[4, :], state[5, :], iteration, largest)
        end
        iteration < max_iterations || error("rotating-disk flow did not converge; residual $largest")
        state .-= reshape(linear_solver(jacobian, residual), size(state))
    end
end

"""
    rotating_disk_velocities(flow, radius)

Return height in m and radial, azimuthal, and normal velocities in m/s at the
chosen nonnegative radius in m. A negative normal velocity points toward the disk.
"""
function rotating_disk_velocities(flow::RotatingDiskFlow, radius::Real)
    r = Float64(radius)
    isfinite(r) && r >= 0 || throw(ArgumentError("disk radius must be finite and nonnegative"))
    omega, viscosity = flow.angular_speed, flow.kinematic_viscosity
    length_scale = sqrt(viscosity) / sqrt(omega)
    normal_scale = sqrt(viscosity) * sqrt(omega)
    return (height_m=length_scale .* flow.eta, radial_m_s=(r*omega) .* flow.radial,
        azimuthal_m_s=(r*omega) .* flow.azimuthal, normal_m_s=normal_scale .* flow.normal)
end

function _disk_scalar_integral(f, left, right, first, center, last, estimate, tolerance, depth)
    midpoint = (left+right) / 2
    quarter = f((left+midpoint)/2)
    three_quarters = f((midpoint+right)/2)
    lower = (midpoint-left) * (first+4quarter+center) / 6
    upper = (right-midpoint) * (center+4three_quarters+last) / 6
    difference = lower + upper - estimate
    abs(difference) <= 15tolerance && return lower + upper + difference/15
    depth > 0 || error("rotating-disk scalar quadrature did not converge")
    return _disk_scalar_integral(f, left, midpoint, first, quarter, center, lower, tolerance/2, depth-1) +
           _disk_scalar_integral(f, midpoint, right, center, three_quarters, last, upper, tolerance/2, depth-1)
end

"""
    rotating_disk_transfer(flow; diffusivity, bulk_concentration, wall_rate_coefficient)

Solve steady dilute convection and diffusion normal to the rotating disk with
constant diffusivity (m²/s), a remote bulk concentration (mol/m³), and first-
order uptake at the wall with coefficient in m/s. Motion is prescribed by
`flow`. The scalar is dilute and does not feed back on the velocity.

Return the height and concentration profiles (m and mol/m³), the transport
coefficient (m/s), wall concentration and uptake flux (mol/m³ and mol/(m²·s)),
and flux balance residual. Positive flux moves species into the disk. The
similarity normal velocity is continued as a constant beyond the grid for the
scalar's remote boundary condition. Wall concentration follows the balance of
the computed transfer flux and the specified first-order uptake.
"""
function rotating_disk_transfer(flow::RotatingDiskFlow; diffusivity::Real,
        bulk_concentration::Real, wall_rate_coefficient::Real)
    diffusion, bulk, kinetics = Float64(diffusivity), Float64(bulk_concentration), Float64(wall_rate_coefficient)
    sc = flow.kinematic_viscosity / diffusion
    all(value -> isfinite(value) && value > 0, (diffusion, sc)) ||
        throw(ArgumentError("diffusivity and Schmidt number must be positive and finite"))
    all(value -> isfinite(value) && value >= 0, (bulk, kinetics)) ||
        throw(ArgumentError("bulk concentration and wall rate must be finite and nonnegative"))
    n = length(flow.eta)
    area = zeros(n)
    potential = 0.0
    for panel in 1:n-1
        width = flow.eta[panel+1] - flow.eta[panel]
        left, right = flow.normal[panel], flow.normal[panel+1]
        left_slope = -2 * width * flow.radial[panel]
        right_slope = -2 * width * flow.radial[panel+1]
        change = right-left
        quadratic = 3 * change - 2 * left_slope - right_slope
        cubic = -2 * change + left_slope + right_slope
        # Exact antiderivative of the cubic Hermite reconstruction of H.
        primitive(t) = width*t*(left + t*(left_slope/2 + t*(quadratic/3 + t*cubic/4)))
        density(t) = exp(sc * (potential + primitive(t)))
        first, center, last = density(0.), density(0.5), density(1.)
        estimate = (first + 4 * center + last) / 6
        tolerance = 1e-11 * min(1.0, inv(cbrt(sc)*width))
        increment = _disk_scalar_integral(density, 0., 1., first, center, last, estimate, tolerance, 40)
        area[panel+1] = area[panel] + sc * (width * increment)
        potential += primitive(1.)
    end
    # Scaling the integral by Sc keeps its large-diffusivity limit finite.
    denominator = area[end] + exp(sc*potential)/(-flow.normal[end])
    transfer = sqrt(flow.angular_speed) * sqrt(flow.kinematic_viscosity) / denominator
    isfinite(transfer) && transfer > 0 || error("rotating-disk scalar transfer coefficient is nonfinite or zero")
    if kinetics <= transfer
        ratio = kinetics/transfer
        fraction = inv(1 + ratio)
        drop_fraction = ratio * fraction
    else
        ratio = transfer/kinetics
        drop_fraction = inv(1 + ratio)
        fraction = ratio * drop_fraction
    end
    wall = bulk * fraction
    flux = bulk * (transfer * drop_fraction)
    reaction_flux = bulk * (kinetics * fraction)
    all(isfinite, (flux, reaction_flux)) || error("rotating-disk wall flux is nonfinite")
    concentration = wall .+ (bulk*drop_fraction) .* (area ./ denominator)
    return (height_m=(sqrt(flow.kinematic_viscosity)/sqrt(flow.angular_speed)) .* flow.eta,
        concentration_mol_m3=concentration, schmidt_number=sc,
        mass_transfer_coefficient_m_s=transfer, wall_concentration_mol_m3=wall,
        wall_flux_mol_m2_s=flux, balance_residual_mol_m2_s=flux-reaction_flux)
end

export RotatingDiskFlow, solve_rotating_disk_flow, rotating_disk_velocities, rotating_disk_transfer

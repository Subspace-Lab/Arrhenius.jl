# Run from the repository root with julia --project=. example/transport/coflow_mixture_fraction.jl
using Arrhenius: CreateSolution, set_equivalence_ratio, mixture_fraction
using Arrhenius.FiniteVolumes: AxisymmetricGrid, FluxBoundary, RobinBoundary,
    transport_operator, solve_transport, transport_fluxes
using Printf: @printf

"""
    coflow_mixture_fraction()

Mix a central H₂ stream with an annular air coflow. Return the steady mixture
fraction `Z[iz, ir]` and the radius `r_st[iz]` (m) where the mixture is stoichiometric.
The prescribed flow, constant density and equal diffusivities reduce the problem
to one conserved scalar. No kinetics, heat release or flow response is modeled.
The stoichiometric contour alone cannot establish whether a flame exists.
"""
function coflow_mixture_fraction()
    gas = CreateSolution(joinpath(@__DIR__, "..", "..", "mechanism", "LiDryer.yaml"))
    fuel, oxidizer = "H2", "O2:1,N2:3.76"
    X_st = set_equivalence_ratio(gas, 1.0; fuel, oxidizer)
    Z_st = mixture_fraction(gas, X_st; fuel, oxidizer)

    # The fuel tube ends on a radial face. Both streams have the same speed.
    tube_radius, radius = 0.001, 0.006  # m
    speed, D = 0.20, 7e-5              # m/s, m²/s
    z_faces = range(0.0, 0.008; length=65)
    g = AxisymmetricGrid(range(0.0, radius; length=49), z_faces)
    Z_in = g.r .< tube_radius

    # The inlet normal points down. Prescribe total flux, including diffusion.
    # At the outlet require J = speed * Z_last (zero diffusive flux). The Robin
    # boundary adds a half-cell resistance δ/D, so choose 1/k + δ/D = 1/speed.
    δ = last(z_faces) - last(g.z)
    @assert speed * δ < D
    outlet = RobinBoundary(speed / (1 - speed * δ / D))
    op = transport_operator(g; diffusion=D, axial_velocity=speed,
        bottom=FluxBoundary(-speed .* Z_in), top=outlet, outer=FluxBoundary(0.0))
    Z = solve_transport(op, 0.0)
    flux = transport_fluxes(op, Z)
    @assert all(z -> 0 <= z <= 1, Z)
    @assert flux.axial[end, :] ≈ speed .* Z[end, :]

    # Every cross section carries the same volume and scalar flow (m³/s).
    # Multiplication by the common density gives the corresponding mass rates.
    flow = vec(sum(speed .* g.axial_areas; dims=2))
    scalar_flow = vec(sum(flux.axial .* g.axial_areas; dims=2))
    @assert all(q -> isapprox(q, speed * π * radius^2; rtol=1e-10), flow)
    @assert all(q -> isapprox(q, speed * π * tube_radius^2; rtol=1e-10), scalar_flow)

    # Locate the rich-to-lean crossing by interpolation between cell centers.
    r_st = map(eachrow(Z)) do row
        @assert first(row) > Z_st > last(row)
        j = findfirst(<=(Z_st), row)
        weight = (Z_st - row[j-1]) / (row[j] - row[j-1])
        g.r[j-1] + weight * (g.r[j] - g.r[j-1])
    end
    return (; grid=g, Z, Z_st, r_st, flow, scalar_flow)
end

if abspath(PROGRAM_FILE) == @__FILE__
    result = coflow_mixture_fraction()
    @printf("H₂/air Z_st = %.3g, Z range [%.3g, %.3g]\n",
            result.Z_st, minimum(result.Z), maximum(result.Z))
    @printf("Volume flow %.2e m³/s, scalar flow %.2e m³/s\n",
            first(result.flow), first(result.scalar_flow))
    @printf("Maximum relative scalar imbalance %.2e\n",
            maximum(abs, result.scalar_flow ./ first(result.scalar_flow) .- 1))
    println(" z (mm)    r_st (mm)")
    for i in (1, length(result.grid.z) ÷ 2, length(result.grid.z))
        @printf("%7.3g    %7.3g\n", 1000 * result.grid.z[i], 1000 * result.r_st[i])
    end
end

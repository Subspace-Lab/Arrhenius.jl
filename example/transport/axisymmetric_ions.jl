# Steady transport of one ion species with prescribed production and drift.
# Run from the repository root with julia --project=. example/transport/axisymmetric_ions.jl
using Arrhenius.Plasma: AxisymmetricGrid, RobinBoundary, transport_operator,
    solve_transport, transport_fluxes
using Printf: @printf

ion_source(r, z) = 1e19 * exp(-(r / 0.07)^2 - ((z - 0.06) / 0.02)^2)

"""
    wafer_ion_profile(source=ion_source; axial_velocity=-5.0)

Sample `source(r, z)` in ions/(m³ s) at cell centers in meters. Return the density
field, outward wafer flux in ions/(m² s), and integrated rates in ions/s.
"""
function wafer_ion_profile(source=ion_source; axial_velocity=-5.0)
    # The wafer edge at r = 0.15 m coincides with a cell face. Refine near z = 0.
    r_faces = range(0.0, 0.20; length=41)
    z_faces = 0.10 .* range(0.0, 1.0; length=25) .^ 1.5
    g = AxisymmetricGrid(r_faces, z_faces)
    wafer = g.r .< 0.15
    production = [source(r, z) for z in g.z, r in g.r]

    diffusion = 0.15                    # m²/s
    loss = 40.0                         # s⁻¹
    wall_speed, wafer_speed = 12.0, 20.0 # m/s
    wall = RobinBoundary(wall_speed)
    bottom = RobinBoundary(ifelse.(wafer, wafer_speed, wall_speed))
    op = transport_operator(g; diffusion, loss, axial_velocity, bottom,
        outer=wall, top=wall)
    density = solve_transport(op, production)
    flux = transport_fluxes(op, density)

    # The bottom normal points toward -z. Each area includes the full ring.
    bottom_flux = -flux.axial[1, :]
    bottom_rate = bottom_flux .* g.axial_areas[1, :]
    generated = sum(production .* g.volumes)
    bulk_loss = loss * sum(density .* g.volumes)
    wafer_loss = sum(bottom_rate[wafer])
    other_walls = sum(bottom_rate[.!wafer]) +
                  sum(flux.axial[end, :] .* g.axial_areas[end, :]) +
                  sum(flux.radial[:, end] .* g.radial_areas[:, end])
    @assert isapprox(generated, bulk_loss + wafer_loss + other_walls; rtol=1e-10)
    return (; grid=g, density, wafer_r=g.r[wafer], wafer_flux=bottom_flux[wafer],
            generated, bulk_loss, wafer_loss, other_walls)
end

if abspath(PROGRAM_FILE) == @__FILE__
    result = wafer_ion_profile()
    println("radius (mm)    outward ion flux (m⁻² s⁻¹)")
    for (r, flux) in zip(result.wafer_r, result.wafer_flux)
        @printf("%8.1f        %.3e\n", 1000 * r, flux)
    end
    removed = result.bulk_loss + result.wafer_loss + result.other_walls
    @printf("Generated %.3e ions/s\n", result.generated)
    @printf("Removed   %.3e in bulk, %.3e at wafer, %.3e at other walls (ions/s)\n",
            result.bulk_loss, result.wafer_loss, result.other_walls)
    @printf("Relative imbalance %.2e\n", (result.generated - removed) / result.generated)
end

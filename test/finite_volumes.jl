module FiniteVolumeTests
using Arrhenius, Test
using SparseArrays: issparse, nnz

function net_outflow(g, flux)
    radial = g.radial_areas .* flux.radial
    axial = g.axial_areas .* flux.axial
    return diff(radial; dims=2) + diff(axial; dims=1)
end

@testset "Axisymmetric finite-volume transport" begin
    @testset "Shared finite-volume API" begin
        for name in (:AxisymmetricGrid, :FluxBoundary, :ValueBoundary, :RobinBoundary,
                     :transport_operator, :solve_transport, :transport_fluxes)
            @test name in names(Arrhenius.FiniteVolumes)
            for mod in (Arrhenius, Arrhenius.Plasma)
                @test name in names(mod)
                @test getfield(mod, name) === getfield(Arrhenius.FiniteVolumes, name)
            end
        end
    end

    g = AxisymmetricGrid([0.0, 1.0, 3.0, 4.0], [-1.0, 0.0, 2.0])
    diffusion = [1.0 4 2; 4 1 4]

    @testset "Annuli, face orientations and layered diffusion" begin
        @test g.r ≈ [0.5, 2.0, 3.5]
        @test g.z ≈ [-0.5, 1.0]
        @test g.volumes ≈ π * [1 8 7; 2 16 14]
        @test g.radial_areas ≈ 2π * [0 1 3 4; 0 2 6 8]
        @test g.axial_areas ≈ π * [1 8 7; 1 8 7; 1 8 7]
        # The midpoint is finite even when the sum of the face coordinates overflows.
        @test AxisymmetricGrid([0.0, 1.0], [1e308, 1.01e308]).z[1] ≈ 1.005e308

        op = transport_operator(g; diffusion,
            outer=FluxBoundary([1.0, 2.0]), bottom=FluxBoundary([-3.0, 2.0, 1.0]),
            top=FluxBoundary([1.0, -1.0, 2.0]))
        u = [2.0 5 9; 5 2 4]
        flux = transport_fluxes(op, u)
        # Two half-cell resistances in series. At the first radial face,
        # J = (2 - 5)/(0.5/1 + 1/4). Only the bottom outward normal points down.
        @test flux.radial ≈ [0 -4 -8 1; 0 8/3 -16/9 2]
        @test flux.axial ≈ [3 -2 -1; -4 8/3 10; 1 -1 2]
        @test issparse(op.matrix)
        # Six physical cells, seven interior faces. Cell (z=1, r=2) is column 3.
        @test nnz(op.matrix) == 6 + 2 * 7
        @test op.matrix[:, 3] ≈ (π/9) * [-24, 0, 196, -64, -108, 0]
        @test op.rhs ≈ π * [3, -1, -16, 8, -15, -46]
        @test op.matrix * vec(u) - op.rhs ≈ vec(net_outflow(g, flux))
        @test_throws ArgumentError solve_transport(op, 0.0)
    end

    @testset "Harmonic mean at extreme scales" begin
        # The two half-cell resistances sum to h/d. In JFVTool's product
        # formula, 2d² can overflow, vanish, or become subnormal. In the
        # last case below only the width-weighted product 6hd² is subnormal.
        for (h, d) in ((1.0, 1e200), (1.0, 1e-200), (1.0, 1e-161), (1e-20, 1e-150))
            pair = AxisymmetricGrid([0.0, h, 3h], [-1.0, 1.0])
            op = transport_operator(pair; diffusion=[d 2d])
            flux = transport_fluxes(op, [1.0 0.0])
            @test flux.radial[1, 2] ≈ d/h rtol=1e-13
            # The interface area is 4πh. Scale before taking matrix norms.
            @test Matrix(op.matrix) ./ (4π*d) ≈ [1 -1; -1 1] rtol=1e-13
        end
    end

    @testset "Bohm losses and complex data" begin
        cell = AxisymmetricGrid([0.0, 2.0], [0.0, 3.0])
        wall = RobinBoundary(6.0)
        op = transport_operator(cell; diffusion=2.0, outer=wall, bottom=wall, top=wall)
        # Wall speed 6 and diffusion over half-widths 1 and 1.5 give
        # effective speeds 3/2 and 12/11. Area/volume is 1 and 1/3 per end.
        n = solve_transport(op, 1.0)
        @test eltype(n) <: Real
        @test n[1] ≈ 1 / (3/2 + 2/3 * 12/11)
        flux = transport_fluxes(op, n)
        @test flux.radial[1, 2] ≈ 3/2 * n[1]
        @test flux.axial[:, 1] ≈ [-12/11, 12/11] * n[1]
        @test solve_transport(op, 2.0 + 3im) ≈ (2 + 3im) * n

        # At large wall speed, the effective rate tends to D/(Δr/2) = 0.02.
        unit_cell = AxisymmetricGrid([0, 1], [0, 1])
        op = transport_operator(unit_cell; diffusion=0.01, outer=RobinBoundary(1e308))
        @test solve_transport(op, 1.0)[1] ≈ 25.0

        # An affine complex field has constant axial flux and no radial flux.
        slope = -0.25 + 0.5im
        field(z) = 2 + im + slope * z
        rate = [-0.3 + im, 0.75 + im, 1.1 + 0.3im]
        reference = field(2) .+ 2slope ./ rate
        loss = [r + im * z for z in g.z, r in g.r]
        op = transport_operator(g; diffusion=2.0, loss,
            bottom=ValueBoundary(field(-1)), top=RobinBoundary(rate, reference))
        exact = [field(z) for z in g.z, r in g.r]
        u = solve_transport(op, loss .* exact)
        @test u ≈ exact rtol=1e-12
        @test transport_fluxes(op, u).axial ≈ fill(-2slope, 3, 3) rtol=1e-12
    end

    @testset "Scharfetter-Gummel drift and equilibrium" begin
        pair = AxisymmetricGrid([0.0, 1.0, 2.0], [0.0, 1.0])
        function face_flux(v, left, right)
            op = transport_operator(pair; diffusion=1.0, radial_velocity=v)
            return transport_fluxes(op, [left right]).radial[1, 2]
        end
        @test face_flux(1e-18, 5.0, 5.0) ≈ 5e-18
        @test face_flux(1e4, 2.0, 5.0) ≈ 2e4
        @test face_flux(-1e4, 2.0, 5.0) ≈ -5e4
        @test face_flux(40.0, 0.0, 1.0) ≈ -40 / expm1(40.0)
        # expm1(710.0) overflows Float64 while the backflow is representable.
        backflow = face_flux(710.0, 0.0, 1.0)
        @test backflow < 0
        @test backflow ≈ Float64(-710 / expm1(big(710.0)))

        # Choose v = Δ(log u)/(δ₁/D₁ + δ₂/D₂) on interior faces. The prescribed
        # wall flux takes precedence over the nonzero velocity on each wall.
        vr = [1.0 1 2.625 1; 1 -1/12 5/12 1]
        vz = [1.0 1 1; -0.375 -1 -63/16; 1 1 1]
        op = transport_operator(g; diffusion, radial_velocity=vr, axial_velocity=vz)
        u = [exp((r^2 - 3r*z)/8) for z in g.z, r in g.r]
        flux = transport_fluxes(op, u)
        @test maximum(abs, flux.radial) < 1e-13
        @test maximum(abs, flux.axial) < 1e-13
        @test maximum(abs, op.matrix * vec(u)) < 1e-12
        # Adding one to the equilibrium gives exactly J = v between centers.
        shifted = transport_fluxes(op, u .+ 1)
        @test shifted.radial[:, 2:3] ≈ vr[:, 2:3]
        @test shifted.axial[2, :] ≈ vz[2, :]
        @test op.matrix * vec(u .+ 1) ≈ vec(net_outflow(g, shifted))
        @test_throws ArgumentError solve_transport(op, 0.0)
    end

    @testset "Manufactured solution and conservation" begin
        # u = (1-r^4)(1-z^4), zero normal flux at r=0 and z=0.
        # The cylindrical radial Laplacian of r^4 is 16r^2.
        errors = map((4, 8, 16)) do n
            grid = AxisymmetricGrid(range(0, 1; length=2n+1), range(0, 1; length=n+1))
            r, z = grid.r', grid.z
            exact = @. (1 - r^4) * (1 - z^4)
            source = @. 16r^2 * (1 - z^4) + 12z^2 * (1 - r^4) + 0.5exact
            op = transport_operator(grid; diffusion=1.0, loss=0.5,
                outer=ValueBoundary(0.0), top=ValueBoundary(0.0))
            u = solve_transport(op, source)
            flux = transport_fluxes(op, u)
            production = grid.volumes .* (source .- 0.5 .* u)
            @test net_outflow(grid, flux) ≈ production rtol=2e-12
            side = sum(grid.radial_areas[:, end] .* flux.radial[:, end])
            lid = sum(grid.axial_areas[end, :] .* flux.axial[end, :])
            @test side + lid ≈ sum(production) rtol=2e-12
            # Weight the RMS error by annular volume.
            sqrt(sum(grid.volumes .* (u - exact).^2) / sum(grid.volumes))
        end
        for k in 1:2
            @test log2(errors[k] / errors[k+1]) > 1.85
        end
    end

    @testset "Invalid inputs" begin
        @test_throws ArgumentError AxisymmetricGrid([0.1, 1.0], [0.0, 1.0])
        @test_throws ArgumentError AxisymmetricGrid([0.0, 1.0], [0.0, 0.0])
        @test_throws ArgumentError AxisymmetricGrid([0.0, Inf], [0.0, 1.0])
        @test_throws ArgumentError transport_operator(g; diffusion=0.0)
        @test_throws ArgumentError transport_operator(g; diffusion=1.0, loss=NaN)
        @test_throws ArgumentError transport_operator(g; diffusion=1.0, outer=RobinBoundary(-2.0))
        @test_throws DimensionMismatch transport_operator(g; diffusion=ones(3, 2))
        @test_throws DimensionMismatch transport_operator(g; diffusion=1.0, radial_velocity=zeros(2, 3))
        @test_throws DimensionMismatch transport_operator(g; diffusion=1.0, top=ValueBoundary(zeros(2)))
        op = transport_operator(g; diffusion=1.0, loss=1.0)
        @test_throws DimensionMismatch solve_transport(op, ones(3, 2))
        @test_throws DimensionMismatch transport_fluxes(op, zeros(3, 2))
        @test_throws ArgumentError solve_transport(op, Inf)
    end
end

end

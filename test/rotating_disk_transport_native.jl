using Arrhenius, LinearAlgebra, Test

@testset "Laminar rotating disk similarity flow" begin
    calls = Ref(0)
    function counted_solve(matrix, rhs)
        calls[] += 1
        return matrix \ rhs
    end
    flow = solve_rotating_disk_flow(angular_speed=100., kinematic_viscosity=1.5e-5;
        linear_solver=counted_solve)
    @test 1 <= flow.iterations == calls[] <= 10
    @test flow.residual <= 1e-11
    @test [flow.radial[1], flow.azimuthal[1], flow.normal[1]] ≈ [0., 1., 0.] atol=1e-12
    # White, Mohr and Newman, The Fluid Motion Due to a Rotating Disk, Eq. 17.
    @test flow.radial_gradient[1] ≈ 0.51023262 atol=1e-4
    @test flow.azimuthal_gradient[1] ≈ -0.61592201 atol=1e-4
    @test flow.normal[end] ≈ -0.88447410 atol=1e-4
    @test abs(flow.radial[end]) < 2e-6
    @test abs(flow.azimuthal[end]) < 2e-6
    @test flow.radial_gradient[end] ≈ flow.normal[end]*flow.radial[end] atol=1e-11
    @test flow.azimuthal_gradient[end] ≈ flow.normal[end]*flow.azimuthal[end] atol=1e-11
    @test maximum(flow.radial) > 0.15
    @test all(diff(flow.normal) .<= 1e-12)
    v = rotating_disk_velocities(flow, 0.01)
    @test v.height_m[end] ≈ 16*sqrt(1.5e-5/100.) rtol=1e-14
    @test v.azimuthal_m_s[1] ≈ 1. atol=1e-12
    @test v.normal_m_s[end] ≈ -0.88447410*sqrt(1.5e-5*100.) rtol=2e-4
    @test_throws ArgumentError rotating_disk_velocities(flow, -0.01)
    @test_throws ArgumentError solve_rotating_disk_flow(angular_speed=0., kinematic_viscosity=1.5e-5)
    @test_throws ArgumentError solve_rotating_disk_flow(angular_speed=100., kinematic_viscosity=-1.5e-5)
    @test_throws ErrorException solve_rotating_disk_flow(angular_speed=100., kinematic_viscosity=1.5e-5;
        max_iterations=1)
end

@testset "Finite-Schmidt transport and first-order uptake" begin
    nu = 1.5e-5
    flow = solve_rotating_disk_flow(angular_speed=100., kinematic_viscosity=nu)
    coarse = solve_rotating_disk_flow(angular_speed=100., kinematic_viscosity=nu, points=65)
    fast = solve_rotating_disk_flow(angular_speed=400., kinematic_viscosity=nu, points=129)
    bulk, rate = 0.01, 0.02
    # Independent midpoint velocity solve and refined transport quadrature.
    for (sc, reference_transfer, reference_wall, reference_flux) in (
        (1., 0.015347635748618985, 0.00434191295218906, 8.68382590437812e-5),
        (10., 0.004392654290983271, 0.0018008102925506603, 3.6016205851013205e-5),
    )
        settings = (diffusivity=nu/sc, bulk_concentration=bulk, wall_rate_coefficient=rate)
        result = rotating_disk_transfer(flow; settings...)
        coarse_result = rotating_disk_transfer(coarse; settings...)
        fast_result = rotating_disk_transfer(fast; settings...)
        @test result.schmidt_number ≈ sc rtol=1e-14
        @test result.mass_transfer_coefficient_m_s ≈ reference_transfer rtol=1e-3
        @test result.wall_concentration_mol_m3 ≈ reference_wall rtol=1e-3
        @test result.wall_flux_mol_m2_s ≈ reference_flux rtol=1e-3
        @test abs(result.balance_residual_mol_m2_s) <= 1e-12 * result.wall_flux_mol_m2_s
        @test result.concentration_mol_m3[1] == result.wall_concentration_mol_m3
        @test all(diff(result.concentration_mol_m3) .>= 0)
        @test result.concentration_mol_m3[end] ≈ bulk rtol=1e-5
        @test coarse_result.mass_transfer_coefficient_m_s ≈ result.mass_transfer_coefficient_m_s rtol=5e-4
        @test fast_result.mass_transfer_coefficient_m_s ≈ 2 * result.mass_transfer_coefficient_m_s rtol=1e-13
    end
    impermeable = rotating_disk_transfer(flow; diffusivity=nu, bulk_concentration=bulk, wall_rate_coefficient=0.)
    @test all(==(bulk), impermeable.concentration_mol_m3)
    @test impermeable.wall_flux_mol_m2_s == 0
    depleted = rotating_disk_transfer(flow; diffusivity=nu, bulk_concentration=0., wall_rate_coefficient=rate)
    @test all(iszero, depleted.concentration_mol_m3)
    @test depleted.wall_flux_mol_m2_s == 0
    low_sc = rotating_disk_transfer(flow; diffusivity=nu/0.001, bulk_concentration=bulk, wall_rate_coefficient=rate)
    @test low_sc.mass_transfer_coefficient_m_s ≈ -flow.normal[end]*sqrt(100*nu) rtol=0.004
    @test low_sc.concentration_mol_m3[end] < bulk
    high_sc = rotating_disk_transfer(flow; diffusivity=nu/1e6, bulk_concentration=bulk, wall_rate_coefficient=rate)
    levich = 0.62048 * (nu/1e6)^(2/3) * sqrt(100.) * nu^(-1/6)
    @test high_sc.mass_transfer_coefficient_m_s ≈ levich rtol=0.007
    @test_throws ArgumentError rotating_disk_transfer(flow; diffusivity=0., bulk_concentration=bulk, wall_rate_coefficient=rate)
    @test_throws ArgumentError rotating_disk_transfer(flow; diffusivity=nu, bulk_concentration=bulk, wall_rate_coefficient=-rate)
end

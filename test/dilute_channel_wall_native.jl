using Arrhenius, LinearAlgebra, Test

# Exact axial integration of the product's discrete Jacobian, with a separate
# face-flux RHS check below. This keeps the package test free of ODE dependencies.
function integrate_linear_channel(problem; expected_length)
    @test problem.tspan == (0.0, expected_length)
    system = zeros(length(problem.u0), length(problem.u0))
    problem.jac(system, problem.u0, problem.p, 0.0)
    return exp(expected_length * system) * problem.u0
end

@testset "Dilute channel Robin mode and axial conservation" begin
    length_m, half_gap = 0.05, 0.002
    wave = 1.0768739863118038  # q*tan(q) = k*half_gap/D = 2
    exact_flux = 5.309675703952462e-5
    exact_wall = 0.002654837851976231
    exact_uptake = 3.5976013424985857e-6
    exact_outlet = 4.578658204421203e-6
    inlet_flow = 8.176259546919788e-6
    flux_errors = Float64[]
    for cells in (32, 64, 128)
        channel = DiluteChannelWallTransport(; half_gap, diffusivity=2e-5,
            wall_rate_coefficient=0.02, axial_velocity=0.5, cells)
        y_over_h = range(0., 1.; length=cells+1)
        # Integrate 0.01*cos(q*(1-y/h)) over each inlet control volume.
        primitive = -0.01 / wave .* sin.(wave .* (1 .- y_over_h))
        inlet = cells .* diff(primitive)
        expected_length = length_m
        solution = solve_channel_wall(channel, length_m; inlet_concentration=inlet,
            integrator=integrate_linear_channel, expected_length)
        diagnostics = channel_wall_diagnostics(channel, solution)
        push!(flux_errors, abs(diagnostics.wall_flux_mol_m2_s / exact_flux - 1))
        @test diagnostics.wall_concentration_mol_m3 ≈ exact_wall rtol=1e-4
        @test diagnostics.integrated_wall_uptake_mol_m_s ≈ exact_uptake rtol=2e-4
        @test diagnostics.axial_throughput_mol_m_s ≈ exact_outlet rtol=1e-4
        @test diagnostics.total_throughput_mol_m_s ≈ inlet_flow rtol=1e-8
        @test diagnostics.wall_flux_mol_m2_s ≈ 0.02 * diagnostics.wall_concentration_mol_m3 rtol=1e-14
    end
    @test flux_errors[1] / flux_errors[2] > 3.5
    @test flux_errors[2] / flux_errors[3] > 3.5
    @test flux_errors[3] < 5e-6
end

@testset "Prescribed channel velocities, symmetry and Robin limits" begin
    half_gap = 0.002
    profile(y) = 0.75 * (y/half_gap) * (2 - y/half_gap)
    channel = DiluteChannelWallTransport(; half_gap, diffusivity=2e-5,
        wall_rate_coefficient=0.02, axial_velocity=profile, cells=4)
    problem = channel_wall_problem(channel, 0.08; inlet_concentration=[0.008, 0.009, 0.01, 0.011])
    derivative = similar(problem.u0)
    problem.f(derivative, problem.u0, problem.p, 0.)
    width = half_gap/4
    weighted_derivative = width * dot(profile.(channel.cell_centers), derivative[1:4])
    @test weighted_derivative ≈ -derivative[end] rtol=1e-13
    @test derivative[end-1] ≈ (2e-5/width)*(0.01-0.011)/(width*profile(channel.cell_centers[4])) rtol=1e-13
    matrix = zeros(5, 5)
    problem.jac(matrix, problem.u0, problem.p, 0.)
    @test derivative ≈ matrix * problem.u0 rtol=1e-14
    @test !problem.isoutofdomain(zeros(5), problem.p, 0.)
    trial = copy(problem.u0)
    trial[1] = -1e-15
    @test problem.isoutofdomain(trial, problem.p, 0.)
    problem.f(derivative, trial, problem.p, 0.)
    @test derivative[end] < 0
    @test all(isfinite, derivative)
    trial = copy(problem.u0)
    trial[end] = -1e-15
    @test problem.isoutofdomain(trial, problem.p, 0.)
    trial[end] = Inf
    @test problem.isoutofdomain(trial, problem.p, 0.)
    @test channel.cell_centers ≈ [0.00025, 0.00075, 0.00125, 0.00175] rtol=1e-14
    integrated = solve_channel_wall(channel, 0.08; inlet_concentration=0.01,
        integrator=integrate_linear_channel, expected_length=0.08)
    end_state = channel_wall_diagnostics(channel, integrated)
    @test end_state.integrated_wall_uptake_mol_m_s > 0
    @test end_state.total_throughput_mol_m_s ≈ width * sum(profile.(channel.cell_centers)) * 0.01 rtol=1e-10

    channel = DiluteChannelWallTransport(; half_gap, diffusivity=2e-5,
        wall_rate_coefficient=0., axial_velocity=profile, cells=4)
    inert = channel_wall_problem(channel, 0.08; inlet_concentration=0.01)
    inert.f(derivative, inert.u0, inert.p, 0.)
    @test all(iszero, derivative)
    @test channel_wall_diagnostics(channel, inert.u0).wall_concentration_mol_m3 == 0.01
    final = solve_channel_wall(channel, 0.08; inlet_concentration=0.01,
        integrator=integrate_linear_channel, expected_length=0.08)
    @test final ≈ inert.u0 rtol=1e-13
    @test channel_wall_diagnostics(channel, final).integrated_wall_uptake_mol_m_s == 0

    channel = DiluteChannelWallTransport(; half_gap, diffusivity=2e-5,
        wall_rate_coefficient=0.02, axial_velocity=[0.5], cells=1)
    end_state = solve_channel_wall(channel, 0.05; inlet_concentration=0.01,
        integrator=integrate_linear_channel, expected_length=0.05)
    effective_k = inv(inv(0.02) + half_gap/(2*2e-5))
    @test end_state[1] ≈ 0.01 * exp(-effective_k * 0.05/(0.5*half_gap)) rtol=1e-13
    @test channel_wall_diagnostics(channel, end_state).total_throughput_mol_m_s ≈ 1e-5 rtol=1e-13
    @test_throws ArgumentError channel_wall_problem(channel, 0.; inlet_concentration=0.01)
    @test_throws ArgumentError channel_wall_problem(channel, 0.05; inlet_concentration=-0.01)
    @test_throws DimensionMismatch channel_wall_problem(channel, 0.05; inlet_concentration=[0.01, 0.02])
    @test_throws DimensionMismatch channel_wall_diagnostics(channel, [0.01])
    @test_throws DimensionMismatch DiluteChannelWallTransport(; half_gap, diffusivity=2e-5,
        wall_rate_coefficient=0.02, axial_velocity=[0.5], cells=2)
    @test_throws ArgumentError DiluteChannelWallTransport(; half_gap, diffusivity=2e-5,
        wall_rate_coefficient=0.02, axial_velocity=0., cells=2)
    @test_throws ArgumentError DiluteChannelWallTransport(; half_gap, diffusivity=2e-5,
        wall_rate_coefficient=-0.02, axial_velocity=0.5, cells=2)
end

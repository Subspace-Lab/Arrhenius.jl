using Arrhenius
using LinearAlgebra
using Test

# Integrate the semi-discrete constant-flux interval exactly. The reference
# concentrations below come from the continuous sphere, not this matrix.
function integrate_particle_test(problem)
    n = length(problem.u0)
    generator = zeros(n+1, n+1)
    initial_time, final_time = problem.tspan
    zero_state = zeros(n)
    problem.jac(view(generator, 1:n, 1:n), zero_state, problem.p, initial_time)
    problem.f(view(generator, 1:n, n+1), zero_state, problem.p, initial_time)
    return (exp((final_time-initial_time)*generator)*vcat(problem.u0, 1.0))[1:n]
end

@testset "Constant-flux diffusion and interruption in a sphere" begin
    radius, diffusivity = 5e-6, 1e-14
    concentration, flux, interruption = 25000.0, 2e-6, 500.0
    times = [25.0, 250.0, 500.0, 525.0, 750.0, 1750.0]
    # Subramanian, Ritter and White, J. Electrochem. Soc. (2001), Eq. 11.
    # DOI: 10.1149/1.1409397. The rest solution superposes flux steps.
    reference = [24876.35664580079, 24513.238313657577, 24201.746578856473,
        24295.070548716507, 24386.993565897603, 24399.995984015393]

    function profile(shells)
        particle = SphericalParticleDiffusion(; radius, diffusivity, shells)
        pulse = map(times[1:3]) do time
            solve_particle_diffusion(particle, (0.0,time);
                initial_concentration=concentration, surface_flux=flux,
                integrator=integrate_particle_test)
        end
        rest = map(times[4:6]) do time
            solve_particle_diffusion(particle, (interruption,time);
                initial_concentration=pulse[end], integrator=integrate_particle_test)
        end
        return [particle_diffusion_properties(particle, u; surface_flux)
            for (u,surface_flux) in zip(vcat(pulse,rest), (flux,flux,flux,0.0,0.0,0.0))]
    end

    coarse, fine = profile(16), profile(32)
    expected_average = concentration .- (3flux/radius) .* min.(times, interruption)
    @test getproperty.(fine, :average_concentration) ≈ expected_average rtol=5e-12
    @test fine[4].surface_concentration > fine[3].surface_concentration
    @test fine[end].surface_concentration < fine[end].average_concentration
    coarse_error = maximum(abs, getproperty.(coarse, :surface_concentration) .- reference)
    fine_error = maximum(abs, getproperty.(fine, :surface_concentration) .- reference)
    @test fine_error < 1.0
    @test fine_error < coarse_error/3

    particle = SphericalParticleDiffusion(; radius, diffusivity, shells=8)
    problem = particle_diffusion_problem(particle, (0.0, 500.0);
        initial_concentration=concentration, surface_flux=flux)
    du, J = zeros(8), zeros(8, 8)
    problem.f(du, problem.u0, nothing, 0.0)
    @test dot(particle.volume_fractions, du) ≈ -3flux/radius rtol=1e-12
    @test all(iszero, du[1:end-1])
    problem.jac(J, problem.u0, nothing, 0.0)
    trial = collect(range(-5.0, 15.0; length=8))
    base = copy(du)
    problem.f(du, problem.u0+trial, nothing, 0.0)
    @test du-base ≈ J*trial rtol=1e-10
    @test first(particle.shell_radii) ≈ radius/16

    uniform = solve_particle_diffusion(particle, (0.0, 500.0);
        initial_concentration=concentration, integrator=integrate_particle_test)
    @test uniform ≈ fill(concentration, 8) rtol=1e-12
    inserted = solve_particle_diffusion(particle, (0.0, 500.0);
        initial_concentration=concentration, surface_flux=-flux, integrator=integrate_particle_test)
    removed = integrate_particle_test(problem)
    @test inserted+removed ≈ fill(2concentration, 8) rtol=1e-12
    @test particle_diffusion_properties(particle, inserted; surface_flux=-flux).surface_concentration >
        particle_diffusion_properties(particle, inserted).average_concentration

    @test !problem.isoutofdomain(problem.u0, nothing, 0.0)
    @test problem.isoutofdomain(fill(-1.0, 8), nothing, 0.0)
    @test_throws DimensionMismatch particle_diffusion_problem(particle, (0.0, 1.0);
        initial_concentration=[1.0])
    @test_throws ArgumentError particle_diffusion_problem(particle, (0.0, 1.0);
        initial_concentration=1.0, surface_flux=Inf)
    @test_throws ArgumentError particle_diffusion_problem(particle, (1.0, 0.0);
        initial_concentration=1.0)
    @test_throws ArgumentError SphericalParticleDiffusion(; radius=0.0, diffusivity, shells=8)
    @test_throws ArgumentError SphericalParticleDiffusion(; radius, diffusivity, shells=0)

    single = SphericalParticleDiffusion(; radius, diffusivity, shells=1)
    u = solve_particle_diffusion(single, (0.0, interruption);
        initial_concentration=concentration, surface_flux=flux, integrator=integrate_particle_test)
    @test only(u) ≈ 24400.0
end

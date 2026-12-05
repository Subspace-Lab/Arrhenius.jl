using Arrhenius, LinearAlgebra, Random, Test

function pasr_test_gas(directory, equation; rate=100.0)
    path = joinpath(directory, "parcel_gas.yaml")
    write(path, """
    phases:
    - name: gas
      thermo: ideal-gas
      kinetics: gas
      elements: [Ar]
      species: [A, B, C]
      reactions: all
    species:
    - name: A
      composition: {Ar: 1}
      thermo: {model: constant-cp, cp0: 21000 J/kmol/K}
    - name: B
      composition: {Ar: 1}
      thermo: {model: constant-cp, cp0: 21000 J/kmol/K}
    - name: C
      composition: {Ar: 1}
      thermo: {model: constant-cp, cp0: 21000 J/kmol/K}
    reactions:
    - equation: $equation
      rate-constant: {A: $rate, b: 0.0, Ea: 0.0}
    """)
    return CreateSolution(path)
end

function pasr_test_rk4(problem; max_step=0.002)
    u = copy(problem.u0)
    first_time, last_time = problem.tspan
    steps = ceil(Int, (last_time - first_time) / max_step)
    dt = (last_time - first_time) / steps
    k1, k2, k3, k4 = (similar(u) for _ in 1:4)
    for step in 0:steps-1
        t = first_time + step*dt
        problem.f(k1, u, problem.p, t)
        problem.f(k2, u + (dt/2)*k1, problem.p, t + dt/2)
        problem.f(k3, u + (dt/2)*k2, problem.p, t + dt/2)
        problem.f(k4, u + dt*k3, problem.p, t + dt)
        u .+= (dt/6) .* (k1 + 2k2 + 2k3 + k4)
    end
    return (t=[last_time], u=[u])
end

@testset "Open stochastic partially stirred reactor" begin
    mktempdir() do directory
        gas = pasr_test_gas(directory, "A => B"; rate=2.5)
        inlet = [1.0 0.0; 0.0 1.0; 0.0 0.0]
        mass, tau, temperature = 0.5, 0.4, 600.0
        reactor = PartiallyStirredReactor(gas; temperature, mass, residence_time=tau,
            inlet_mass_fractions=inlet, inlet_weights=[1.0, 3.0])
        initial_tracer = [0.0, 0.0, 1.0]
        particles = 12000
        tracer = solve_pasr(reactor, (4*tau, 5*tau); particles,
            rng=MersenneTwister(404), initial_mass_fractions=initial_tracer, chemistry=false)
        replay = solve_pasr(reactor, (4*tau, 5*tau); particles,
            rng=MersenneTwister(404), initial_mass_fractions=initial_tracer, chemistry=false)
        @test tracer == replay
        @test tracer.time == 5*tau
        @test tracer.particle_mass == mass/particles
        @test tracer.species_names == ["A", "B", "C"]
        @test tracer.mixing_events == 0
        @test isapprox(tracer.renewals, particles; atol=0.04*particles)
        @test sum(tracer.inlet_events) == tracer.renewals
        @test tracer.inlet_events[1] / tracer.renewals ≈ 0.25 atol=0.02
        @test tracer.mean_mass_fractions[3] ≈ exp(-1) atol=0.015
        @test sum(tracer.particle_ages) / particles ≈ tau*(1-exp(-1)) atol=0.015*tau
        @test tracer.mean_outlet_age ≈ tau*exp(-1) atol=0.03*tau
        @test all(isone, sum(tracer.particle_mass_fractions; dims=1))
        @test tracer.inlet_species_mass ≈ tracer.particle_mass .* [tracer.inlet_events..., 0]
        @test abs(sum(tracer.inlet_species_mass) - sum(tracer.outlet_species_mass)) < 1e-12
        @test norm(tracer.chemistry_species_mass, Inf) < 1e-12
        @test norm(tracer.element_residual, Inf) < 1e-13

        # Unmixed, open, first-order conversion has the same ensemble mean as
        # the exact constant-mass species balance dY_B/dt = k(1-Y_B) - Y_B/tau.
        # The conversion rate is 2.5 s^-1, so k*tau=1 here.
        active = PartiallyStirredReactor(gas; temperature, mass, residence_time=tau,
            inlet_mass_fractions=Dict("A"=>1.0))
        outlet = solve_pasr(active, (0.0, tau); particles=3500,
            rng=MersenneTwister(83), integrator=pasr_test_rk4, max_step=0.02)
        expected = 0.5*(-expm1(-2))
        @test outlet.mean_mass_fractions[2] ≈ expected atol=0.016
        @test outlet.mean_mass_fractions[2] < -expm1(-1) - 0.15
        @test outlet.chemistry_species_mass[1] < 0 < outlet.chemistry_species_mass[2]
        @test abs(outlet.mass_residual) < 1e-12
        @test norm(outlet.element_residual, Inf) < 1e-13

        @test_throws ArgumentError solve_pasr(active, (0.0, tau); particles=2,
            rng=MersenneTwister(3))
        wrong_endpoint(problem; kwargs...) = (t=[0.0], u=[problem.u0])
        @test_throws ArgumentError solve_pasr(active, (0.0, tau); particles=2,
            rng=MersenneTwister(3), integrator=wrong_endpoint)
        @test_throws DimensionMismatch solve_pasr(reactor, (0.0, tau); particles=3,
            rng=MersenneTwister(3), initial_mass_fractions=inlet, chemistry=false)
        @test_throws ArgumentError PartiallyStirredReactor(gas; temperature, mass, residence_time=0.0,
            inlet_mass_fractions=inlet)
        @test_throws ArgumentError PartiallyStirredReactor(gas; temperature, mass, residence_time=tau,
            inlet_mass_fractions=inlet, inlet_weights=[-1.0, 1.0])
    end
end

@testset "Modified Curl mixing and nonlinear parcel chemistry" begin
    mktempdir() do directory
        gas = pasr_test_gas(directory, "A + B => 2 C")
        temperature, pressure = 600.0, 101325.0
        inlet = [1.0 0.0; 0.0 1.0; 0.0 0.0]
        particles = 64
        initial = repeat(inlet; outer=(1, particles÷2))
        model(residence, mixing) = PartiallyStirredReactor(gas; temperature, pressure, mass=1.0,
            residence_time=residence, mixing_time=mixing, inlet_mass_fractions=inlet)
        no_mixing = model(Inf, Inf)
        mixing = model(Inf, 0.025)
        inert = solve_pasr(mixing, (0.0, 0.025); particles,
            rng=MersenneTwister(39), initial_mass_fractions=initial, chemistry=false)
        @test inert.renewals == 0 && inert.mixing_events > 0
        @test isnan(inert.mean_outlet_age)
        @test inert.particle_ages == fill(0.025, particles)
        @test inert.mean_mass_fractions ≈ [0.5, 0.5, 0.0] atol=1e-14
        @test all(>=(0.0), inert.particle_mass_fractions)
        @test 0.0 < sum(abs2, inert.particle_mass_fractions[1, :] .- 0.5) < particles/4
        @test_throws ArgumentError solve_pasr(mixing, (0.0, 0.025); particles=1,
            rng=MersenneTwister(39), chemistry=false)

        solve(model, Y) = solve_pasr(model, (0.0, 1.0); particles,
            rng=MersenneTwister(39), initial_mass_fractions=Y, integrator=pasr_test_rk4)
        segregated = solve(no_mixing, initial)
        mixed = solve(mixing, initial)
        uniform = solve(no_mixing, [0.5, 0.5, 0.0])
        half_rate = 100.0*pressure/(2*8314.46261815324*temperature)
        uniform_reference = half_rate / (1 + half_rate)
        @test segregated.mean_mass_fractions[3] == 0.0
        @test uniform.mean_mass_fractions[3] ≈ uniform_reference atol=1e-10
        @test 0.35 < mixed.mean_mass_fractions[3] < uniform_reference
        @test abs(mixed.mass_residual) < 1e-12
        @test norm(mixed.element_residual, Inf) < 1e-13

        throughflow_segregated = solve(model(0.25, Inf), initial)
        throughflow_mixed = solve(model(0.25, 0.025), initial)
        @test throughflow_segregated.mean_mass_fractions[3] == 0.0
        @test throughflow_mixed.renewals ≈ particles/0.25 atol=96
        @test throughflow_mixed.mixing_events ≈ particles/(2*0.025) atol=216
        @test 0.05 < throughflow_mixed.mean_mass_fractions[3] < mixed.mean_mass_fractions[3]
        @test abs(throughflow_mixed.mass_residual) < 1e-12
        @test norm(throughflow_mixed.element_residual, Inf) < 1e-13
    end
end

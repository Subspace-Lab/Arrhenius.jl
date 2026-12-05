using Arrhenius, Test

function two_zone_test_rk4(problem; steps=1000)
    u = copy(problem.u0)
    t0, t1 = problem.tspan
    dt = (t1-t0)/steps
    k1, k2, k3, k4 = (similar(u) for _ in 1:4)
    for i in 0:steps-1
        t = t0+i*dt
        problem.f(k1, u, problem.p, t)
        problem.f(k2, u+dt/2*k1, problem.p, t+dt/2)
        problem.f(k3, u+dt/2*k2, problem.p, t+dt/2)
        problem.f(k4, u+dt*k3, problem.p, t+dt)
        u .+= (dt/6).*(k1+2k2+2k3+k4)
    end
    return (; t=[t1], u=[u])
end

@testset "Closed prescribed-burn two-zone cylinder" begin
    mass, volume, temperature, gas_constant, gamma = 0.00014, 0.000035, 700.0, 287.05, 1.4
    heat_release, duration = 1.1e6, 0.004
    p0 = 803740.0
    inputs = (; mass, temperature, gas_constant, gamma, heat_release)
    fitted_fraction = 0.90
    wiebe_rate(t) = fitted_fraction*15*(t/duration)^2*exp(-5*(t/duration)^3)/
                    (duration*(-expm1(-5)))
    rigid = PrescribedBurnTwoZone(; inputs..., volume, burn_rate=wiebe_rate)
    initial = two_zone_burn_state(rigid)
    reference = two_zone_burn_diagnostics(rigid, initial)
    @test reference.pressure ≈ p0
    @test reference.burned == (mass=0.0, volume=0.0, temperature=nothing, internal_energy=0.0)
    @test reference.unburned.mass == mass
    @test reference.unburned.temperature == temperature
    @test reference.heat_input == reference.work_output == reference.energy_residual == 0
    @test initial !== two_zone_burn_state(rigid)

    function check_balances(report)
        @test report.burned.mass + report.unburned.mass ≈ mass rtol=1e-14
        @test report.burned.volume + report.unburned.volume ≈ report.volume rtol=1e-14
        @test report.internal_energy ≈ report.pressure*report.volume/(gamma-1) rtol=1e-14
        @test abs(report.energy_residual) < 1e-8
        if report.burned.mass > 0
            @test report.burned.mass*gas_constant*report.burned.temperature ≈
                  report.pressure*report.burned.volume rtol=1e-14
        end
        if report.unburned.mass > 0
            @test report.unburned.mass*gas_constant*report.unburned.temperature ≈
                  report.pressure*report.unburned.volume rtol=1e-14
        end
    end

    # Calorically perfect gas with a rigid volume:
    # p = p0 + (gamma - 1) * heat_release * m * x_b / V.
    for t in (0.001, 0.002, 0.003, duration)
        solution = solve_two_zone_burn(rigid, (0.0, t); integrator=two_zone_test_rk4)
        report = two_zone_burn_diagnostics(rigid, last(solution.u), t)
        x = fitted_fraction*(-expm1(-5*(t/duration)^3))/(-expm1(-5))
        pressure = p0 + (gamma-1)*mass*heat_release*x/volume
        T_u = temperature*(pressure/p0)^((gamma-1)/gamma)
        T_b = (pressure*volume/(mass*gas_constant)-(1-x)*T_u)/x
        @test report.burned_fraction ≈ x atol=1e-11
        @test report.pressure ≈ pressure atol=1e-5
        @test report.unburned.temperature ≈ T_u atol=1e-8
        @test report.burned.temperature ≈ T_b atol=1e-8
        @test report.work_output == 0.0
        check_balances(report)
    end

    # V increases linearly; solving the pressure-form energy equation gives
    # p = p0*r^gamma + (gamma-1)*Q*(1-r^gamma)/(gamma*(V-V0)).
    slope = 0.20*volume/duration
    expanding_volume(t) = (volume+slope*t, slope)
    burn_rate = fitted_fraction/duration
    expanding = PrescribedBurnTwoZone(; inputs..., volume=expanding_volume, burn_rate)
    for t in (0.001, 0.002, 0.003, duration)
        solution = solve_two_zone_burn(expanding, (0.0, t); integrator=two_zone_test_rk4)
        report = two_zone_burn_diagnostics(expanding, last(solution.u), t)
        V = volume+slope*t
        x = burn_rate*t
        pressure = p0*(volume/V)^gamma +
                   (gamma-1)*mass*heat_release*x*(1-(volume/V)^gamma)/(gamma*(V-volume))
        T_u = temperature*(pressure/p0)^((gamma-1)/gamma)
        T_b = (pressure*V/(mass*gas_constant)-(1-x)*T_u)/x
        @test report.burned_fraction ≈ x atol=1e-12
        @test report.pressure ≈ pressure atol=1e-5
        @test report.unburned.temperature ≈ T_u atol=1e-8
        @test report.burned.temperature ≈ T_b atol=1e-8
        @test report.work_output > 0
        check_balances(report)
    end

    checkpoint = 0.0013
    first_part = solve_two_zone_burn(expanding, (0.0, checkpoint); integrator=two_zone_test_rk4)
    restart = last(first_part.u)
    saved = copy(restart)
    second_part = solve_two_zone_burn(expanding, (checkpoint, duration);
                                      integrator=two_zone_test_rk4, initial_state=restart)
    whole = solve_two_zone_burn(expanding, (0.0, duration); integrator=two_zone_test_rk4)
    @test restart == saved
    @test last(second_part.u) ≈ last(whole.u) rtol=1e-12
    @test_throws ArgumentError two_zone_burn_problem(expanding, (checkpoint, duration))

    # Work and thermal state change sign correctly on a motored stroke.
    for delta in (-slope, slope)
        motored = PrescribedBurnTwoZone(; inputs..., volume=t -> (volume+delta*t, delta),
                                        burn_rate=0.0)
        solution = solve_two_zone_burn(motored, (0.0, duration); integrator=two_zone_test_rk4)
        report = two_zone_burn_diagnostics(motored, last(solution.u), duration)
        @test report.pressure ≈ p0*(volume/(volume+delta*duration))^gamma rtol=1e-14
        @test report.unburned.temperature ≈ temperature*(volume/(volume+delta*duration))^(gamma-1)
        @test report.burned.temperature === nothing
        @test report.heat_input == 0
        @test sign(report.work_output) == sign(delta)
        check_balances(report)
    end

    # The volume/rate consistency can be checked by the independent work state.
    wrong_rate = PrescribedBurnTwoZone(; inputs..., volume=t -> (volume+slope*t, 0.0), burn_rate=0.0)
    inconsistent = solve_two_zone_burn(wrong_rate, (0.0, duration); integrator=two_zone_test_rk4)
    @test abs(two_zone_burn_diagnostics(wrong_rate, last(inconsistent.u), duration).energy_residual) > 1

    # A representable, positive newborn zone must retain its finite temperature
    # even when direct subtraction of the zone volumes would be rounded to zero.
    trace = 1e-24
    eta_trace = (gamma-1)*heat_release/(gas_constant*temperature)*trace
    newborn = two_zone_burn_diagnostics(rigid, [trace, eta_trace, 0.0])
    @test newborn.burned.volume > 0
    @test newborn.burned.temperature ≈ temperature+(gamma-1)*heat_release/(gamma*gas_constant)
    @test newborn.burned.mass == mass*trace
    fully_burned = two_zone_burn_diagnostics(rigid,
        [1.0, (gamma-1)*heat_release/(gas_constant*temperature), 0.0])
    @test fully_burned.unburned.temperature === nothing
    @test fully_burned.unburned.mass == 0
    @test fully_burned.unburned.volume == 0
    check_balances(fully_burned)

    full_burn_rate(t) = 0 <= t < duration ? 6*(t/duration)*(1-t/duration)/duration : 0.0
    complete = PrescribedBurnTwoZone(; inputs..., volume, burn_rate=full_burn_rate)
    completed = solve_two_zone_burn(complete, (0.0, duration); integrator=two_zone_test_rk4)
    completed_state = last(completed.u)
    completed_report = two_zone_burn_diagnostics(complete, completed_state, duration)
    @test completed_report.burned_fraction ≈ 1.0 atol=1e-13
    @test completed_report.burned.temperature ≈ temperature+(gamma-1)*heat_release/gas_constant
    coasting = solve_two_zone_burn(complete, (duration, 2duration); integrator=two_zone_test_rk4,
                                   initial_state=completed_state)
    @test last(coasting.u) == completed_state
    check_balances(two_zone_burn_diagnostics(complete, last(coasting.u), 2duration))

    problem = two_zone_burn_problem(expanding, (0.0, duration); initial_state=[0.2,0.3,0.4])
    du, perturbed, J = zeros(3), zeros(3), zeros(3,3)
    jwalk, h = [0.3, 1.3, 0.1], 1e-6
    problem.f(du, problem.u0, problem.p, 0.002)
    problem.f(perturbed, problem.u0+h*jwalk, problem.p, 0.002)
    problem.jac(J, problem.u0, problem.p, 0.002)
    @test J*jwalk ≈ (perturbed-du)/h rtol=1e-8
    @test !problem.isoutofdomain([1+eps(), 0.3, 0.4], nothing, 0.002)
    @test problem.isoutofdomain([1.001, 0.3, 0.4], nothing, 0.002)
    @test problem.isoutofdomain([0.0, 0.3, 0.4], nothing, 0.002)
    @test_throws ArgumentError PrescribedBurnTwoZone(; inputs..., gamma=1.0,
                                                     volume, burn_rate=0.0)
    reverse = PrescribedBurnTwoZone(; inputs..., volume, burn_rate=-1.0)
    invalid_problem = two_zone_burn_problem(reverse, (0.0, duration))
    @test_throws DomainError invalid_problem.f(du, invalid_problem.u0, nothing, 0.0)
end

@testset "Spherical flame ignition and source" begin
    V0, mass, T0, R, gamma = 35e-6, 0.14e-3, 700.0, 287.05, 1.4
    p0 = 803740.0
    seed_radius = 1.5e-3
    seed_fraction = (4π/3)*seed_radius^3/V0
    inputs = (; mass, gas_constant=R, gamma, temperature=T0, seed_fraction,
               wall_distance=4.2e-3)
    rigid = SphericalFlameTwoZone(; inputs..., volume=V0, heat_release=0,
                                   spark_energy=0, burning_speed=0.6)
    initial = two_zone_burn_state(rigid)
    @test initial == [seed_fraction, 0, 0]
    @test initial !== two_zone_burn_state(rigid)
    start = two_zone_burn_diagnostics(rigid, initial)
    @test start.front_radius ≈ seed_radius rtol=1e-14
    @test start.wall_clearance ≈ inputs.wall_distance-seed_radius
    @test start.energy_residual ≈ 0 atol=1e-12

    # Exact rigid trajectory: r = r_seed + S_L * (t - t_start).
    sol = solve_two_zone_burn(rigid, (0.0, 0.002); integrator=two_zone_test_rk4)
    stop = two_zone_burn_diagnostics(rigid, last(sol.u), last(sol.t))
    @test stop.front_radius ≈ 2.7e-3 atol=1e-12
    @test stop.pressure ≈ p0 rtol=1e-14
    @test stop.burned_fraction ≈ (4π/3)*(2.7e-3)^3/V0 atol=1e-12
    problem = two_zone_burn_problem(rigid, (0.0, 0.002))
    du = zeros(3)
    problem.f(du, problem.u0, problem.p, 0.0)
    @test du[1] ≈ 4π*seed_radius^2*0.6/V0 rtol=1e-14
    @test du[2:3] == [0, 0]

    heat_release, spark_energy = 1.1e6, 0.004
    sampled = Tuple{Float64,Float64}[]
    checked_speed(T, p) = (push!(sampled, (T,p)); 0.6)
    heated = SphericalFlameTwoZone(; inputs..., volume=V0, start_time=1.0,
                                   heat_release, spark_energy, burning_speed=checked_speed)
    start = two_zone_burn_diagnostics(heated, two_zone_burn_state(heated))
    expected_heat = spark_energy + heat_release*mass*seed_fraction
    @test isempty(sampled)
    @test start.pressure ≈ p0 + (gamma-1)*expected_heat/V0 rtol=1e-14
    @test start.front_radius ≈ 2.0790474954e-3 atol=1e-12
    @test start.spark_energy == spark_energy
    @test start.chemical_heat_input ≈ heat_release*mass*seed_fraction
    @test start.heat_input ≈ expected_heat
    @test abs(start.energy_residual) < 1e-12
    first_part = solve_two_zone_burn(heated, (1.0, 1.0005); integrator=two_zone_test_rk4)
    @test first(sampled)[1] ≈ T0*(start.pressure/p0)^((gamma-1)/gamma)
    @test first(sampled)[2] ≈ start.pressure
    @test last(sampled)[1] > first(sampled)[1]
    checkpoint = copy(last(first_part.u))
    second_part = solve_two_zone_burn(heated, (1.0005, 1.001); integrator=two_zone_test_rk4,
                                      initial_state=last(first_part.u))
    whole = solve_two_zone_burn(heated, (1.0, 1.001); integrator=two_zone_test_rk4)
    @test checkpoint == last(first_part.u)
    @test last(second_part.u) ≈ last(whole.u) rtol=1e-10
    @test abs(two_zone_burn_diagnostics(heated, last(whole.u), last(whole.t)).energy_residual) < 1e-12

    @test_throws ArgumentError SphericalFlameTwoZone(; inputs..., seed_fraction=0, volume=V0,
                                                      heat_release, spark_energy, burning_speed=0.6)
    @test_throws ArgumentError SphericalFlameTwoZone(; inputs..., volume=V0, heat_release,
                                                      spark_energy=-0.1, burning_speed=0.6)
    @test_throws ArgumentError SphericalFlameTwoZone(; inputs..., wall_distance=2e-3,
                                                      volume=V0, heat_release, spark_energy, burning_speed=0)
    @test_throws DomainError SphericalFlameTwoZone(; inputs..., volume=V0, heat_release,
                                                    spark_energy, burning_speed=NaN)
    @test_throws DomainError SphericalFlameTwoZone(; inputs..., wall_distance=1.0,
                                                    volume=V0, heat_release, spark_energy, burning_speed=0)
    invalid = SphericalFlameTwoZone(; inputs..., volume=V0, heat_release, spark_energy,
                                     burning_speed=(T,p) -> -1.0)
    invalid_problem = two_zone_burn_problem(invalid, (0.0, 0.002))
    @test_throws DomainError invalid_problem.f(du, invalid_problem.u0, nothing, 0.0)
    @test_throws ArgumentError two_zone_burn_problem(heated, (1.0, 1.001);
                                                    initial_state=[0.001, 0.002, 0.0])
    @test_throws ArgumentError two_zone_burn_problem(heated, (1.1, 1.2))
    @test_throws ArgumentError two_zone_burn_problem(heated, (1.1, 1.2); initial_state=zeros(3))
    postwall = copy(problem.u0)
    postwall[1] = 0.02
    @test problem.wall_clearance(postwall, nothing, 0.001) < 0
    @test_throws ArgumentError two_zone_burn_problem(rigid, (0.002, 0.006); initial_state=postwall)
end

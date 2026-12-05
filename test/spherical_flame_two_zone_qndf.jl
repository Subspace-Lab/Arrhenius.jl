# Optional: julia --project=example/reactors test/spherical_flame_two_zone_qndf.jl
using Arrhenius, LinearAlgebra, Test
include(joinpath(@__DIR__, "..", "example", "reactors", "network_solver.jl"))

@testset "Native QNDF spherical front and wall contact" begin
    V0, mass, T0, R, gamma = 35e-6, 0.14e-3, 700.0, 287.05, 1.4
    p0 = 803740.0
    r0, wall, speed, lambda = 1.5e-3, 4.2e-3, 0.6, 20.0
    x0 = (4π/3)*r0^3/V0
    inputs = (; mass, gas_constant=R, gamma, temperature=T0, seed_fraction=x0, wall_distance=wall)
    function expanding(t)
        a = 1 + lambda*t
        return (V0*a^3, 3lambda*V0*a^2)
    end
    # Isentropic expansion gives speed/(1+lambda*t) from this fresh-state
    # callback. Thus the lab radius is r0*(1+lambda*t) + speed*t.
    state_speed(T, p) = speed*(T/T0)^(1/(6*(gamma-1)))*(p/p0)^(1/(6gamma))
    cases = ((label="Rigid equal-density", volume=V0, heat_release=0, spark=0,
              speed, time=0.0045, pressure=p0, fraction=0.008866831105),
             (label="Expanding equal-density", volume=expanding, heat_release=0, spark=0,
              speed, time=0.0041277354010, pressure=576004.928647697, fraction=0.006989061738),
             (label="Expanding spark", volume=expanding, heat_release=0, spark=0.004,
              speed, time=0.0040500383865, pressure=579523.528838105, fraction=0.006978904543),
             (label="Rigid heated spark", volume=V0, heat_release=1.1e6, spark=0.004,
              speed, time=0.0013829471866, pressure=809881.245009569, fraction=0.003463369729),
             (label="Fresh-state callback", volume=expanding, heat_release=0, spark=0,
              speed=state_speed, time=(wall-r0)/(lambda*r0+speed),
              pressure=p0/(1+lambda*(wall-r0)/(lambda*r0+speed))^(3gamma),
              fraction=(4π/3)*wall^3/(V0*(1+lambda*(wall-r0)/(lambda*r0+speed))^3)))
    for case in cases
        cylinder = SphericalFlameTwoZone(; inputs..., case.volume, case.heat_release,
                                          spark_energy=case.spark, burning_speed=case.speed)
        solution = solve_two_zone_burn(cylinder, (0.0, 0.006); integrator=native_network_bdf,
                                       reltol=1e-9, abstol=1e-11)
        t = last(solution.t)
        props = two_zone_burn_diagnostics(cylinder, last(solution.u), t)
        @test solution.retcode == SciMLBase.ReturnCode.Terminated
        @test t ≈ case.time atol=1e-7
        @test props.front_radius ≈ wall atol=1e-9
        @test props.pressure ≈ case.pressure atol=0.05
        @test props.burned_fraction ≈ case.fraction atol=1e-7
        @test abs(props.energy_residual) < 2e-6
        @test props.burned.mass + props.unburned.mass ≈ mass rtol=1e-14
        @test props.burned.volume + props.unburned.volume ≈ props.volume rtol=1e-14
        @test all(zip(solution.t, solution.u)) do (time, state)
            two_zone_burn_diagnostics(cylinder, state, time).wall_clearance >= -1e-9
        end
        @info case.label t props.pressure props.burned_fraction props.front_radius props.energy_residual
    end

    # A stationary kernel can still contact a wall moving toward it.
    moving = SphericalFlameTwoZone(; inputs..., volume=V0, heat_release=0,
                                    spark_energy=0, burning_speed=(T,p) -> 0.0,
                                    wall_distance=t -> 0.004-2t)
    solution = solve_two_zone_burn(moving, (0.0, 0.0017); integrator=native_network_bdf,
                                   reltol=1e-9, abstol=1e-11)
    @test solution.retcode == SciMLBase.ReturnCode.Terminated
    @test last(solution.t) ≈ (0.004-r0)/2 atol=1e-10
    @test last(solution.u) == two_zone_burn_state(moving)

    # A pre-contact requested interval reaches its regular endpoint.
    trial = SphericalFlameTwoZone(; inputs..., volume=V0, heat_release=0,
                                   spark_energy=0, burning_speed=speed)
    partial = solve_two_zone_burn(trial, (0.0, 0.001); integrator=native_network_bdf,
                                  reltol=1e-9, abstol=1e-11)
    @test partial.retcode == SciMLBase.ReturnCode.Success
    @test last(partial.t) == 0.001
end

@testset "Converged FreeFlame speed handoff" begin
    gas = CreateSolution(joinpath(@__DIR__, "..", "mechanism", "h2o2.yaml"))
    X = mole_fractions(gas, "H2:1.1,O2:1,AR:5")
    X_ash = mole_fractions(gas, "H2O:1.1,O2:0.45,AR:5")
    T, P, V = 300.0, one_atm, 35e-6
    molecular_weight(x) = dot(gas.MW, x)
    Y(x) = x .* gas.MW ./ molecular_weight(x)
    # Fixed-composition product/fresh internal-energy difference at 300 K.
    specific_internal_energy(x) = dot(x,get_U(get_H(gas,T,Y(x),x),T))/molecular_weight(x)
    Q = specific_internal_energy(X)-specific_internal_energy(X_ash)
    gas_constant = R/molecular_weight(X)
    cp = Arrhenius.cal_cpmass_mean(gas, T, P, X)
    gamma = cp/(cp-gas_constant)
    inputs = (; mass=P*V/(gas_constant*T), volume=V, gas_constant, gamma,
                temperature=T, heat_release=Q, spark_energy=2e-4,
                seed_fraction=(4π/3)*(2e-3)^3/V, wall_distance=4.2e-3)

    kernel = SphericalFlameTwoZone(; inputs..., burning_speed=0)
    ignited = two_zone_burn_diagnostics(kernel, two_zone_burn_state(kernel), 0.0)
    T_u, p = ignited.unburned.temperature, ignited.pressure
    flame = FreeFlame(gas; T=T_u, P=p, X)
    Arrhenius.solve!(flame)
    @test flame.converged
    # Freeze the inlet-relative speed for this sub-percent pressure change.
    S_L = flame_speed(flame)
    @test 0.68 < S_L < 0.74
    @test S_L == velocity(flame)[1]
    st = solver_stats(flame)
    counts = (; st.grids, st.jacobians, st.newton_calls, st.newton_iterations, st.residual_evals,
              st.time_steps, st.time_step_failures, st.steady_failures, st.regrids)
    @info "Planar fresh-gas speed at the post-spark inlet state" T_u p Q gamma S_L counts

    early_flame = SphericalFlameTwoZone(; inputs..., burning_speed=S_L)
    problem = two_zone_burn_problem(early_flame, (0.0, 150e-6))
    du = zeros(3)
    problem.f(du, problem.u0, problem.p, 0.0)
    front_mass_flow = inputs.mass*du[1]
    expected_flux = p/(gas_constant*T_u)*S_L
    @test front_mass_flow ≈ 4π*ignited.front_radius^2*expected_flux rtol=1e-12
    solution = solve_two_zone_burn(early_flame, (0.0, 150e-6); integrator=native_network_bdf,
                                   reltol=1e-9, abstol=1e-11)
    result = two_zone_burn_diagnostics(early_flame, last(solution.u), last(solution.t))
    @test solution.retcode == SciMLBase.ReturnCode.Terminated
    @test 0 < last(solution.t) < 150e-6
    @test abs(result.energy_residual) < 1e-8
    @test ignited.front_radius < result.front_radius
    @test result.front_radius ≈ inputs.wall_distance atol=1e-9
    @test 0 < (result.pressure-p)/p < 0.01
    contact = (; time=last(solution.t), radius=result.front_radius, result.pressure,
                result.burned_fraction, result.energy_residual)
    @info "FreeFlame speed handed to the spherical front" front_mass_flow initial_radius=ignited.front_radius contact
end

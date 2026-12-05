using Arrhenius
using LinearAlgebra
using NPZ
using Test

function depositing_flow_fixture(directory)
    gas_path = joinpath(directory, "reactor-gas.yaml")
    write(gas_path, """
    phases:
    - name: gas
      thermo: ideal-gas
      elements: [C, H, Ar]
      species: [CH4, H2, AR]
    species:
    - name: CH4
      composition: {C: 1, H: 4}
      thermo: {model: constant-cp, cp0: 40000 J/kmol/K}
    - name: H2
      composition: {H: 2}
      thermo: {model: constant-cp, cp0: 29000 J/kmol/K}
    - name: AR
      composition: {Ar: 1}
      thermo: {model: constant-cp, cp0: 20800 J/kmol/K}
    """)
    gas = CreateSolution(gas_path)
    function surface_fixture(rate)
        bytes(value) = collect(codeunits(value))
        coefficients = zeros(5, 15)
        coefficients[:, 1] .= 298.15
        elemental = hcat(zeros(length(gas.elements)), gas.ele_matrix,
            Float64.(gas.elements .== "C"))
        path = joinpath(directory, "wall.npz")
        # CH4 + site -> C(s) + 2 H2 + site at a prescribed zero-order rate.
        npzwrite(path, Dict{String,Any}(
            "surface_format_utf8"=>bytes("arrhenius-surface-v1"),
            "phase_name_utf8"=>bytes("synthetic-depositing-wall"),
            "gas_file_utf8"=>bytes(basename(gas_path)),
            "species_names_utf8"=>bytes("site\nCH4\nH2\nAR\nC(s)"),
            "element_names_utf8"=>bytes(join(gas.elements, '\n')),
            "n_surface"=>[1], "n_gas"=>[3], "site_density"=>[2e-5],
            "site_sizes"=>[1.0], "molecular_weights"=>vcat([1.0], gas.MW, [12.011]),
            "elemental_matrix"=>elemental,
            "reactants"=>reshape([1.0, 1.0, 0.0, 0.0, 0.0], 5, 1),
            "products"=>reshape([1.0, 0.0, 2.0, 0.0, 1.0], 5, 1),
            "orders"=>zeros(5, 1), "arrhenius"=>[rate 0.0 0.0], "reversible"=>[false],
            "coverage_a"=>zeros(1, 1), "coverage_m"=>zeros(1, 1),
            "coverage_energy"=>zeros(1, 1, 4), "sticking_species"=>[0],
            "sticking_order"=>[0.0], "sticking_factor"=>[0.0], "motz_wise"=>[false],
            "thermo_type"=>fill(2, 5), "thermo_coefficients"=>coefficients,
            "reference_pressure"=>fill(one_atm, 5), "bulk_molar_volumes"=>[0.006],
            "initial_coverages"=>[1.0], "initial_mole_fractions"=>[0.1, 0.1, 0.8],
            "initial_temperature"=>[1000.0], "initial_pressure"=>[1e5]))
        return SurfaceMechanism(path)
    end
    return gas, surface_fixture
end

function integrate_depositing_flow_test(problem)
    # The manufactured wall has one inert site with exact coverage 1.
    # Its sole algebraic RHS row remains zero throughout the integration.
    u = copy(problem.u0)
    z0, z1 = problem.tspan
    steps = 16
    dz = (z1-z0)/steps
    k1, k2, k3, k4 = (similar(u) for _ in 1:4)
    for i in 0:steps-1
        z = z0+i*dz
        problem.f(k1, u, nothing, z)
        problem.f(k2, u+(dz/2)*k1, nothing, z+dz/2)
        problem.f(k3, u+(dz/2)*k2, nothing, z+dz/2)
        problem.f(k4, u+dz*k3, nothing, z+dz)
        u .+= (dz/6)*(k1+2k2+2k3+k4)
    end
    return u
end

@testset "Gas-to-solid mass balance in surface plug flow" begin
    mktempdir() do directory
        gas, surface_fixture = depositing_flow_fixture(directory)
        temperature, pressure, speed = 1000.0, 1e5, 30.0
        area, surface_area_per_length = 1e-4, 0.04
        mole_fractions = [0.1, 0.1, 0.8]
        gas_constant = 8314.46261815324 # J/(kmol K)
        inlet_molar_flow = (pressure*speed*area/(gas_constant*temperature)).*mole_fractions
        inlet_gas_flow = dot(gas.MW, inlet_molar_flow)
        momentum = pressure+inlet_gas_flow*speed/area
        rate = 3.608170651281781e-5
        flow_for_rate(value) = SurfaceFlowReactor(surface_fixture(value); gas, temperature, pressure,
            mole_fractions, area, mass_flow_rate=inlet_gas_flow, surface_area_per_length)
        flow = flow_for_rate(rate)
        @test flow.mass_flux ≈ inlet_gas_flow/area
        @test gas.MW[1]-2gas.MW[2] ≈ 12.011
        for z in (0.25, 0.5)
            extent = rate*surface_area_per_length*z
            expected_moles = inlet_molar_flow+extent*[-1.0, 2.0, 0.0]
            expected_flux = dot(gas.MW, expected_moles)/area
            expected_MW = dot(gas.MW, expected_moles)/sum(expected_moles)
            expected_pressure = (momentum+sqrt(momentum^2-
                4expected_flux^2*gas_constant*temperature/expected_MW))/2
            solution = solve_surface_flow(flow, z; integrator=integrate_depositing_flow_test,
                coverage_integrator=identity, initial_coverages=[1.0])
            report = surface_flow_diagnostics(flow, solution)
            @test report.species_molar_flux*area ≈ expected_moles rtol=2e-6
            @test report.mass_flux ≈ expected_flux rtol=2e-6
            @test report.pressure ≈ expected_pressure atol=0.01
            @test report.pressure+report.density*report.speed^2 ≈ momentum rtol=1e-8
            @test report.mass_flux*area+12.011extent ≈ inlet_gas_flow rtol=1e-8
            expected_elements = gas.ele_matrix*inlet_molar_flow
            deposited_elements = extent*Float64.(gas.elements .== "C")
            @test report.elemental_flux*area+deposited_elements ≈ expected_elements rtol=1e-8
            @test report.bulk_species_names == ["C(s)"]
            @test only(report.bulk_molar_flux) ≈ rate
            @test only(report.bulk_growth_rate) ≈ rate*0.006
            @test report.coverage_sum == 1.0
            @test report.stationary_relative_residual == 0.0
        end
        problem = surface_flow_problem(flow, 0.5; initial_coverages=[1.0])
        @test diag(problem.mass_matrix) == [1.0, 1.0, 1.0, 0.0, 1.0]
        @test problem.isoutofdomain(vcat(problem.u0[1:end-1], 0.0), nothing, 0.0)
        u = problem.u0
        f, plus, minus = similar(u), similar(u), similar(u)
        direction = 0.1u.*cos.(eachindex(u))
        h = 1e-5
        J = zeros(5, 5)
        problem.jac(J, u, nothing, 0.0)
        problem.f(plus, u+h*direction, nothing, 0.0)
        problem.f(minus, u-h*direction, nothing, 0.0)
        @test J*direction ≈ (plus-minus)/(2h) rtol=2e-6
        problem.f(f, u, nothing, 0.0)
        @test f[end] ≈ -12.011rate*surface_area_per_length/area rtol=1e-12

        inert = flow_for_rate(0.0)
        u_inert = solve_surface_flow(inert, 0.5; integrator=integrate_depositing_flow_test,
            coverage_integrator=identity, initial_coverages=[1.0])
        inert_report = surface_flow_diagnostics(inert, u_inert)
        @test inert_report.pressure ≈ pressure
        @test inert_report.mass_flux == inert.mass_flux
        @test only(inert_report.bulk_molar_flux) == 0.0
        @test_throws ArgumentError surface_reactor_chain(flow, 0.5; integrator=identity)

        # Positive composition and mass-flux perturbations can cross the sonic
        # limit even when the unperturbed inlet is still strictly subsonic.
        for (composition, ratio) in ((mole_fractions, 0.999), ([0.1, 0.0, 0.9], 0.999999))
            mixture_weight = dot(gas.MW, composition)
            critical_flux = pressure/sqrt(Arrhenius.R*temperature/mixture_weight)
            near_sonic = SurfaceFlowReactor(surface_fixture(rate); gas, temperature, pressure,
                mole_fractions=composition, area, mass_flow_rate=area*ratio*critical_flux,
                surface_area_per_length)
            near_problem = surface_flow_problem(near_sonic, 0.5; initial_coverages=[1.0])
            near_problem.jac(J, near_problem.u0, nothing, 0.0)
            @test all(isfinite, J)
        end
    end
end

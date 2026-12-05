using Arrhenius
using NPZ
using Test

# Manufactured saturated surface with no coverages other than the inert site.
# 2 H2(g) + site -> H-film-A + 3 H-film-B + site, first order in H2.
function deposition_fixture(path, gas, rate_constant; etching=false)
    bytes(value) = collect(codeunits(value))
    reactants = [1.0, 2.0, 0.0, 0.0]
    products = [1.0, 0.0, 1.0, 3.0]
    orders = [0.0, 1.0, 0.0, 0.0]
    if etching
        reactants, products = products, reactants
        orders = zeros(4)
    end
    coefficients = zeros(4, 15)
    coefficients[:, 1] .= 298.15
    npzwrite(path, Dict{String,Any}(
        "surface_format_utf8"=>bytes("arrhenius-surface-v1"),
        "phase_name_utf8"=>bytes("synthetic-deposition"),
        "species_names_utf8"=>bytes("site\nH2\nH-film-A\nH-film-B"),
        "element_names_utf8"=>bytes("H"),
        "n_surface"=>[1], "n_gas"=>[1], "site_density"=>[2e-5], "site_sizes"=>[1.0],
        "molecular_weights"=>[1.0, only(gas.MW), only(gas.MW)/2, only(gas.MW)/2],
        "elemental_matrix"=>[0.0 2.0 1.0 1.0],
        "reactants"=>reshape(reactants, 4, 1), "products"=>reshape(products, 4, 1),
        "orders"=>reshape(orders, 4, 1), "arrhenius"=>[rate_constant 0.0 0.0],
        "reversible"=>[false], "coverage_a"=>zeros(1, 1), "coverage_m"=>zeros(1, 1),
        "coverage_energy"=>zeros(1, 1, 4), "sticking_species"=>[0], "sticking_order"=>[0.0],
        "sticking_factor"=>[0.0], "motz_wise"=>[false], "thermo_type"=>fill(2, 4),
        "thermo_coefficients"=>coefficients, "reference_pressure"=>fill(one_atm, 4),
        "bulk_molar_volumes"=>[0.01, 0.02],
        "initial_coverages"=>[1.0], "initial_mole_fractions"=>[1.0],
        "initial_temperature"=>[350.0], "initial_pressure"=>[one_atm]))
    return SurfaceMechanism(path)
end

# A fixed-step integrator for this smooth analytic test, called through solve_catalytic.
function integrate_deposition_test(p; steps)
    u = copy(p.u0)
    start, stop = p.tspan
    dt = (stop-start)/steps
    k1, k2, k3, k4 = (similar(u) for _ in 1:4)
    for i in 0:steps-1
        t = start+i*dt
        p.f(k1, u, p.p, t)
        p.f(k2, u+(dt/2)*k1, p.p, t+dt/2)
        p.f(k3, u+(dt/2)*k2, p.p, t+dt/2)
        p.f(k4, u+dt*k3, p.p, t+dt)
        u .+= (dt/6)*(k1+2k2+2k3+k4)
    end
    return u
end

@testset "Signed film deposition diagnostics" begin
    mktempdir() do directory
        gas_path = joinpath(directory, "film-gas.yaml")
        write(gas_path, """
        phases:
        - name: gas
          thermo: ideal-gas
          elements: [H]
          species: [H2]
        species:
        - name: H2
          composition: {H: 2}
          thermo: {model: constant-cp, cp0: 29000 J/kmol/K}
        """)
        gas = CreateSolution(gas_path)
        volume, temperature = 0.1, 350.0
        reactor = WellStirredReactor(gas; volume, temperature, pressure=one_atm,
            mole_fractions=[1.0], energy=:isothermal, chemistry=false)
        network = ReactorNetwork((cell=reactor,))
        areas, constants = (0.2, 0.4, 0.3), (0.2, 0.05, 0.0)
        surfaces = map(areas, constants) do area, constant
            mechanism = deposition_fixture(joinpath(directory, "film.npz"), gas, constant)
            ReactorSurface(:cell, mechanism; area)
        end
        model = CatalyticNetwork(network; surfaces)
        rhs = catalytic_rhs(model)
        u0 = catalytic_state(model)
        t = 1.5
        initial_moles = one_atm*volume/(Arrhenius.R*temperature)
        lambda = 2sum(areas .* constants)/volume
        remaining = initial_moles*exp(-lambda*t)
        removed = initial_moles-remaining
        initial = catalytic_deposition(rhs, u0)
        @test all(surface -> all(film -> iszero(film.amount), surface.bulk), initial)
        @test initial[1].bulk[1].molar_flux ≈ constants[1]*initial_moles/volume
        u = solve_catalytic(model, (0.0, t); integrator=integrate_deposition_test, steps=100)
        film_report = catalytic_deposition(model, u, t)
        @test film_report == catalytic_deposition(rhs, u, t)
        @test length(film_report) == 3
        @test only(gas.MW)*remaining ≈ u[1] rtol=1e-8
        for (i, report) in enumerate(film_report)
            @test report.node === :cell
            @test report.area == areas[i]
            @test [film.name for film in report.bulk] == ["H-film-A", "H-film-B"]
            for (film, yield, molar_volume) in zip(report.bulk, (1, 3), (0.01, 0.02))
                expected_amount = yield*removed*areas[i]*constants[i]/(volume*lambda)
                expected_flux = yield*constants[i]*remaining/volume
                @test film.amount ≈ expected_amount rtol=1e-8
                @test film.molar_flux ≈ expected_flux rtol=1e-8
                @test film.thickness_change ≈ (expected_amount/areas[i])*molar_volume rtol=1e-8
                @test film.growth_rate ≈ expected_flux*molar_volume rtol=1e-8
            end
        end
        conservation = catalytic_diagnostics(model, u, t)
        @test abs(conservation.mass_rate) < 1e-15
        @test maximum(abs, conservation.element_rates) < 1e-15
        @test sum(film.amount for surface in film_report for film in surface.bulk) ≈ 2removed rtol=1e-8
        @test_throws DimensionMismatch catalytic_deposition(rhs, u0[1:end-1])

        etch = deposition_fixture(joinpath(directory, "etch.npz"), gas, 0.001; etching=true)
        etching = CatalyticNetwork(network; surfaces=(ReactorSurface(:cell, etch; area=0.5),))
        u_etch = solve_catalytic(etching, (0.0, 0.25); integrator=integrate_deposition_test, steps=10)
        etched = only(catalytic_deposition(etching, u_etch)).bulk
        @test etched[1].amount ≈ -0.000125
        @test etched[1].molar_flux ≈ -0.001
        @test etched[1].thickness_change ≈ -2.5e-6
        @test etched[2].amount ≈ -0.000375
        @test etched[2].growth_rate ≈ -6e-5
    end
end

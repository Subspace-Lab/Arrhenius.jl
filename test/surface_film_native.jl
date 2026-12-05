using Arrhenius, NPZ, Test

# Synthetic CH4 + site → C(s) + 2H2 + site, with a second inert coverage
# and Ar as the gas balancing species. Reverse stoichiometry models etching.
function film_surface_fixture(path; rate=0.02, order=1.0, etching=false, bulk=0.01)
    bytes(s) = collect(codeunits(s))
    reactants = reshape([1., 0., 1., 0., 0., 0.], 6, 1)
    products = reshape([1., 0., 0., 2., 0., 1.], 6, 1)
    etching && ((reactants, products) = (products, reactants))
    orders = reshape([1., 0., order, 0., 0., 0.], 6, 1)
    thermo = zeros(6, 15)
    thermo[:, 1] .= 298.15
    site_density = 2e-5
    target_fraction = bulk * (8.31446261815324 * 900) / 101325

    npzwrite(path, Dict{String,Any}(
        "surface_format_utf8"=>bytes("arrhenius-surface-v1"),
        "phase_name_utf8"=>bytes("synthetic deposition"),
        "species_names_utf8"=>bytes("PT\nINACTIVE\nCH4\nH2\nAr\nC(s)"),
        "element_names_utf8"=>bytes("Pt\nC\nH\nAr"),
        "n_surface"=>[2], "n_gas"=>[3], "site_density"=>[site_density],
        "site_sizes"=>[1., 1.], "molecular_weights"=>[195.084, 195.084, 16.043, 2.016, 39.95, 12.011],
        "elemental_matrix"=>[1. 1. 0. 0. 0. 0.; 0. 0. 1. 0. 0. 1.; 0. 0. 4. 2. 0. 0.; 0. 0. 0. 0. 1. 0.],
        "reactants"=>reactants, "products"=>products, "orders"=>orders,
        "arrhenius"=>reshape([rate * 1000^(order-1) / site_density, 0., 0.], 1, 3),
        "reversible"=>[false], "coverage_a"=>zeros(1, 2), "coverage_m"=>zeros(1, 2),
        "coverage_energy"=>zeros(1, 2, 4), "sticking_species"=>[0], "sticking_order"=>[0.],
        "sticking_factor"=>[0.], "motz_wise"=>[false], "thermo_type"=>fill(2, 6),
        "thermo_coefficients"=>thermo, "reference_pressure"=>fill(101325., 6),
        "bulk_molar_volumes"=>[0.0053], "initial_coverages"=>[1., 0.],
        "initial_mole_fractions"=>[target_fraction, 0.1, 0.9-target_fraction],
        "initial_temperature"=>[1000.], "initial_pressure"=>[101325.]))
    return IdealSurface(SurfaceMechanism(path); gas_temperature=900.)
end

@testset "Transport-limited dilute deposition" begin
    mktempdir() do directory
        path = joinpath(directory, "film.npz")
        # Independently frozen Robin channel eigenmode and finite-Sc rotating disk.
        # Each test uses the supplied k_m at its specified bulk concentration.
        for (km, bulk, wall_reference, flux_reference) in (
            (0.027599644099847637, 0.0045786582044212015, 0.002654837851976231, 5.309675703952462e-5),
            (0.015347635748618985, 0.01, 0.00434191295218906, 8.68382590437812e-5),
            (0.004392654290983271, 0.01, 0.0018008102925506603, 3.6016205851013205e-5),
        )
            surface = film_surface_fixture(path; bulk)
            bulk_fractions = copy(surface.mole_fractions)
            result = solve_surface_film(surface, "CH4"; carrier="Ar", mass_transfer_coefficient=km)
            @test result.bulk_concentration_mol_m3 ≈ bulk rtol=1e-13
            @test result.wall_concentration_mol_m3 ≈ wall_reference rtol=1e-3
            @test result.film_flux_mol_m2_s ≈ flux_reference rtol=1e-3
            @test result.balance_relative_residual <= 1e-8
            @test result.gas_production_mol_m2_s ≈ -result.film_flux_mol_m2_s rtol=1e-8
            @test result.bulk_species == ["C(s)"]
            @test only(result.bulk_rates_mol_m2_s) ≈ result.film_flux_mol_m2_s rtol=1e-8
            @test only(result.bulk_growth_rates_m_s) ≈ flux_reference * 0.0053 / 1000 rtol=1e-3
            @test sum(result.wall_mole_fractions) ≈ 1 atol=1e-15
            @test result.wall_mole_fractions[2] == bulk_fractions[2]
            @test result.wall_mole_fractions[3] > bulk_fractions[3]
            @test surface.mole_fractions == bulk_fractions
            @test surface.coverages == [1., 0.]
        end

        surface = film_surface_fixture(path; rate=3., order=2.)
        k, bulk = 0.02, 0.01
        result = solve_surface_film(surface, :CH4; carrier=:Ar, mass_transfer_coefficient=k,
            coverages=Dict("PT"=>0.25, "INACTIVE"=>0.75))
        nonlinear_rate = 3 * 0.25
        exact_wall = 2 * k * bulk / (k + sqrt(k^2 + 4 * k * nonlinear_rate * bulk))
        @test result.wall_concentration_mol_m3 ≈ exact_wall rtol=1e-9
        @test result.film_flux_mol_m2_s ≈ nonlinear_rate * exact_wall^2 rtol=1e-9
        @test result.balance_relative_residual <= 1e-10
        @test surface.coverages == [1., 0.]

        surface = film_surface_fixture(path)
        no_transport = solve_surface_film(surface, "CH4"; carrier="Ar", mass_transfer_coefficient=0.)
        @test no_transport.wall_concentration_mol_m3 == no_transport.film_flux_mol_m2_s == 0
        @test no_transport.gas_production_mol_m2_s == 0
        fast = solve_surface_film(surface, "CH4"; carrier="Ar", mass_transfer_coefficient=1e23)
        @test fast.wall_concentration_mol_m3 ≈ 0.01 rtol=1e-13
        @test fast.film_flux_mol_m2_s ≈ 2e-4 rtol=1e-9
        @test fast.balance_relative_residual <= 1e-10
        @test_throws ArgumentError solve_surface_film(surface, :CH4; carrier=:H2, mass_transfer_coefficient=1.)
        @test_throws ArgumentError solve_surface_film(surface, :CH4; carrier=:CH4, mass_transfer_coefficient=1.)
        @test_throws ArgumentError solve_surface_film(surface, :unlisted; carrier=:Ar, mass_transfer_coefficient=1.)
        @test_throws ArgumentError solve_surface_film(surface, :CH4; carrier=:Ar, mass_transfer_coefficient=-1.)

        surface = film_surface_fixture(path; rate=0.)
        no_reaction = solve_surface_film(surface, :CH4; carrier=:Ar, mass_transfer_coefficient=0.02)
        @test no_reaction.wall_mole_fractions == surface.mole_fractions
        @test no_reaction.film_flux_mol_m2_s == no_reaction.balance_relative_residual == 0

        surface = film_surface_fixture(path; bulk=0.)
        no_precursor = solve_surface_film(surface, :CH4; carrier=:Ar, mass_transfer_coefficient=0.02)
        @test no_precursor.wall_concentration_mol_m3 == no_precursor.film_flux_mol_m2_s == 0

        surface = film_surface_fixture(path; rate=2e-4, order=0., bulk=0., etching=true)
        etch = solve_surface_film(surface, :CH4; carrier=:Ar, mass_transfer_coefficient=0.02)
        @test etch.wall_concentration_mol_m3 ≈ 0.01 rtol=1e-9
        @test etch.film_flux_mol_m2_s ≈ -2e-4 rtol=1e-9
        @test etch.gas_production_mol_m2_s ≈ 2e-4 rtol=1e-9
        @test only(etch.bulk_growth_rates_m_s) ≈ -2e-4 * 0.0053 / 1000 rtol=1e-9
        @test_throws DomainError solve_surface_film(surface, :CH4; carrier=:Ar, mass_transfer_coefficient=0.)

        surface = film_surface_fixture(path; rate=2e-4, order=0.)
        @test_throws DomainError solve_surface_film(surface, :CH4; carrier=:Ar, mass_transfer_coefficient=0.01)
    end
end

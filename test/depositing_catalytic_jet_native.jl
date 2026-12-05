using Arrhenius, Test, NPZ, LinearAlgebra

function depositing_jet_fixture(path, gas; methane=false, rate=1.0, etching=false)
    ng = gas.n_species
    ns, nr = methane ? (2, 3) : (1, 1)
    nt = ns+ng+1
    hydrogen = findfirst(==("H2"), gas.species_names)
    reactants, products = zeros(nt, nr), zeros(nt, nr)
    arrhenius = zeros(nr, 3)
    elements = zeros(length(gas.elements), nt)
    elements[:,ns+1:ns+ng] = gas.ele_matrix
    reactants[1,1] = products[1,1] = 1.0
    if methane
        # Methane decomposes to solid carbon and hydrogen on vacant sites.
        # The two remaining reactions equilibrate adsorbed hydrogen with the gas.
        carbon = findfirst(==("C"), gas.elements)
        methane_index = findfirst(==("CH4"), gas.species_names)
        elements[carbon,end] = 1.0
        elements[:,2] = gas.ele_matrix[:,hydrogen]
        reactants[ns+methane_index,1] = 1.0
        products[ns+hydrogen,1], products[end,1] = 2.0, 1.0
        reactants[1,2], reactants[ns+hydrogen,2], products[2,2] = 1.0, 1.0, 1.0
        reactants[:,3], products[:,3] = products[:,2], reactants[:,2]
        arrhenius[:,1] = [rate, 2500.0, 10.0]
        orders = copy(reactants)
        surface_names, surface_weights = ["site", "H2(site)"], [0.0, gas.MW[hydrogen]]
        bulk_name = "C(s)"
        bulk_weight = gas.MW[methane_index]-2gas.MW[hydrogen]
    else
        # Manufactured full-uptake case, with a rate independent of composition.
        elements[findfirst(==("H"), gas.elements),end] = 1.0
        reactants[ns+hydrogen,1], products[end,1] = 1.0, 2.0
        etching && ((reactants, products) = (products, reactants))
        arrhenius[1,1] = rate
        orders = zeros(nt, nr)
        surface_names, surface_weights = ["site"], [0.0]
        bulk_name, bulk_weight = "H(s)", gas.MW[hydrogen]/2
    end
    coefficients = zeros(nt, 15)
    coefficients[:,1] .= 298.15
    bytes(value) = collect(codeunits(value))
    npzwrite(path, Dict{String,Any}(
        "surface_format_utf8"=>bytes("arrhenius-surface-v1"),
        "phase_name_utf8"=>bytes("depositing-wall"),
        "species_names_utf8"=>bytes(join(vcat(surface_names, gas.species_names, [bulk_name]), '\n')),
        "element_names_utf8"=>bytes(join(gas.elements, '\n')),
        "n_surface"=>[ns], "n_gas"=>[ng], "site_density"=>[2e-5], "site_sizes"=>ones(ns),
        "molecular_weights"=>vcat(surface_weights, gas.MW, [bulk_weight]),
        "elemental_matrix"=>elements, "reactants"=>reactants, "products"=>products,
        "orders"=>orders, "arrhenius"=>arrhenius, "reversible"=>falses(nr),
        "coverage_a"=>zeros(nr,ns), "coverage_m"=>zeros(nr,ns), "coverage_energy"=>zeros(nr,ns,4),
        "sticking_species"=>zeros(Int,nr), "sticking_order"=>zeros(nr), "sticking_factor"=>zeros(nr),
        "motz_wise"=>falses(nr), "thermo_type"=>fill(2,nt), "thermo_coefficients"=>coefficients,
        "reference_pressure"=>fill(one_atm,nt), "bulk_molar_volumes"=>[0.006],
        "initial_temperature"=>[900.0], "initial_pressure"=>[one_atm],
        "initial_coverages"=>fill(1/ns, ns), "initial_mole_fractions"=>ones(ng)/ng))
    return SurfaceMechanism(path)
end

@testset "Catalytic jet with conservative wall mass exchange" begin
    mktempdir() do directory
        gas = CreateSolution(joinpath(@__DIR__, "..", "mechanism", "h2o2.yaml"))
        hydrogen = findfirst(==("H2"), gas.species_names)
        mdot = 0.006
        rate = mdot/gas.MW[hydrogen]
        mechanism = depositing_jet_fixture(joinpath(directory, "full.npz"), gas; rate)
        jet(surface) = CatalyticImpingingJet(gas, surface; reactants="H2:1",
            mdot, T_inlet=900.0, T_surface=900.0, width=0.02)
        f = jet(mechanism)
        set_catalytic_reactions!(f; gas_multiplier=0.0)
        exact = copy(f.state)
        exact[end,:] .= mdot
        r = similar(exact)
        counterflow_residual!(r, f, exact)
        @test norm(r, Inf) < 1e-12
        solve!(f; refine_grid=false)
        d = catalytic_wall_diagnostics(f)
        @test f.converged
        @test maximum(abs, f.state-exact) < 1e-8
        @test d.bulk_species_names == ["H(s)"]
        @test d.wall_gas_mass_flux ≈ mdot atol=1e-10
        @test d.bulk_mass_flux ≈ mdot atol=1e-12
        @test only(d.bulk_molar_flux) ≈ 2rate
        @test only(d.bulk_growth_rate) ≈ 2rate*0.006
        @test norm(d.wall_species_residual, Inf) < 1e-10
        @test norm(d.diffusive_mass_flux, Inf) < 1e-10
        @test velocity(f)[end] > 0.0
        @test solver_stats(f).time_steps == 0

        set_catalytic_reactions!(f; surface_multiplier=0.0)
        solve!(f; refine_grid=false)
        zero = catalytic_wall_diagnostics(f)
        @test abs(zero.wall_gas_mass_flux) < 1e-12
        @test zero.bulk_mass_flux == 0.0
        @test only(zero.bulk_growth_rate) == 0.0

        etch_mass_flux = 0.2mdot
        etching = depositing_jet_fixture(joinpath(directory, "etching.npz"), gas;
            rate=etch_mass_flux/gas.MW[hydrogen], etching=true)
        etch = jet(etching)
        set_catalytic_reactions!(etch; gas_multiplier=0.0)
        outflow = copy(etch.state)
        outflow[end,end] = -etch_mass_flux
        counterflow_residual!(r, etch, outflow)
        @test abs(r[end,end]) < 1e-12
        solve!(etch; refine_grid=false)
        etched = catalytic_wall_diagnostics(etch)
        @test etched.wall_gas_mass_flux ≈ -etch_mass_flux atol=1e-10
        @test etched.bulk_mass_flux ≈ -etch_mass_flux atol=1e-12
        @test only(etched.bulk_growth_rate) < 0
        @test velocity(etch)[end] < 0
    end
end

@testset "Methane-to-carbon coating with coupled coverages" begin
    mktempdir() do directory
        gas = CreateSolution(joinpath(@__DIR__, "..", "mechanism", "gri30.yaml"))
        methane = findfirst(==("CH4"), gas.species_names)
        hydrogen = findfirst(==("H2"), gas.species_names)
        mechanism = depositing_jet_fixture(joinpath(directory, "carbon.npz"), gas;
            methane=true, rate=3000.0)
        mdot = 0.06
        f = CatalyticImpingingJet(gas, mechanism; reactants="CH4:.1,H2:.02,AR:.88",
            mdot, T_inlet=900.0, T_surface=900.0, width=0.02, coverages=[0.8,0.2])
        set_catalytic_reactions!(f; gas_multiplier=0.0)

        # Force the right excess species to differ from the inlet species
        # without a solve. Its terminal row stays a pure normalization equation.
        trial = copy(f.state)
        trial[2:gas.n_species+1,end] .= 0.0
        trial[methane+1,end], trial[hydrogen+1,end] = 0.8, 0.2
        r = similar(trial)
        counterflow_residual!(r, f, trial)
        @test r[methane+1,end] == 0.0
        @test r[end,end] != 0.0

        solve!(f)
        @test f.converged
        d = catalytic_wall_diagnostics(f)
        @test d.bulk_species_names == ["C(s)"]
        @test 0 < d.wall_gas_mass_flux < mdot
        @test d.wall_gas_mass_flux ≈ d.bulk_mass_flux atol=1e-10
        @test only(d.bulk_molar_flux) > 0
        @test abs(d.wall_mass_residual) < 1e-10
        @test abs(d.total_mass_production) < 1e-12
        @test norm(d.elemental_production, Inf) < 1e-12
        @test norm(d.wall_species_residual, Inf) < 1e-9
        @test norm(d.coverage_rates, Inf) < 1e-6
        @test 0 < f.coverages[2] < 1

        wall_moles = max.(mass_fractions(f)[:,end], 0.0)./gas.MW
        wall_concentrations = (one_atm/(8314.46261815324*900.0*sum(wall_moles))).*wall_moles
        vacant = 10/(10+2500wall_concentrations[hydrogen])
        expected_rate = 3000*2e-5*vacant*wall_concentrations[methane]
        @test f.coverages[1] ≈ vacant rtol=1e-7
        @test only(d.bulk_molar_flux) ≈ expected_rate rtol=1e-7

        # Axisymmetric continuity also accounts for the gas turning radially.
        radial = density(f).*spread_rate(f)
        redirected = dot(diff(f.grid), radial[1:end-1]+radial[2:end])
        @test mdot ≈ redirected+d.wall_gas_mass_flux atol=1e-9
    end
end

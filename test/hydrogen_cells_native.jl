@testset "Reversible hydrogen/steam voltage" begin
    gas = CreateSolution(joinpath(@__DIR__, "..", "mechanism", "h2o2.yaml"))
    T = 1000.0
    p_hydrogen, p_steam, p_oxygen = (0.7, 0.3, 0.21) .* one_atm
    voltage(ph, pw, po) = hydrogen_steam_voltage(gas, T;
        hydrogen_pressure=ph, steam_pressure=pw, oxygen_pressure=po)
    reference = voltage(p_hydrogen, p_steam, p_oxygen)
    # Frozen Cantera 3.2 pure-species chemical potentials, using the same gas data.
    @test reference ≈ 1.00079971598843 atol=5e-13
    @test voltage(p_hydrogen/2, 0.65one_atm, p_oxygen) ≈ 0.9376201400062801 atol=5e-13
    @test voltage(p_hydrogen, p_steam, 2p_oxygen) ≈ 1.0157324166249335 atol=5e-13
    @test voltage(p_hydrogen/2, p_steam/2, p_oxygen) ≈ reference atol=5e-13
    @test hydrogen_steam_voltage(gas, 1120.0; hydrogen_pressure=124200.0,
        steam_pressure=55800.0, oxygen_pressure=28980.0) ≈ 0.9717217914657286 atol=5e-13

    # Oxygen sensitivity of the Nernst voltage at fixed hydrogen-side state.
    F = 96485.33212331002
    slope = ForwardDiff.derivative(log_pressure -> voltage(p_hydrogen, p_steam, exp(log_pressure)),
        log(p_oxygen))
    @test slope ≈ 8.31446261815324*T/(4F)
    @test_throws ArgumentError voltage(0.0, p_steam, p_oxygen)
    @test_throws ArgumentError voltage(p_hydrogen, Inf, p_oxygen)
    @test_throws ArgumentError hydrogen_steam_voltage(gas, -T; hydrogen_pressure=p_hydrogen,
        steam_pressure=p_steam, oxygen_pressure=p_oxygen)
    mktempdir() do dir
        path = joinpath(dir, "gas.yaml")
        write(path, """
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
        incomplete = CreateSolution(path)
        @test_throws ArgumentError hydrogen_steam_voltage(incomplete, T; hydrogen_pressure=p_hydrogen,
            steam_pressure=p_steam, oxygen_pressure=p_oxygen)
    end
end

@testset "Electrodewise Faradaic balances" begin
    F = 96485.33212331002
    ion_data = ((:pem, :proton, 1, (1, 0), -2, 0, -1),
                (:alkaline, :hydroxide, -1, (1, 1), 2, -2, 1),
                (:solid_oxide, :oxide, -2, (0, 1), 1, -1, 0))
    for (technology, carrier, charge, atoms, transfer, water_hydrogen, water_oxygen) in ion_data
        for (current, efficiency, extent) in ((2F, 1.0, 1.0), (2F, 0.8, 0.8),
                                              (-F, 1.0, -0.5), (2F, 0.0, 0.0))
            rates = hydrogen_cell_balance(current; electrolyte=technology, faradaic_efficiency=efficiency)
            h, o = rates.hydrogen_side, rates.oxygen_side
            @test h.H2 ≈ extent
            @test o.O2 ≈ extent/2
            @test h.H2O ≈ water_hydrogen*extent
            @test o.H2O ≈ water_oxygen*extent
            @test h.H2O + o.H2O ≈ -extent
            @test rates.carrier === carrier && rates.carrier_charge == charge
            @test rates.ion_transfer ≈ transfer*extent
            @test -charge*rates.ion_transfer*F ≈ current*efficiency
            # Each electrode separately conserves atoms with its ionic stream.
            @test abs(2h.H2 + 2h.H2O + atoms[1]*rates.ion_transfer) < 1e-14
            @test abs(h.H2O + atoms[2]*rates.ion_transfer) < 1e-14
            @test abs(2o.H2O - atoms[1]*rates.ion_transfer) < 1e-14
            @test abs(2o.O2 + o.H2O - atoms[2]*rates.ion_transfer) < 1e-14
        end
    end
    @test_throws ArgumentError hydrogen_cell_balance(Inf; electrolyte=:pem)
    @test_throws ArgumentError hydrogen_cell_balance(1.0; electrolyte=:unknown)
    @test_throws ArgumentError hydrogen_cell_balance(1.0; electrolyte=:alkaline, faradaic_efficiency=1.01)
end

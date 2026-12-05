module DropletEvaporationTests

using Arrhenius
using Test
using YAML

@testset "Prescribed D² parcel endpoints and inventories" begin
    parcel = EvaporatingDropletParcel(initial_mass=2e-5, initial_diameter=40e-6,
        evaporation_constant=4e-7, latent_heat=2.3e6, start_time=0.001)
    @test parcel.extinction_time ≈ 0.005
    before = droplet_evaporation(parcel, prevfloat(parcel.start_time))
    @test before.liquid_mass == 2e-5
    @test before.diameter == 40e-6
    @test iszero(before.vapor_mass_rate)
    onset = droplet_evaporation(parcel, parcel.start_time)
    @test iszero(onset.vapor_mass)
    @test onset.vapor_mass_rate ≈ 7.5e-3
    @test onset.latent_power ≈ 17250.0
    @test droplet_evaporation(parcel, nextfloat(parcel.start_time)).vapor_mass > 0

    half = droplet_evaporation(parcel, 0.003)
    @test half.diameter^2 ≈ (40e-6)^2 / 2
    @test half.liquid_mass ≈ 2e-5 / sqrt(8)
    @test half.vapor_mass + half.liquid_mass ≈ 2e-5
    @test half.latent_energy ≈ 2.3e6 * half.vapor_mass
    @test half.latent_power ≈ 2.3e6 * half.vapor_mass_rate
    for time in (parcel.extinction_time, 0.1)
        complete = droplet_evaporation(parcel, time)
        @test complete.diameter == complete.liquid_mass == complete.vapor_mass_rate == complete.latent_power == 0
        @test complete.vapor_mass == 2e-5
        @test complete.latent_energy ≈ 46.0
    end

    dormant = EvaporatingDropletParcel(initial_mass=2e-5, initial_diameter=40e-6,
        evaporation_constant=0.0, latent_heat=2.3e6)
    @test isinf(dormant.extinction_time)
    @test droplet_evaporation(dormant, 1.0) == before
    no_latent = EvaporatingDropletParcel(initial_mass=2e-5, initial_diameter=40e-6,
        evaporation_constant=4e-7, latent_heat=0.0, start_time=0.001)
    @test droplet_evaporation(no_latent, 0.003).vapor_mass_rate == half.vapor_mass_rate
    @test iszero(droplet_evaporation(no_latent, 0.003).latent_power)
    @test iszero(droplet_evaporation(no_latent, 0.1).latent_energy)

    defaults = (initial_mass=2e-5, initial_diameter=40e-6, evaporation_constant=4e-7,
        latent_heat=2.3e6, start_time=0.001)
    for invalid in ((initial_mass=-1.0,), (initial_diameter=0.0,), (evaporation_constant=Inf,),
            (evaporation_constant=-1.0,), (latent_heat=-1.0,), (start_time=NaN,),
            (start_time=1e30,), (initial_mass=1e300, latent_heat=1e100))
        @test_throws ArgumentError EvaporatingDropletParcel(; merge(defaults, invalid)...)
    end
    @test_throws ArgumentError droplet_evaporation(parcel, Inf)
end

const GAS_CONSTANT = 8314.46261815324
const MW_NITROGEN = 28.014
const MW_WATER = 18.015

function constant_cp_gas(directory)
    path = joinpath(directory, "gas.yaml")
    species(name, atoms, cp_R) = Dict("name" => name, "composition" => atoms,
        "thermo" => Dict("model" => "constant-cp", "T0" => 300.0,
            "h0" => 300 * cp_R * GAS_CONSTANT, "cp0" => cp_R * GAS_CONSTANT))
    YAML.write_file(path, Dict(
        "phases" => [Dict("name" => "gas", "thermo" => "ideal-gas", "kinetics" => "gas",
            "elements" => ["N", "H", "O"], "species" => ["N2", "H2O"], "reactions" => Any[])],
        "species" => [species("N2", Dict("N" => 2), 3.5),
            species("H2O", Dict("H" => 2, "O" => 1), 4.0)]))
    return CreateSolution(path)
end

# Exercise the native problem without imposing an optional SciML dependency on
# package tests. The square-root time coordinate resolves the smooth derivative
# of cumulative vapor mass at extinction without changing the product ODE.
function integrate_parcel_check(problem; times, extinction)
    u = copy(problem.u0)
    states = [copy(u)]
    first_slope, second_slope, third_slope, fourth_slope, stage = [similar(u) for _ in 1:5]
    coordinate(t) = copysign(sqrt(abs(t - extinction)), t - extinction)
    for i in 1:length(times)-1
        from, to = times[i], times[i+1]
        steps = 128
        start, stop = coordinate(from), coordinate(to)
        step = (stop - start) / steps
        function transformed_rate!(slope, state, s)
            time = clamp(extinction + s * abs(s), from, to)
            problem.f(slope, state, problem.p, time)
            slope .*= 2abs(s)
        end
        for j in 0:steps-1
            s = start + j * step
            transformed_rate!(first_slope, u, s)
            @. stage = u + (step / 2) * first_slope
            transformed_rate!(second_slope, stage, s + step / 2)
            @. stage = u + (step / 2) * second_slope
            transformed_rate!(third_slope, stage, s + step / 2)
            @. stage = u + step * third_slope
            transformed_rate!(fourth_slope, stage, s + step)
            @. u = u + (step / 6) * (first_slope + 2second_slope + 2third_slope + fourth_slope)
        end
        push!(states, copy(u))
    end
    return states
end

@testset "Conservative native vapor and latent heat coupling" begin
    mktempdir() do directory
        gas = constant_cp_gas(directory)
        volume, pressure, temperature = 5e-4, 1.2e5, 650.0
        initial_gas_mass = pressure * volume / (GAS_CONSTANT / MW_NITROGEN * temperature)
        cv_nitrogen = 2.5 * GAS_CONSTANT / MW_NITROGEN
        cp_water = 4.0 * GAS_CONSTANT / MW_WATER
        cv_water = 3.0 * GAS_CONSTANT / MW_WATER
        cylinder = WellStirredReactor(gas; temperature, pressure, volume, chemistry=false,
            mole_fractions=Dict("N2" => 1.0))
        for (droplet_count, vapor_temperature, latent_heat) in
                ((300000, 360.0, 2.30e6), (600000, 360.0, 2.30e6),
                 (300000, 420.0, 2.30e6), (300000, 360.0, 0.0))
            diameter, constant = 40e-6, 4e-7
            liquid_mass = droplet_count * pi * 1000.0 * diameter^3 / 6
            parcel = EvaporatingDropletParcel(; initial_mass=liquid_mass, initial_diameter=diameter,
                evaporation_constant=constant, latent_heat, start_time=0.001)
            feed = droplet_evaporation_feed(parcel, gas; vapor_species="H2O", vapor_temperature,
                vapor_node=:water_vapor)
            network = ReactorNetwork(merge((; cylinder), feed.nodes);
                flows=feed.flows, walls=feed.walls)
            model = MovingWallNetwork(network; walls=())
            times = [parcel.start_time, 0.002, 0.003, parcel.extinction_time, 0.006]
            initial = moving_wall_state(model)
            before = moving_wall_diagnostics(model, initial, 0.0)
            @test iszero(before.external_mass_rate)
            @test iszero(before.energy_input_rate)
            states = solve_moving_wall(model, (first(times), last(times));
                integrator=integrate_parcel_check, times, extinction=parcel.extinction_time)
            liquid_specific_energy = cp_water * vapor_temperature - latent_heat
            initial_total_energy = cv_nitrogen * initial_gas_mass * temperature +
                liquid_specific_energy * liquid_mass
            for (t, u) in zip(times, states)
                age = clamp((t - 0.001) / 0.004, 0.0, 1.0)
                remaining = liquid_mass * (1 - age)^1.5
                transferred = liquid_mass - remaining
                expected_temperature = (cv_nitrogen * initial_gas_mass * temperature +
                    liquid_specific_energy * transferred) /
                    (cv_nitrogen * initial_gas_mass + cv_water * transferred)
                d = moving_wall_diagnostics(model, u, t)
                node = d.nodes.cylinder
                @test node.mass * node.mass_fractions[2] ≈ transferred atol=5e-12
                @test node.temperature ≈ expected_temperature atol=2e-5
                @test node.mass + remaining ≈ initial_gas_mass + liquid_mass atol=5e-12
                @test d.total_internal_energy + liquid_specific_energy * remaining ≈
                    initial_total_energy atol=1.5e-5
                @test iszero(d.pressure_work_rate)
            end
            after = moving_wall_diagnostics(model, last(states), last(times))
            @test iszero(after.external_mass_rate)
            @test iszero(after.energy_input_rate)
            @test_throws ArgumentError droplet_evaporation_feed(parcel, gas; vapor_species="H2O",
                vapor_temperature, vapor_node=:cylinder)
        end
    end
end

end

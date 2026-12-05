module FixedVolumePlasmaEnergyTests

using Arrhenius, Test, YAML
using ..PlasmaThermochemistryTests: fixture

const KB = 1.380649e-23
const E_CHARGE = 1.602176634e-19
const VOLUME = 0.01
const NE = 1e16
const NG = 1e21
const CE = 1.5*KB*NE*VOLUME
const CG = 1.5*KB*NG*VOLUME
const RELAXATION = 2e-6
const G = inv((inv(CE)+inv(CG))*RELAXATION)

function fixed_volume_fixture(folder; variable_thermo=false, discontinuous_thermo=false)
    path, root = fixture(folder)
    for species in root["species"]
        if species["name"] in ("H","H+")
            coefficients = species["thermo"]["data"][1]
            coefficients[2] = variable_thermo ? 0.001 : 0.0
            coefficients[6] = variable_thermo ? -1000.0 : 0.0
            if discontinuous_thermo
                high = copy(coefficients)
                high[6] += 100.0
                species["thermo"]["temperature-ranges"] = [200.0,500.0,6000.0]
                push!(species["thermo"]["data"],high)
            end
        end
    end
    YAML.write_file(path,root)
    mechanism = PlasmaMechanism(path)
    T, Te = 300.0, 10000.0
    pressure = KB*(NG*T+NE*Te)
    return PlasmaState(mechanism; temperature=T, pressure,
        mole_fractions=Dict("H"=>NG-NE,"H+"=>NE,"e"=>NE),
        mean_electron_energy=1.5*KB*Te/E_CHARGE)
end

function integrate_fixed_volume_rk4(problem; steps)
    u = copy(problem.u0)
    start, stop = problem.tspan
    step = (stop-start)/steps
    k1, k2, k3, k4, trial = (similar(u) for _ in 1:5)
    for i in 0:steps-1
        t = start+i*step
        problem.f(k1,u,problem.p,t)
        @. trial = u+step*k1/2
        problem.f(k2,trial,problem.p,t+step/2)
        @. trial = u+step*k2/2
        problem.f(k3,trial,problem.p,t+step/2)
        @. trial = u+step*k3
        problem.f(k4,trial,problem.p,t+step)
        @. u += step*(k1+2k2+2k3+k4)/6
        @assert !problem.isoutofdomain(u,problem.p,t+step)
    end
    return u
end

@testset "Fixed-volume pulse and energy partition" begin
    mktempdir() do folder
        s = fixed_volume_fixture(folder)
        @test s.eedf === nothing
        for (loss, exact_end, exact_after) in ((false,(19136.3939643,300.488073702),(347.365506712,300.675963986)),
                (true,(17301.0572411,300.448483305),(342.758362257,300.618066294)))
            inelastic, wall = loss ? (1.2,0.8) : (0.0,0.0)
            on = FixedVolumePlasmaEnergyReactor(s;volume=VOLUME,elastic_conductance=G,
                absorbed_power=t->20.0,inelastic_power=inelastic,wall_power=wall)
            off = FixedVolumePlasmaEnergyReactor(s;volume=VOLUME,elastic_conductance=G)
            initial = reactor_properties(on)
            @test initial.Te ≈ 10000 rtol=1e-13
            @test initial.T ≈ 300 rtol=1e-13
            @test initial.electron_number_density ≈ NE rtol=1e-13
            @test initial.electron_heat_capacity ≈ CE rtol=1e-13
            @test initial.gas_heat_capacity ≈ CG rtol=1e-13
            @test initial.P ≈ plasma_properties(s).P rtol=1e-13
            u_end = solve_reactor(on,(0.,6e-6);integrator=integrate_fixed_volume_rk4,steps=192)
            u_after = solve_reactor(off,(6e-6,18e-6);initial_state=u_end,
                integrator=integrate_fixed_volume_rk4,steps=384)
            final, after = reactor_properties(on,u_end), reactor_properties(off,u_after)
            @test final.Te ≈ exact_end[1] atol=1e-5
            @test final.T ≈ exact_end[2] atol=1e-9
            @test after.Te ≈ exact_after[1] atol=1e-5
            @test after.T ≈ exact_after[2] atol=1e-9
            @test final.T < after.T && final.Te > after.Te
            @test after.absorbed_energy ≈ 120e-6 atol=1e-17
            @test after.inelastic_energy ≈ inelastic*6e-6 atol=1e-17
            @test after.wall_energy ≈ wall*6e-6 atol=1e-17
            @test after.energy_balance ≈ initial.energy_balance atol=2e-15
            @test final.energy_balance ≈ initial.energy_balance atol=2e-15
            @test after.species_amounts == initial.species_amounts
        end
    end
end

@testset "Variable gas heat capacity and energy domain" begin
    mktempdir() do folder
        s = fixed_volume_fixture(folder;variable_thermo=true)
        r = FixedVolumePlasmaEnergyReactor(s;volume=VOLUME,elastic_conductance=G)
        u = reactor_state(r)
        @test u[2] < 0
        gas_temperature = 520.0
        gas_amount = NG*VOLUME
        u[2] = gas_amount*KB*(1.5gas_temperature+0.0005gas_temperature^2-1000)
        properties = reactor_properties(r,u)
        capacity = gas_amount*KB*(1.5+0.001gas_temperature)
        @test properties.T ≈ gas_temperature atol=1e-10
        @test properties.gas_heat_capacity ≈ capacity rtol=1e-13
        problem = reactor_problem(r,(0,1);initial_state=u)
        @test problem.u0 !== u
        J = zeros(5,5)
        problem.jac(J,u,nothing,0)
        @test J[2,1] ≈ G/CE rtol=1e-13
        @test J[2,2] ≈ -G/capacity rtol=1e-13
        @test J[1,:] == -J[2,:]
        @test all(iszero,J[3:5,:])
        perturbed = copy(u)
        eps_energy = capacity*1e-3
        du_plus, du_minus = similar(u), similar(u)
        perturbed[2] = u[2]+eps_energy
        problem.f(du_plus,perturbed,nothing,0)
        perturbed[2] = u[2]-eps_energy
        problem.f(du_minus,perturbed,nothing,0)
        @test (du_plus-du_minus)/(2eps_energy) ≈ J[:,2] rtol=1e-8

        zero_electron_energy = copy(u)
        zero_electron_energy[1] = 0
        @test !problem.isoutofdomain(zero_electron_energy,nothing,0)
        @test reactor_properties(r,zero_electron_energy).Te == 0
        problem.f(du_plus,zero_electron_energy,nothing,0)
        @test du_plus[1] ≈ G*gas_temperature rtol=1e-13
        @test du_plus[2] == -du_plus[1]
        signed_trial = copy(zero_electron_energy)
        signed_trial[1] = -1e-17
        @test problem.isoutofdomain(signed_trial,nothing,0)
        problem.f(du_plus,signed_trial,nothing,0)
        @test all(isfinite,du_plus)
        @test_throws ArgumentError reactor_problem(r,(0,1);initial_state=signed_trial)
        @test_throws DomainError reactor_properties(r,signed_trial)
        outside_thermo = copy(u)
        outside_thermo[2] = -1e10
        @test problem.isoutofdomain(outside_thermo,nothing,0)
        @test_throws DomainError problem.f(du_plus,outside_thermo,nothing,0)
        no_electrons = PlasmaState(s.mechanism;mole_fractions=Dict("H"=>1.0))
        @test_throws ArgumentError FixedVolumePlasmaEnergyReactor(no_electrons;elastic_conductance=G)
        @test_throws ArgumentError FixedVolumePlasmaEnergyReactor(s;elastic_conductance=-1.0)
        @test_throws ArgumentError FixedVolumePlasmaEnergyReactor(s;elastic_conductance=G,wall_power=Inf)
        invalid_power = FixedVolumePlasmaEnergyReactor(s;elastic_conductance=G,absorbed_power=t->-1.0)
        @test_throws ArgumentError reactor_rhs(invalid_power)(du_plus,reactor_state(invalid_power),nothing,0)
        discontinuous = fixed_volume_fixture(folder;discontinuous_thermo=true)
        gap = FixedVolumePlasmaEnergyReactor(discontinuous;volume=VOLUME,elastic_conductance=G)
        in_gap = reactor_state(gap)
        in_gap[2] = gas_amount*KB*(1.5*500+50)
        @test_throws DomainError reactor_properties(gap,in_gap)
    end
end

end

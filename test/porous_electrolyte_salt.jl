module PorousElectrolyteSaltTests

using Arrhenius, LinearAlgebra, Test

const THICKNESSES = (90e-6,25e-6,70e-6)
const POROSITIES = (0.31,0.52,0.37)
const DIFFUSIVITIES = (4.8e-11,1.26e-10,7.6e-11)
const FARADAY = 96485.33212331002
const CURRENT = 18.0
const TRANSFERENCE = 0.38
const CONCENTRATION = 1000.0
const INVENTORY = 0.0668
const FACE_FLUX = (1-TRANSFERENCE)*CURRENT/FARADAY
const LAYER_ENTRY = (1103.1426261488617,994.7064548727193,971.7570006337484)

model_options = (thicknesses=THICKNESSES,porosities=POROSITIES,effective_diffusivities=DIFFUSIVITIES)

function steady_continuum_means(n)
    slopes = (FACE_FLUX/THICKNESSES[1],0.0,-FACE_FLUX/THICKNESSES[3])
    left_flux = (0.0,FACE_FLUX,FACE_FLUX)
    return [LAYER_ENTRY[k] -
        (left_flux[k]*((i-0.5)*THICKNESSES[k]/n) +
            slopes[k]/2*(i^2-i+1/3)*(THICKNESSES[k]/n)^2)/DIFFUSIVITIES[k]
        for k in 1:3 for i in 1:n]
end

function cn_electrolyte(problem; steps)
    u = copy(problem.u0)
    start, stop = problem.tspan
    step = (stop-start)/steps
    derivative = similar(u)
    J = Tridiagonal(zeros(length(u)-1),zeros(length(u)),zeros(length(u)-1))
    problem.jac(J,u,problem.p,start)
    system = lu(I-step/2*J)
    for i in 1:steps
        problem.f(derivative,u,problem.p,start+(i-0.5)*step)
        u .+= system \ (step*derivative)
        @assert !problem.isoutofdomain(u,problem.p,start+i*step)
    end
    return u
end

@testset "Porous electrolyte steady salt balance and layer interfaces" begin
    previous_error = Inf
    for n in (4,8,16,32)
        model = PorousElectrolyteSaltTransport(;model_options...,transference_number=TRANSFERENCE,cells_per_layer=n)
        problem = electrolyte_salt_problem(model,(0,1);initial_concentration=CONCENTRATION,current_density=CURRENT)
        initial = problem.u0
        derivative = similar(initial)
        problem.f(derivative,initial,nothing,0)
        expected_initial = (FACE_FLUX/(THICKNESSES[1]*POROSITIES[1]),0.0,
                            -FACE_FLUX/(THICKNESSES[3]*POROSITIES[3]))
        @test derivative ≈ repeat(collect(expected_initial);inner=n) rtol=1e-14
        @test abs(dot(model.pore_lengths,derivative)) < 1e-18

        J = zeros(3n,3n)
        problem.jac(J,initial,nothing,0)
        @test norm(transpose(model.pore_lengths)*J,Inf) < 1e-17
        rhs = -derivative
        J[end,:] = model.pore_lengths
        rhs[end] = INVENTORY
        steady = J \ rhs
        report = electrolyte_salt_properties(model,steady;current_density=CURRENT)
        error = norm(steady-steady_continuum_means(n),Inf)
        @test error < previous_error/3.9
        previous_error = error
        @test report.salt_inventory ≈ INVENTORY atol=2e-15
        @test report.pore_average_concentration ≈ CONCENTRATION atol=1e-10
        @test report.face_positions[[n+1,2n+1,end]] ≈ [THICKNESSES[1],sum(THICKNESSES[1:2]),sum(THICKNESSES)] atol=1e-18
        @test report.diffusive_flux[1] == report.diffusive_flux[end] == 0.0
        @test report.lithium_ion_flux[1] == report.lithium_ion_flux[end] == 0.0
        @test report.diffusive_flux[[n+1,2n+1]] ≈ [FACE_FLUX,FACE_FLUX] atol=1e-13
        @test report.lithium_ion_flux[[n+1,2n+1]] ≈ fill(CURRENT/FARADAY,2) atol=1e-13
        if n == 32
            @test collect(report.interface_concentrations) ≈ collect(LAYER_ENTRY[2:3]) atol=0.02
        end
    end
    @test previous_error < 0.04
end

@testset "Prescribed current, zero flux, and electrolyte interruption" begin
    model = PorousElectrolyteSaltTransport(;model_options...,transference_number=TRANSFERENCE,cells_per_layer=32)
    applied_current, area = 0.018, 1e-3
    pulse = solve_electrolyte_salt(model,(0.,80.);integrator=cn_electrolyte,
        initial_concentration=CONCENTRATION,current_density=t->applied_current/area,steps=1600)
    rest = solve_electrolyte_salt(model,(80.,160.);integrator=cn_electrolyte,
        initial_concentration=pulse,current_density=0,steps=1600)
    @test pulse[[1,end]] ≈ [1101.68378756,919.453916876] atol=5e-4
    @test rest[[1,end]] ≈ [1001.43205526,999.040741349] atol=5e-4
    @test all(>(0),rest)
    @test (maximum(rest)-minimum(rest)) < (maximum(pulse)-minimum(pulse))
    @test electrolyte_salt_properties(model,pulse).salt_inventory ≈ INVENTORY atol=5e-13
    @test electrolyte_salt_properties(model,rest).salt_inventory ≈ INVENTORY atol=5e-13

    negative = solve_electrolyte_salt(model,(0.,80.);integrator=cn_electrolyte,
        initial_concentration=CONCENTRATION,current_density=-CURRENT,steps=100)
    coarse = solve_electrolyte_salt(model,(0.,80.);integrator=cn_electrolyte,
        initial_concentration=CONCENTRATION,current_density=CURRENT,steps=100)
    @test negative+coarse ≈ fill(2CONCENTRATION,96) atol=1e-10
    no_current = solve_electrolyte_salt(model,(0.,1.);integrator=cn_electrolyte,
        initial_concentration=CONCENTRATION,steps=4)
    @test all(==(CONCENTRATION),no_current)

    unit_transference = PorousElectrolyteSaltTransport(;model_options...,transference_number=1.0,
        cells_per_layer=(4,2,3))
    unit_problem = electrolyte_salt_problem(unit_transference,(0,1);
        initial_concentration=CONCENTRATION,current_density=CURRENT)
    derivative = similar(unit_problem.u0)
    unit_problem.f(derivative,unit_problem.u0,nothing,0)
    @test all(iszero,derivative)
    @test length(unit_problem.u0) == 9
    @test_throws ArgumentError electrolyte_salt_problem(model,(0,1);initial_concentration=-1)
    @test_throws DimensionMismatch electrolyte_salt_problem(model,(0,1);initial_concentration=[1.0])
    @test_throws ArgumentError electrolyte_salt_problem(model,(0,1);initial_concentration=1,current_density=NaN)
    @test_throws ArgumentError PorousElectrolyteSaltTransport(;model_options...,transference_number=1.1,cells_per_layer=4)
end

end

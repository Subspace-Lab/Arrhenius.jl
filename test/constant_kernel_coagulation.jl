using Arrhenius, ForwardDiff, Test

# The core package accepts a caller-owned integrator. Fixed RK4 keeps this
# reference comparison independent of the optional SciML environment.
function integrate_coagulation_reference(problem; steps)
    u = copy(problem.u0)
    start, stop = problem.tspan
    dt = (stop-start)/steps
    k1, k2, k3, k4, trial = (similar(u) for _ in 1:5)
    for i in 0:steps-1
        t = start+i*dt
        problem.f(k1,u,problem.p,t)
        @. trial = u+dt*k1/2
        problem.f(k2,trial,problem.p,t+dt/2)
        @. trial = u+dt*k2/2
        problem.f(k3,trial,problem.p,t+dt/2)
        @. trial = u+dt*k3
        problem.f(k4,trial,problem.p,t+dt)
        @. u += dt*(k1+2k2+2k3+k4)/6
        @assert !problem.isoutofdomain(u,problem.p,t+dt)
    end
    return u
end

@testset "Constant-kernel coagulation callbacks" begin
    scale, monomer_mass, collision_kernel = 1e12, 2e-24, 4e-15
    source = scale .* [2.0,1.0,4.0]
    model = ConstantKernelCoagulation(source; monomer_mass, collision_kernel)
    u0 = coagulation_state(model)
    fill!(source,0)
    @test coagulation_state(model) == u0
    @test u0 == [2scale,scale,4scale,0,0]

    u = [u0[1:3]; 1.5scale; 7.5scale*monomer_mass]
    problem = coagulation_problem(model,(0,1);initial_state=u)
    @test problem.u0 == u && problem.u0 !== u
    @test !problem.isoutofdomain(u,nothing,0)
    @test problem.isoutofdomain([u[1:4]; -1.0],nothing,0)
    @test problem.isoutofdomain([Inf; u[2:end]],nothing,0)

    du = similar(u)
    problem.f(du,u,nothing,0)
    number_rate = collision_kernel*scale^2
    @test du[1:4] ./ number_rate ≈ [-17.0,-6.5,-32.0,19.375] rtol=1e-14
    @test du[end] / (number_rate*monomer_mass) ≈ 126.0 rtol=1e-14
    @test sum(du[1:4]) ≈ -collision_kernel*sum(u[1:4])^2/2 rtol=1e-14
    mass_rates = vcat((monomer_mass .* (1:3)) .* du[1:3],du[end])
    @test abs(sum(mass_rates)) < 1e-14*sum(abs,mass_rates)

    J = zeros(5,5)
    problem.jac(J,u,nothing,0)
    units = [fill(scale,4); scale*monomer_mass]
    function scaled_rhs(v)
        derivative = similar(v)
        problem.f(derivative,units .* v,nothing,0)
        return derivative ./ units
    end
    @test J .* transpose(units) ./ units ≈ ForwardDiff.jacobian(scaled_rhs,u ./ units) rtol=1e-14
    problem.tgrad(du,u,nothing,0)
    @test all(iszero,du)
    @test_throws ArgumentError ConstantKernelCoagulation(Float64[];monomer_mass,collision_kernel)
    @test_throws ArgumentError ConstantKernelCoagulation([-1.0];monomer_mass,collision_kernel)
    @test_throws ArgumentError ConstantKernelCoagulation([1.0];monomer_mass=0,collision_kernel)
    @test_throws ArgumentError ConstantKernelCoagulation([1.0];monomer_mass,collision_kernel=Inf)
    @test_throws ArgumentError coagulation_problem(model,(1,0))
    @test_throws DimensionMismatch coagulation_problem(model,(0,1);initial_state=u[1:end-1])
    @test_throws ArgumentError coagulation_problem(model,(0,1);initial_state=[u[1:4];0.0])
    @test_throws ArgumentError coagulation_problem(model,(0,1);initial_state=[u[1:3];0.0;u[end]])
end

@testset "Monodisperse coagulation with overflow and restart" begin
    n0, monomer_mass, collision_kernel = 1e15, 2e-24, 4e-15
    for (bins,tau) in ((8,4.0),(32,0.25))
        model = ConstantKernelCoagulation([n0; zeros(bins-1)];monomer_mass,collision_kernel)
        stop = 2tau/(collision_kernel*n0)
        final = solve_coagulation(model,(0,stop);integrator=integrate_coagulation_reference,
            steps=round(Int,tau/0.005))
        report = coagulation_diagnostics(model,final)
        q = tau/(1+tau)
        expected = n0/(1+tau)^2 .* (q .^ (0:bins-1))
        @test report.cluster_masses == monomer_mass .* (1:bins)
        @test sum(abs,report.number_concentrations-expected)/sum(expected) < 2e-9
        @test report.total_number_concentration ≈ n0/(1+tau) rtol=1e-9
        @test report.total_mass_density ≈ n0*monomer_mass rtol=1e-13
        @test report.overflow_number_concentration ≈ n0*q^bins/(1+tau) rtol=1e-4
        @test report.overflow_mass_density ≈ n0*monomer_mass*q^bins*(1+bins/(1+tau)) rtol=1e-4
        mid = solve_coagulation(model,(0,stop/2);integrator=integrate_coagulation_reference,steps=100)
        continued = solve_coagulation(model,(stop/2,stop);initial_state=mid,
            integrator=integrate_coagulation_reference,steps=100)
        @test coagulation_diagnostics(model,continued).total_number_concentration ≈
            report.total_number_concentration rtol=1e-7
    end
    no_collisions = ConstantKernelCoagulation([n0,0.0];monomer_mass,collision_kernel=0.0)
    @test solve_coagulation(no_collisions,(0,1);integrator=integrate_coagulation_reference,
        steps=1) == coagulation_state(no_collisions)
end

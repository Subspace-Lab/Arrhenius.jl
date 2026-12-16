using Test, Arrhenius, LinearAlgebra

struct StopJacobianProbe <: Exception end

@testset "compact counterflow factors and unshifted products" begin
    B,N = 3,5
    a = Arrhenius._CounterflowBlocks(B,N)
    A = zeros(B*N,B*N)
    for j in 1:N, i in max(1,j-1):min(N,j+1), l in 1:B, k in 1:B
        row,col = (i-1)*B+k,(j-1)*B+l
        v = sin(row+2col)/5 + (row == col ? 2.0 : 0.0)
        A[row,col] = a[4B-1+row-col,col] = v
    end
    # A singular inlet block, as in the physical mass-flux boundary stencil.
    a.D[1][:,end] .= 0
    A[1:B,B] .= 0
    b = cos.(1:B*N)
    for shift in (0.,0.01)
        Arrhenius._factor_blocks!(a,shift)
        for (trans,M) in (('N',A),('T',transpose(A)))
            x = Arrhenius._solve_blocks!(a,trans,copy(b))
            @test norm((M+shift*I)*x-b,Inf) < 1e-12
            y = Arrhenius._product_blocks!(similar(b),a,trans,b)
            @test y ≈ M*b rtol=1e-15
        end
    end
end

function _reuse_test_flame(mechanism="h2o2";linear_solver=:banded)
    gas=CreateSolution(joinpath(@__DIR__,"..","mechanism",mechanism*".yaml"))
    f=CounterflowDiffusionFlame(gas;fuel="H2:1",oxidizer="O2:1",mdot_fuel=.5,
        mdot_oxidizer=3.,T_oxidizer=500.,grid=collect(range(0,.018;length=12)))
    solve!(f;linear_solver,refine_grid=false,max_time_steps=100)
end

function _reuse_target_step!(f)
    zl,tl,zr,tr=f.control_points
    f.control_points=(zl,tl-.05,zr,tr-.05)
end

function _test_control_reuse(seed,compatible)
    f=deepcopy(seed)
    points=two_point_control!(f;max_steps=1,cantera_compatible=compatible,
        newton_options=NewtonPolicyOptions(jacobian_age=7))
    @test length(points)==1
    @test solver_options(f).newton_options.cantera_compatible==compatible
    @test solver_options(f).newton_options.jacobian_age==7
    counts=Int[]
    residuals=Float64[]
    for change_pressure in (false,true,false)
        _reuse_target_step!(f)
        change_pressure && (f.pressure*=1.000001)
        solve!(f;refine_grid=false,auto=false,cantera_compatible=compatible)
        push!(counts,solver_stats(f).jacobians)
        push!(residuals,norm(counterflow_residual!(similar(f.state),f),Inf))
        @test Arrhenius._counterflow_workspace(f).jac_age==0
    end
    # The two target-only changes use the existing factor. The pressure change
    # needs exactly one build. Either disabling reuse or ignoring pressure fails.
    @test 1 <= sum(counts) <= 1
    @test counts==[0,1,0]
    println("CONTROL_REUSE compatible=",compatible," jacobians=",counts," residual_inf=",residuals)
    return f
end

@testset "weighted counterflow Jacobian lifetime" begin
    seed=_reuse_test_flame()
    @testset "cold-start compact solver parity" begin
        for mechanism in ("h2o2","gri30")
            banded = mechanism == "h2o2" ? seed : _reuse_test_flame(mechanism)
            compact = _reuse_test_flame(mechanism;linear_solver=:block_tridiagonal)
            @test maximum(abs,banded.state-compact.state) < 1e-11
            for count in (:newton_iterations,:jacobians,:time_steps,:time_step_failures)
                @test getproperty(solver_stats(compact),count) == getproperty(solver_stats(banded),count)
            end
        end
    end
    @testset "compact continuation from the same flame" begin
        compact = deepcopy(seed)
        banded = deepcopy(seed)
        wb = CounterflowWorkspace(banded)
        wc = CounterflowWorkspace(compact;linear_solver=:block_tridiagonal)
        @test isempty(wc.band) && isempty(wc.jacobian)
        @test isempty(wb.properties.band) && isempty(wb.properties.steady_jacobian)
        @test isempty(wc.properties.perturbed) && isempty(wc.properties.residual_perturbed)
        @test isempty(wc.properties.correction)
        @test Base.summarysize(wc) < Base.summarysize(wb)
        # A nonzero residual makes solve! exercise the alternate factorization.
        compact.fuel_mass_flux *= 1.001
        banded.fuel_mass_flux = compact.fuel_mass_flux
        solve!(compact;linear_solver=:block_tridiagonal,refine_grid=false,auto=false)
        solve!(banded;refine_grid=false,auto=false)
        @test maximum(abs,compact.state-banded.state) < 1e-11
        compact.state .= banded.state
        opts = (;parameter=:inlet_flux_scale,steps=1,ds=.005)
        pc = last(pseudo_arclength!(compact;linear_solver=:block_tridiagonal,opts...))
        pb = last(pseudo_arclength!(banded;opts...))
        @test abs(pc.parameter-pb.parameter) < 1e-11
        @test maximum(abs,pc.state-pb.state) < 1e-11
        @test !haskey(Arrhenius._COUNTERFLOW_WORKSPACES,compact)
    end
    controlled=_test_control_reuse(seed,true)
    policy=NewtonPolicyOptions(steady_convergence=:weighted_step)
    opts=(;refine_grid=false,auto=false,newton_options=policy)
    # Inspect the actual workspace after entry checks and before the first
    # residual evaluation. The interrupt also tests invalidation on a throw.
    function valid_at_entry(f;options=opts,kwargs...)
        valid=Ref{Bool}()
        interrupt=function (count)
            w=Arrhenius._counterflow_workspace(f)
            valid[]=w.jac_valid
            @test w.jac_dt==Inf && w.jac_evals==0
            throw(StopJacobianProbe())
        end
        @test_throws StopJacobianProbe solve!(f;options...,interrupt,kwargs...)
        @test !Arrhenius._counterflow_workspace(f).jac_valid
        return valid[]
    end
    mc=Arrhenius.MultiTransportData(joinpath(@__DIR__,"..","mechanism","h2o2.yaml.multicomponent.npz"))
    mutations=(
        :pressure => f->(f.pressure*=1.000001),
        :fuel_temperature => f->(f.fuel_temperature+=1.),
        :oxidizer_temperature => f->(f.oxidizer_temperature+=1.),
        :grid => f->(f.grid[2]=nextfloat(f.grid[2])),
        :dependent_species => f->(f.dependent_species=mod1(f.dependent_species+1,f.gas.n_species)),
        :anchor => f->(f.anchor+=1),
        :radiation => f->set_radiation!(f,true),
        :emissivity => f->(f.boundary_emissivities=(.1,0.)),
        :gradient => f->(f.flux_gradient_basis=:mass),
        :soret => f->(f.soret_enabled=true),
        :transport => f->(f.transport_model=:multicomponent),
        :transport_data => f->(f.multicomponent_data=deepcopy(mc)),
        :fixed_temperature => f->(f.fixed_temperature=temperature(f)),
    )
    for (name,change!) in mutations
        @testset "$name" begin
            f=deepcopy(seed)
            f.multicomponent_data=mc
            if name in (:fuel_temperature,:oxidizer_temperature)
                set_radiation!(f,true;boundary_emissivities=(.3,.7))
            end
            solve!(f;opts...)
            @test Arrhenius._counterflow_workspace(f).jac_valid
            change!(f)
            @test !valid_at_entry(f)
        end
    end

    for side in (1,3)
        f=deepcopy(controlled)
        solve!(f;opts...)
        c=f.control_points
        j=findfirst(==(c[side]),f.grid)
        f.control_points=Base.setindex(c,f.grid[j+(side==1 ? 1 : -1)],side)
        @test !valid_at_entry(f)
    end
    f=deepcopy(seed)
    f.fixed_temperature=temperature(f)
    solve!(f;opts...)
    f.fixed_temperature[3]=nextfloat(f.fixed_temperature[3])
    @test !valid_at_entry(f)
    f=deepcopy(seed)
    solve!(f;opts...)
    @test !valid_at_entry(f;jacobian_mode=:finite_difference)

    f=deepcopy(seed)
    solve!(f;opts...)
    w=Arrhenius._counterflow_workspace(f)
    @test Arrhenius._counterflow_newton!(f,w;previous=copy(f.state),dt=1e-5,newton_options=policy)
    @test w.jac_valid && w.jac_dt==1e-5
    @test !valid_at_entry(f)
    solve!(f;opts...)
    @test valid_at_entry(f)
    solve!(f;opts...)
    @test !valid_at_entry(f;_transient_update! = (args...)->nothing)

    solve!(f;opts...)
    scale_counterflow_flame!(f;strain_factor=1.0001)
    @test !w.jac_valid
    solve!(f;opts...)
    @test_throws ErrorException solve!(f;opts...,max_points=1)
    @test !w.jac_valid
    solve!(f;opts...)
    f.state[1,4]+=.1
    @test !Arrhenius._counterflow_steady_impl!(f;newton_options=policy,
        newton_maxiters=1,max_time_steps=0)
    @test !w.jac_valid
    solve!(f;opts...)
    Arrhenius._counterflow_reset!(f,copy(f.grid))
    @test !w.jac_valid

    f=deepcopy(seed)
    solve!(f;opts...)
    w=Arrhenius._counterflow_workspace(f)
    @test Arrhenius._refine_flame!(f;ratio=4.,slope=.1,curve=.2)
    @test !w.jac_valid

    f=deepcopy(seed)
    solve!(f;opts...)
    w=Arrhenius._counterflow_workspace(f)
    work=Arrhenius._continuation_workspace(f.state)
    counterflow_residual!(work.r,f,f.state,w)
    Arrhenius._continuation_tangent!(f,w,work,Arrhenius._ContinuationStats(),
        f.state,f.fuel_mass_flux,:fuel_mass_flux,ones(size(f.state,1)),1.;
        analytic=true,fluxbase=nothing,direction=1)
    @test !w.jac_valid
    solve!(f;opts...)
    counterflow_residual!(work.r,f,f.state,w)
    @test_throws ArgumentError Arrhenius._continuation_tangent!(f,w,work,
        Arrhenius._ContinuationStats(),f.state,f.fuel_mass_flux,:inlet_flux_scale,
        ones(size(f.state,1)),1.;analytic=true,fluxbase=nothing,direction=1)
    @test !w.jac_valid
    solve!(f;opts...)
    # A restart-free run normally computes a tangent, so exercise the
    # pseudo-arclength finally block separately through its early residual error.
    @test_throws ArgumentError pseudo_arclength!(f;steps=1,tolerance=1e-20)
    @test !w.jac_valid
    solve!(f;opts...)
    curve=pseudo_arclength!(f;steps=1,tolerance=1e-7,ds=.01)
    @test length(curve)==2
    @test !w.jac_valid
    mktempdir() do dir
        checkpoint=joinpath(dir,"continuation.npz")
        save_continuation_checkpoint(checkpoint,f,first(curve);parameter=:fuel_mass_flux)
        solve!(f;opts...)
        @test w.jac_valid
        restore_continuation_checkpoint!(f,checkpoint)
        @test !w.jac_valid
    end
end

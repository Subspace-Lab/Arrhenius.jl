using Test, Arrhenius, LinearAlgebra

struct CounterflowTestInterrupt <: Exception end

# A linear residual gives Newton an exact step to the planted flow state.
struct CounterflowRoot{G,C}
    gas::G
    state::Matrix{Float64}
    pressure::Float64
    control_points::C
    target::Matrix{Float64}
end
function Arrhenius.counterflow_residual!(r,f::CounterflowRoot,u,w;kwargs...)
    @. r=u-f.target
    return r
end
function Arrhenius._counterflow_jacobian!(f::CounterflowRoot,u,w,r;kwargs...)
    fill!(w.band,0.)
    w.band[4size(u,1)-1,:].=1.
    return w.band
end

@testset "Counterflow solver controls" begin
    gas=CreateSolution(joinpath(@__DIR__,"..","mechanism","h2o2.yaml"))
    initial=CounterflowDiffusionFlame(gas;fuel="H2:1",oxidizer="O2:1",
        mdot_fuel=.5,mdot_oxidizer=3.,T_oxidizer=500.,grid=range(0.,.018;length=12))
    seed=deepcopy(initial)
    solve!(seed;refine_grid=false,max_time_steps=100)

    @testset "Controlled component bounds" begin
        f=deepcopy(seed)
        set_two_point_control!(f;temperature=1500.)
        u=f.state; n=gas.n_species; j=3
        bounds(k)=Arrhenius._cantera_counterflow_state_bounds(f,u,j,k)
        @test bounds(n+2)==(-1e20,1e20)
        @test bounds(n+3)==(-1e20,1e20)./Arrhenius._counterflow_Vscale
        @test bounds(n+4)==(-1e20,1e20)./Arrhenius._counterflow_Lscale
        rho=Arrhenius._flame_state_density(f,u,j)
        @test collect(bounds(n+5)) ≈ [-1e20,1e20].*rho

        u[n+2,1]=0.
        target=copy(u)
        target[n+2,1]=-1e-8 # Allowed by the controlled V bound, forbidden for Uo.
        model=CounterflowRoot(gas,u,f.pressure,f.control_points,target)
        trace=Tuple[]
        @test !Arrhenius._counterflow_newton!(model,CounterflowWorkspace(f);maxiters=1,
            newton_options=NewtonPolicyOptions(cantera_compatible=true),step_trace=trace)
        @test !only(trace)[1]
        @test iszero(u[n+2,1])
    end

    @testset "Native flow bounds, controlled=$controlled" for controlled in (false,true)
        f=deepcopy(seed)
        controlled && set_two_point_control!(f;temperature=1500.)
        B=size(f.state,1)
        rows=controlled ? (:Uo=>B-3,:V=>B-2,:m=>B) : (:V=>B-2,:m=>B)
        for (component,k) in rows, root in (2e5,-1.)
            @testset "$component root=$root" begin
                u=copy(f.state)
                u[k,1]=controlled && component==:V ? -1e-5/Arrhenius._counterflow_Vscale : 0.
                target=copy(u)
                target[k,1]=root
                starting_value=u[k,1]
                model=CounterflowRoot(gas,u,f.pressure,f.control_points,target)
                ok=Arrhenius._counterflow_newton!(model,CounterflowWorkspace(f);maxiters=3)
                allowed=root>0 || !controlled || component==:m
                @test ok==allowed
                @test u[k,1]==(allowed ? root : starting_value)
            end
        end
    end

    @testset "Interrupt sees accepted states" begin
        for entry in (:newton, :steady)
            f = deepcopy(initial)
            counts = Int[]
            function stop_direct(k)
                push!(counts,k)
                length(counts) == 2 && throw(CounterflowTestInterrupt())
            end
            if entry === :newton
                @test_throws CounterflowTestInterrupt Arrhenius._counterflow_newton!(f,CounterflowWorkspace(f);interrupt=stop_direct)
            else
                @test_throws CounterflowTestInterrupt Arrhenius._counterflow_steady!(f;newton_maxiters=1,interrupt=stop_direct)
            end
            @test counts == [1,2]
        end
        f=deepcopy(seed)
        f.state[1,3]+=1e-6
        start=copy(f.state); seen=Matrix{Float64}[]; counts=Int[]
        function stop_on_update(k)
            push!(counts,k)
            push!(seen,copy(f.state))
            k==2 && throw(CounterflowTestInterrupt())
            return -1
        end
        @test_throws CounterflowTestInterrupt solve!(f;refine_grid=false,interrupt=stop_on_update)
        @test counts==[1,2]
        @test seen[1]==start && seen[2]!=start
        @test seen[2]==f.state && !f.converged
        @test solver_stats(f).residual_evals>length(counts) # finite-difference calls were excluded

        # Fail the first steady attempt and interrupt its automatic recovery.
        f=deepcopy(initial); counts=Int[]
        function stop_in_recovery(k)
            push!(counts,k)
            isempty(f.fixed_temperature) || throw(CounterflowTestInterrupt())
        end
        @test_throws CounterflowTestInterrupt solve!(f;refine_grid=false,max_time_steps=0,
            newton_options=NewtonPolicyOptions(counterflow_steady_maxiters=1),interrupt=stop_in_recovery)
        @test counts==collect(1:length(counts)) && length(counts)>1
        @test solver_stats(f).recoveries==1
        @test !f.converged && isempty(f.fixed_temperature)
    end

    @testset "Adaptive continuation and rollback" begin
        f=deepcopy(seed)
        f.anchor=length(f.grid)-1
        z=copy(f.grid); anchor=f.anchor; start=copy(f.state)
        fluxes=(f.fuel_mass_flux,f.oxidizer_mass_flux)
        for criteria in ((;ratio=1.),(;slope=0.),(;curve=Inf),(;prune=.3))
            @test_throws ArgumentError two_point_control!(f;refine_grid=true,criteria...)
        end
        @test_throws ArgumentError two_point_control!(f;temperature_decrement_schedule=[1e5])
        @test f.grid==z && f.anchor==anchor && f.state==start && isnothing(f.control_points)

        Tmin,Tmax=extrema(temperature(f))
        target=Tmin+.6*(Tmax-Tmin)
        ctrl=set_two_point_control!(deepcopy(f);temperature=target).control_points
        inlet_stop=min(ctrl[2]-f.fuel_temperature,ctrl[4]-f.oxidizer_temperature)-50
        @test isempty(two_point_control!(f;refine_grid=true,temperature_decrement_schedule=[inlet_stop]))
        @test f.grid==z && f.anchor==anchor && f.state==start && isnothing(f.control_points) && f.converged
        @test (f.fuel_mass_flux,f.oxidizer_mass_flux)==fluxes

        # A later grid must actually have been installed before rollback.
        refined=Ref(false)
        function stop_after_regrid(k)
            if f.grid!=z
                refined[]=f.anchor!=anchor && f.grid[f.anchor]==z[anchor]
                throw(CounterflowTestInterrupt())
            end
        end
        @test_throws CounterflowTestInterrupt two_point_control!(f;refine_grid=true,
            max_steps=1,interrupt=stop_after_regrid)
        @test refined[]
        @test f.grid==z && f.anchor==anchor && f.state==start
        @test f.converged && isnothing(f.control_points)
        @test (f.fuel_mass_flux,f.oxidizer_mass_flux)==fluxes

        attempts=Ref(0)
        @test_throws "exceeds max_points" two_point_control!(f;refine_grid=true,max_points=length(z),
            interrupt=k->(k==1 && (attempts[]+=1)))
        @test attempts[]==1
        @test f.grid==z && f.anchor==anchor && f.state==start && isnothing(f.control_points) && f.converged
        @test (f.fuel_mass_flux,f.oxidizer_mass_flux)==fluxes
        @test_throws SingularException two_point_control!(f;interrupt=k->throw(SingularException(1)))

        # Loose criteria still insert nodes on this coarse seed.
        p=only(two_point_control!(f;max_steps=1,refine_grid=true,slope=.5,curve=.7,prune=0.))
        @test p.grid==f.grid && p.grid!==f.grid && p.grid!=z
        @test p.state==f.state && size(p.state,2)==length(p.grid)
        @test p.grid[p.left_control_index]==p.control_points[1]
        @test p.grid[p.right_control_index]==p.control_points[3]
    end
end

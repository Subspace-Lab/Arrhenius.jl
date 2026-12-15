using Test, Arrhenius, LinearAlgebra

@testset "One-point control bounds" begin
    n = 10
    low = -1e20/Arrhenius._counterflow_Vscale
    bounds = Arrhenius._counterflow_control_bounds
    @test bounds(low,n+2,n+5,n,true,true) === 0.
    @test bounds(low,n+2,n+5,n,true,false) === low
    @test bounds(low,n+2,n+4,n,true,false) === -1e-5/Arrhenius._counterflow_Vscale
end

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

    @testset "One-point control Jacobian reuse" begin
        f=deepcopy(seed)
        opts=(;refine_grid=false,cantera_compatible=true,max_time_steps=0)
        T=temperature(f)
        jc=argmax(T)-1
        flux_ratio=f.oxidizer_mass_flux/f.fuel_mass_flux
        set_one_point_control!(f;temperature=T[jc],mode=:fixed_ratio,flux_ratio,decrement=.5)
        solve!(f;opts...)
        w=Arrhenius._counterflow_workspace(f)
        @test w.jac_valid
        pin=f.one_point_control
        set_one_point_control!(f;temperature=temperature(f)[jc],mode=:fixed_ratio,flux_ratio,decrement=.005)
        @test w.jac_valid
        @test f.one_point_control == merge(pin,(T=f.one_point_control.T,))
        @test f.one_point_control.T != pin.T
        fresh=deepcopy(f)
        solve!(f;opts...)
        solve!(fresh;opts...)
        @test solver_stats(f).jacobians < solver_stats(fresh).jacobians
        @test norm(counterflow_residual!(similar(f.state),f),Inf) < 1e-8
        @test Arrhenius._one_point_coupling_converged(f,f.state)

        for (index,ratio) in ((jc-1,flux_ratio),(jc,nextfloat(flux_ratio)))
            solve!(f;opts...)
            @test w.jac_valid
            saved=f.one_point_control
            set_one_point_control!(f;temperature=temperature(f)[index],mode=:fixed_ratio,flux_ratio=ratio)
            @test w.jac_valid
            valid_at_entry=Ref(true)
            interrupt=function (_)
                valid_at_entry[]=w.jac_valid
                throw(CounterflowTestInterrupt())
            end
            @test_throws CounterflowTestInterrupt solve!(f;opts...,interrupt)
            @test !valid_at_entry[]
            f.one_point_control=saved
        end
    end

    @testset "Adaptive branch reversal" begin
        reversal=Arrhenius._two_point_branch_reversal
        @test !reversal(true,false,99.,100.,1000.,1001.)
        @test reversal(true,false,97.,100.,1000.,nextfloat(1000.))
        @test !reversal(true,false,97.,100.,1000.,1000.)
        @test reversal(true,false,98.,100.,1000.,1001.)
        @test !reversal(true,true,97.,100.,1000.,1001.)
        @test !reversal(false,false,97.,100.,1000.,1001.)

        # Peak temperature (K) and maximum strain (/s) at accepted steps
        # 130 through 187 of the unguarded 10 atm Li 2004 trajectory.
        trajectory=[
            (2017.9719668785742, 1.1275570072553968e7), (2002.7927564454849, 1.1275028131910477e7),
            (1988.7323492916366, 1.1262294858884683e7), (1974.0725535527163, 1.1234148906462964e7),
            (1958.7756031196718, 1.1197739430636432e7), (1944.670988457624, 1.1154449756085647e7),
            (1929.720380718432, 1.1096241936003555e7), (1913.9479470352026, 1.10116673836987e7),
            (1903.4465504614905, 1.09489021509483e7), (1889.739696163931, 1.0855985884770924e7),
            (1875.94556677718, 1.074940634827881e7), (1862.0404176189677, 1.0634179288256396e7),
            (1848.0674715477428, 1.05044944324166e7), (1834.0026442485726, 1.0367657989966273e7),
            (1819.846157556728, 1.0216541864500698e7), (1805.5973842744306, 1.0050131033644646e7),
            (1791.250875470532, 9.86713142195972e6), (1776.8151487152697, 9.666778036446549e6),
            (1762.2828561597414, 9.447670413460562e6), (1747.6595732856, 9.217669759436985e6),
            (1732.9406867295222, 8.990513034855528e6), (1718.131721137133, 8.741415531042695e6),
            (1703.2320855216542, 8.48518225494566e6), (1688.2403063220393, 8.211897523542155e6),
            (1673.1657150429583, 7.935967737379156e6), (1659.5885933459365, 7.677879478864003e6),
            (1645.9516302359934, 7.40626451955977e6), (1632.2492161452526, 7.131915217249462e6),
            (1618.4869814448782, 6.852323774503087e6), (1604.6714539015531, 6.567416907255892e6),
            (1590.8012579129972, 6.281088100987551e6), (1576.4382414148288, 5.984299344989288e6),
            (1562.0121202191942, 5.686191951063581e6), (1546.945678789723, 5.378446275801338e6),
            (1533.390095427126, 5.102253304663698e6), (1519.7802204326886, 4.825785864830934e6),
            (1506.0072507558123, 4.48497620032734e6), (1492.2577821066122, 4.205940476327384e6),
            (1478.4873888826787, 3.836580597522599e6), (1463.2498099712516, 3.4839727668219954e6),
            (1449.6974791742246, 3.2083345211513084e6), (1436.009721389647, 2.8880560303629804e6),
            (1422.3424461378436, 2.5582663770910027e6), (1406.7838677109182, 2.223007840296606e6),
            (1393.3893140056377, 1.9469584749488973e6), (1377.4382531270123, 1.5890233327002723e6),
            (1363.9951138285228, 1.3098886852185251e6), (1347.6624450449299, 994957.8875101809),
            (1330.22865266981, 686254.4532189695), (1308.7500227079506, 376699.9643558862),
            (1322.885683325137, 558706.7002066688), (1303.1950037950091, 316437.95407217194),
            (1313.0349731430638, 427233.11073636805), (1278.7169149840906, 102672.22063263202),
            (1281.883990820619, 118083.12458955133), (1289.7984072551117, 166608.06956737727),
            (1302.2254308523823, 281049.45785129204), (1983.6950023697716, 1.1214911263878578e7),
        ]
        old,strain=first(trajectory)
        amax=strain
        rejected=0
        for (j,(T,a)) in enumerate(trajectory[2:end])
            if reversal(true,false,strain,amax,old,T)
                rejected=130+j
                break
            end
            old,strain=T,a
            amax=max(amax,strain)
        end
        @test rejected==180
        @test (old,strain)==trajectory[179-129]
        failure=Arrhenius._two_point_failure_action
        @test failure(strain,amax,.1,false,20.,0,3)==(:stop,20.,0)
        step=20.
        for k in 1:3
            action,next_step,errors=failure(strain,amax,.01,false,step,k-1,3)
            @test next_step==.7step && errors==k
            @test action==(k==3 ? :exhausted : :retry)
            step=next_step
        end

        words(a)=reinterpret(UInt64,vec(a))
        counters(f)=[getfield(solver_stats(f),k) for k in fieldnames(typeof(solver_stats(f)))
                     if getfield(solver_stats(f),k) isa Int]
        for compatible in (false,true)
            f,g=deepcopy(seed),deepcopy(seed)
            guarded=two_point_control!(f;max_steps=3,cantera_compatible=compatible)
            tutorial=two_point_control!(g;max_steps=3,cantera_compatible=compatible,
                reject_branch_reversal=false)
            @test length(guarded)==length(tutorial)==3
            @test all(words(p.state)==words(q.state) && words(p.grid)==words(q.grid)
                      for (p,q) in zip(guarded,tutorial))
            @test length(counters(f))==11 && counters(f)==counters(g)
        end

        # This coarse controlled flame rises by 0.07 K at its seventh accepted point (solve 9).
        opts=(;max_steps=9,initial_temperature_decrement=100.,target_delta_Tmax=100.,
               unstable_control_spacing=.8,cantera_compatible=true)
        f=deepcopy(seed)
        accepted=two_point_control!(f;opts...)
        unguarded=two_point_control!(deepcopy(seed);opts...,reject_branch_reversal=false)
        @test length(accepted)==6 && length(unguarded)==7
        @test unguarded[7].max_temperature>unguarded[6].max_temperature
        @test words(f.state)==words(unguarded[6].state)
        @test words(f.grid)==words(unguarded[6].grid)
        @test f.control_points==unguarded[6].control_points && f.converged
        @test (f.fuel_mass_flux,f.oxidizer_mass_flux)==
              (unguarded[6].fuel_mass_flux,unguarded[6].oxidizer_mass_flux)
    end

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

    @testset "Automatic ladder retries failed refinement" begin
        f=deepcopy(seed)
        grids=Int[]
        function steady!(flow;kwargs...)
            push!(grids,length(flow.grid))
            return length(flow.grid)!=13
        end
        function refine!(flow;kwargs...)
            length(flow.grid) in (12,24) || return false
            z=range(first(flow.grid),last(flow.grid);length=length(flow.grid)+1)
            Arrhenius._counterflow_reset!(flow,collect(z))
            return true
        end
        try
            solve!(f;_steady_solve=steady!,_refine! = refine!)
        catch e
            # If the failed refined solve escapes the ladder, the checks below
            # should report both the missing retry and lack of convergence.
            e isa ErrorException && e.msg=="native counterflow solver failed on 13 points" || rethrow()
        end
        @test f.converged
        @test grids==[12,13,24,25]
        @test length(f.grid)==25
    end

    @testset "Automatic transport staging and restoration" begin
        mechanism=joinpath(@__DIR__,"..","mechanism","h2o2.yaml")
        data=MultiTransportData(mechanism*".multicomponent.npz",gas;mechanism)
        for model in (:multicomponent,:mixture_averaged)
            f=deepcopy(seed)
            set_transport!(f,model;data,soret=true)
            stages=Tuple{Symbol,Bool}[]
            function interrupt(k)
                stage=(f.transport_model,f.soret_enabled)
                (isempty(stages) || last(stages)!=stage) && push!(stages,stage)
            end
            solve!(f;refine_grid=false,interrupt)
            @test stages==[(:mixture_averaged,false),(model,true)]
            @test (f.transport_model,f.soret_enabled)==(model,true)
            @test f.converged
            @test norm(counterflow_residual!(similar(f.state),f),Inf)<1e-8

            requested=Arrhenius._counterflow_workspace(f)
            requested.jac_valid=true
            staged=Ref(requested)
            function stop_in_mix(k)
                @test (f.transport_model,f.soret_enabled)==(:mixture_averaged,false)
                staged[]=Arrhenius._counterflow_workspace(f)
                staged[].jac_valid=true
                throw(CounterflowTestInterrupt())
            end
            @test_throws CounterflowTestInterrupt solve!(f;refine_grid=false,interrupt=stop_in_mix)
            @test (f.transport_model,f.soret_enabled)==(model,true)
            @test !f.converged && !requested.jac_valid && !staged[].jac_valid
        end
    end

    @testset "Transport fallback starts from the original iterate" begin
        f=deepcopy(seed)
        mechanism=joinpath(@__DIR__,"..","mechanism","h2o2.yaml")
        data=MultiTransportData(mechanism*".multicomponent.npz",gas;mechanism)
        set_transport!(f,:multicomponent;data,soret=true)
        f.grid[2]=nextfloat(f.grid[2])
        f.state[1,3]=nextfloat(f.state[1,3])
        f.anchor=3
        grid,state=copy(f.grid),copy(f.state)
        fuel,oxidizer=copy(f.fuel_Y),copy(f.oxidizer_Y)
        mix_grids=Int[]
        function steady!(flow;timestep,kwargs...)
            if !flow.soret_enabled
                push!(mix_grids,length(flow.grid))
                flow.state[1,3]=0.5
                flow.grid[2]=nextfloat(flow.grid[2])
                flow.anchor=1
                timestep[]=1.0
                return false
            end
            @test flow.transport_model===:multicomponent
            @test reinterpret(UInt64,flow.grid)==reinterpret(UInt64,grid)
            @test reinterpret(UInt64,flow.state)==reinterpret(UInt64,state)
            @test flow.anchor==3 && isempty(flow.fixed_temperature)
            @test timestep[]==2e-5
            @test isequal(flow.fuel_Y,fuel) && isequal(flow.oxidizer_Y,oxidizer)
            return true
        end
        solve!(f;initial_time_step=2e-5,_steady_solve=steady!,_refine! = (args...;kwargs...)->false)
        @test mix_grids==[12,12,24,24,48,48]
        @test f.converged && f.soret_enabled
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

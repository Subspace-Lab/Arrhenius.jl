using Test, Arrhenius

function _check_counterflow_viscosity(gas)
    w=TransportWorkspace(gas)
    full=TransportWorkspace(gas)
    n=gas.n_species
    for (T,X) in ((300.,fill(1/n,n)),(1100.,[1.;zeros(n-1)]),
            (2400.,collect(1:n)./sum(1:n)))
        expected=first(mixture_transport!(full,gas,one_atm,T,X))
        actual=Arrhenius._mixture_viscosity!(w,gas,T,X)
        @test reinterpret(UInt64,actual)==reinterpret(UInt64,expected)
        @test (@allocated Arrhenius._mixture_viscosity!(w,gas,T,X))==0
        @test w.molecular_weights==gas.MW
        @test w.weight_quarter_ratio==full.weight_quarter_ratio
        @test w.inverse_phi_denominator==full.inverse_phi_denominator
    end
end

@testset "Counterflow viscosity matches the full Wilke evaluation" begin
    for mechanism in ("h2o2","gri30")
        _check_counterflow_viscosity(CreateSolution(joinpath(@__DIR__,"..","mechanism",mechanism*".yaml")))
    end
end

# Frozen assembly from 8dd96ffe. Preserve its T/Y-first order and full restores.
function _reference_counterflow_jacobian!(f,u,w,r;previous=nothing,dt=Inf,analytic=true)
    B,N=size(u); kl=ku=2B-1
    fill!(w.band,0)
    w.perturbed .= u
    p=w.properties
    hybrid=analytic && (f isa CounterflowDiffusionFlame || f isa Arrhenius.AbstractPremixedCounterflow) && !(f isa CatalyticImpingingJet)
    saved=(copy(p.X),copy(p.rho),copy(p.cp),copy(p.h),copy(p.source))
    for k in 1:B, color in 1:3
        for j in color:3:N
            w.steps[j]=1e-7*max(abs(u[k,j]),k==1 ? .1 : k<=f.gas.n_species+1 ? 1e-5 : .01)
            w.perturbed[k,j]=u[k,j]+w.steps[j]
        end
        hybrid ? counterflow_residual!(w.residual_perturbed,f,w.perturbed,w;
                previous,dt,update_transport=false,nodes=color:3:N,freeze_source=true,update_excess=false) :
            counterflow_residual!(w.residual_perturbed,f,w.perturbed,w;
                previous,dt,update_transport=false,nodes=color:3:N,update_excess=false)
        for j in color:3:N
            column=(j-1)*B+k
            for jj in max(1,j-1):min(N,j+1),kk in 1:B
                row=(jj-1)*B+kk
                w.band[kl+ku+1+row-column,column]=(w.residual_perturbed[kk,jj]-r[kk,jj])/w.steps[j]
            end
            w.perturbed[k,j]=u[k,j]
        end
        p.X .= saved[1]; p.rho .= saved[2]; p.cp .= saved[3]; p.h .= saved[4]; p.source .= saved[5]
    end
    hybrid && (Arrhenius._counterflow_chemistry_jacobian!(f,u,w) ||
        (Arrhenius._counterflow_stats(f).fd_jacobians+=1; COUNTERFLOW_STATS.fd_jacobians+=1;
         return _reference_counterflow_jacobian!(f,u,w,r;previous,dt,analytic=false)))
    return w.band
end

function _check_counterflow_band(f;analytic,previous=nothing,dt=Inf)
    u=f.state
    w=CounterflowWorkspace(f); reference=CounterflowWorkspace(f)
    r=similar(u); rr=similar(u)
    counterflow_residual!(r,f,u,w;previous,dt)
    counterflow_residual!(rr,f,u,reference;previous,dt)
    @test reinterpret(UInt64,r)==reinterpret(UInt64,rr)
    if f isa CounterflowDiffusionFlame
        # Establish the entry precondition directly: every nonthermal probe
        # sees exactly the properties of the full residual at u, including
        # flux with frozen transport coefficients and optically thin radiation.
        trial=copy(u); computed=similar(u); cached=similar(u)
        for k in f.gas.n_species+2:size(u,1)
            trial[k,2]+=1e-7
            counterflow_residual!(computed,f,trial,reference;previous,dt,update_transport=false,
                nodes=2:3:size(u,2),freeze_source=analytic,update_excess=false)
            counterflow_residual!(cached,f,trial,w;previous,dt,update_properties=false,update_excess=false)
            @test reinterpret(UInt64,cached)==reinterpret(UInt64,computed)
            trial[k,2]=u[k,2]
        end
        for field in (:X,:rho,:cp,:h,:source,:flux)
            @test reinterpret(UInt64,getproperty(w.properties,field))==
                reinterpret(UInt64,getproperty(reference.properties,field))
        end
        @test reinterpret(UInt64,w.radiative_heat_loss)==reinterpret(UInt64,reference.radiative_heat_loss)
    end
    expected=_reference_counterflow_jacobian!(f,u,reference,rr;previous,dt,analytic)
    # Also exercise a second build at the same base, as used for hybrid fallback.
    for _ in 1:2
        actual=Arrhenius._counterflow_jacobian!(f,u,w,r;previous,dt,analytic)
        @test reinterpret(UInt64,actual)==reinterpret(UInt64,expected)
    end
end

@testset "Counterflow band matches the frozen colored assembly" begin
    for (mechanism,fuel,oxidizer) in (("h2o2","H2:1","O2:1"),("gri30","CH4:1","O2:1,N2:3.76"))
        path=joinpath(@__DIR__,"..","mechanism",mechanism*".yaml")
        gas=CreateSolution(path)
        f=CounterflowDiffusionFlame(gas;fuel,oxidizer,mdot_fuel=.24,mdot_oxidizer=.72,
            grid=range(0.,.02;length=7))
        f.state[1,:]=[.3,1.,1.8,2.5,2.,1.2,.3]
        for controlled in (false,true)
            if controlled
                set_two_point_control!(f;temperature=1500.)
                set_radiation!(f,true;boundary_emissivities=(.3,.7))
            end
            for analytic in (true,false)
                @testset "$mechanism control=$controlled analytic=$analytic" begin
                    _check_counterflow_band(f;analytic,previous=copy(f.state),dt=1e-4)
                end
            end
        end
        sidecar=path*".multicomponent.npz"
        hash_source=path
        if mechanism=="gri30" && !isfile(sidecar) && haskey(ENV,"CANTERA_MULTICOMPONENT_REFERENCE")
            sidecar=joinpath(ENV["CANTERA_MULTICOMPONENT_REFERENCE"],"gri30-transport.npz")
            hash_source=nothing # The upstream YAML and repository YAML have different provenance.
        end
        if isfile(sidecar)
            f.multicomponent_data=MultiTransportData(sidecar,gas;mechanism=hash_source)
            for (model,basis,soret) in ((:mixture_averaged,:mass,false),
                    (:mixture_averaged,:mole,true),(:multicomponent,:mole,true))
                f.transport_model=model; f.flux_gradient_basis=basis; f.soret_enabled=soret
                _check_counterflow_band(f;analytic=true)
            end
            _check_counterflow_band(f;analytic=false)
        end
        if mechanism=="h2o2"
            twin=CounterflowTwinPremixedFlame(gas;reactants="H2:1.6,O2:1,AR:7",
                mdot=.12,T=373.,P=.05*one_atm,width=.2)
            _check_counterflow_band(twin;analytic=true)
        end
    end
end

@testset "Counterflow workspace lifetime and resizing" begin
    path=joinpath(@__DIR__,"..","mechanism","h2o2.yaml")
    gas=CreateSolution(path)
    makeflame()=CounterflowDiffusionFlame(gas;fuel="H2:1",oxidizer="O2:1",
        mdot_fuel=.24,mdot_oxidizer=.72,grid=range(0.,.02;length=7))
    f=makeflame(); cached=Arrhenius._counterflow_workspace
    w=cached(f)
    @test cached(f)===w
    scale_counterflow_flame!(f;strain_factor=1.2)
    @test cached(f)===w
    f.state[1,:]=[.3,1.,1.8,2.5,2.,1.2,.3]
    set_two_point_control!(f;temperature=1500.)
    controlled=cached(f)
    @test controlled!==w && size(controlled.scratch.r)==size(f.state)
    disable_two_point_control!(f)
    w=cached(f)
    @test w!==controlled
    f.grid=f.grid[1:end-1]; f.state=f.state[:,1:end-1]
    resized=cached(f)
    @test resized!==w && size(resized.scratch.r)==size(f.state)
    f.flux_gradient_basis=:mass
    w=cached(f)
    @test w!==resized
    data=MultiTransportData(path*".multicomponent.npz",gas;mechanism=path)
    f.multicomponent_data=data
    withdata=cached(f)
    @test withdata!==w
    f.multicomponent_data=deepcopy(data)
    replaced=cached(f)
    @test replaced!==withdata
    f.soret_enabled=true
    soret=cached(f)
    @test soret!==replaced
    f.transport_model=:multicomponent
    @test cached(f)!==soret
    # Keep every flame alive so eviction, independently of GC, bounds memory.
    limit=Arrhenius._COUNTERFLOW_WORKSPACE_CACHE_LIMIT
    flames=[CounterflowDiffusionFlame(gas;fuel="H2:1",oxidizer="O2:1",
        mdot_fuel=.5,mdot_oxidizer=3.,T_oxidizer=500.,width=.018,
        grid=range(0.,.018;length=12)) for _ in 1:limit+1]
    hot=first(flames)
    solve!(hot;refine_grid=false)
    hot_workspace=cached(hot)
    for other in @view flames[2:end]
        solve!(other;refine_grid=false)
        solve!(hot;refine_grid=false)
        @test cached(hot)===hot_workspace
        @test length(Arrhenius._COUNTERFLOW_WORKSPACES)<=limit
    end
    @test !haskey(Arrhenius._COUNTERFLOW_WORKSPACES,flames[2])
    @test haskey(Arrhenius._COUNTERFLOW_WORKSPACES,last(flames))
    @test all(flame->flame.converged,flames)

    @noinline function weak_cached_flame()
        temporary=makeflame()
        cached(temporary)
        return WeakRef(temporary)
    end
    weak=weak_cached_flame()
    GC.gc()
    @test isnothing(weak.value)
end

@testset "Steady entry discards a previous factorization and rate cache" begin
    gas=CreateSolution(joinpath(@__DIR__,"..","mechanism","h2o2.yaml"))
    f=CounterflowDiffusionFlame(gas;fuel="H2:1",oxidizer="O2:1",mdot_fuel=.24,mdot_oxidizer=.72)
    cold=deepcopy(f)
    w=Arrhenius._counterflow_workspace(f)
    counterflow_residual!(w.scratch.r,f,f.state,w)
    Arrhenius.reset!(solver_stats(f))
    for c in w.properties.rate_caches
        fill!(c.forward,NaN)
    end
    w.jac_valid=true; w.jac_age=0; w.jac_dt=1.; w.jac_evals=40
    fill!(w.jacobian,NaN)
    options=(;max_time_steps=0,newton_maxiters=1)
    @test Arrhenius._counterflow_steady_impl!(f;options...)==
        Arrhenius._counterflow_steady_impl!(cold;options...)
    @test w.jac_evals==Arrhenius._counterflow_workspace(cold).jac_evals==1
    @test reinterpret(UInt64,w.jacobian)==reinterpret(UInt64,Arrhenius._counterflow_workspace(cold).jacobian)
    @test reinterpret(UInt64,f.state)==reinterpret(UInt64,cold.state)
    @test all(k->getfield(solver_stats(f),k)==getfield(solver_stats(cold),k),fieldnames(CounterflowStats))
end

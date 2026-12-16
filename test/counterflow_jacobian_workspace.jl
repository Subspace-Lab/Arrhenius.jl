using Test, Arrhenius
using LinearAlgebra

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

# Independent reference: perturb one unknown and recompute the complete
# residual, including chemistry and every face coefficient, for each sign.
function _check_transport_jacobian(f)
    u=f.state; B,N=size(u); n=f.gas.n_species
    w=CounterflowWorkspace(f); ref=CounterflowWorkspace(f)
    r=similar(u); plus=similar(u); minus=similar(u); trial=copy(u)
    counterflow_residual!(r,f,u,w)
    p=w.properties
    fields=(p.conductivity,w.viscosity,p.diffusion_prefactor,p.thermal_diffusion,
        p.multi_prefactor,p.flux,p.X,p.rho,p.cp,p.h,p.source,w.radiative_heat_loss,w.planck_absorption)
    before=map(copy,fields)
    band=Arrhenius._counterflow_jacobian!(f,u,w,r;update_transport=true)
    @test all(isequal.(fields,before))
    block_workspace=CounterflowWorkspace(f;linear_solver=:block_tridiagonal)
    counterflow_residual!(r,f,u,block_workspace)
    blocks=Arrhenius._counterflow_jacobian!(f,u,block_workspace,r;update_transport=true)
    agree=true
    reference=zeros(B*N,B*N); actual=similar(reference); fill!(actual,0.0)
    for j in 1:N,k in 1:B
        h=cbrt(eps())*max(abs(u[k,j]),k<=n+1 ? .02 : .1)
        trial[k,j]=u[k,j]+h
        counterflow_residual!(plus,f,trial,ref;update_excess=false)
        trial[k,j]=u[k,j]-h
        counterflow_residual!(minus,f,trial,ref;update_excess=false)
        trial[k,j]=u[k,j]
        column=(j-1)*B+k
        reference[:,column].=vec(plus.-minus)./(2h)
        for i in max(1,j-1):min(N,j+1),l in 1:B
            row=(i-1)*B+l
            actual[row,column]=band[4B-1+row-column,column]
            agree &= isequal(actual[row,column],blocks[4B-1+row-column,column])
        end
    end
    @test agree
    block_errors=Float64[]
    for j in 1:N, i in max(1,j-1):min(N,j+1)
        rows=(i-1)*B+1:i*B; cols=(j-1)*B+1:j*B
        J=@view reference[rows,cols]
        push!(block_errors,norm(actual[rows,cols]-J,Inf)/norm(J,Inf))
    end
    column_error=maximum(norm(actual[:,i]-reference[:,i],Inf)/norm(reference[:,i],Inf)
                         for i in axes(actual,2))
    @info "Counterflow FD relative errors (n=$n, $(f.transport_model), $(f.flux_gradient_basis), Soret=$(f.soret_enabled)): max block=$(maximum(block_errors)), max column=$column_error"
    @test maximum(block_errors)<1e-6
    @test column_error<1e-6
end

@testset "Transport-updated counterflow Jacobian" begin
    for (mech,fuel) in (("h2o2","H2:1"),("gri30","CH4:1"))
        path=joinpath(@__DIR__,"..","mechanism",mech*".yaml")
        gas=CreateSolution(path); n=gas.n_species
        sidecar=path*".multicomponent.npz"
        if !isfile(sidecar) && haskey(ENV,"CANTERA_MULTICOMPONENT_REFERENCE")
            sidecar=joinpath(ENV["CANTERA_MULTICOMPONENT_REFERENCE"],mech*"-transport.npz")
        end
        data=isfile(sidecar) ? MultiTransportData(sidecar,gas) : nothing
        f=CounterflowDiffusionFlame(gas;fuel,oxidizer="O2:1",mdot_fuel=.24,mdot_oxidizer=.72,
            P=.001one_atm,grid=range(0.,.007;length=5))
        f.multicomponent_data=data
        f.state[1,:]=[.32,.63,.89,.72,.42]
        f.state[end-2,:]=[.02,.05,.08,.06,.03]
        f.state[end-1,:].=-.3
        f.state[end,:]=[.24,.16,.07,-.23,-.72]
        for j in axes(f.state,2)
            y=[1.5+.35sin(.73k+j)+.28cos(.4k-1.3j) for k in 1:n]
            f.state[2:n+1,j].=y.*((.97+.01j)/sum(y))
        end
        for (model,basis,soret) in ((:mixture_averaged,:mole,false),(:mixture_averaged,:mass,false),
                (:mixture_averaged,:mole,true),(:mixture_averaged,:mass,true),
                (:multicomponent,:mole,false),(:multicomponent,:mole,true))
            @testset "$mech $model $basis Soret=$soret" begin
                if (soret || model===:multicomponent) && isnothing(data)
                    @test_skip isfile(sidecar)
                else
                    f.transport_model=model; f.flux_gradient_basis=basis
                    f.soret_enabled=soret
                    _check_transport_jacobian(f)
                end
            end
        end
    end
end

@testset "Large Soret Wilke contraction" begin
    n=130
    H=[cos(.07i*j) for i in 1:n,j in 1:n]
    v=[.6+sin(.13i) for i in 1:n]
    viscosity=[1e-5*(1.1+.8cos(.3i)) for i in 1:n]
    for mw in (fill(32.0,n),collect(range(32.,63.99;length=n)))
        phi=[(1+sqrt(viscosity[i]/viscosity[j])*(mw[j]/mw[i])^.25)^2/
             sqrt(8*(1+mw[i]/mw[j])) for i in 1:n,j in 1:n]
        actual=similar(H)
        Arrhenius._soret_wilke_product!(actual,H,v,(;viscosity,phi),mw)
        reference=H*Diagonal(v)*phi
        @test norm(actual-reference,Inf)/norm(reference,Inf)<5e-14
    end
end

@testset "Signed and trace midpoint composition" begin
    path=joinpath(@__DIR__,"..","mechanism","h2o2.yaml")
    gas=CreateSolution(path); n=gas.n_species
    f=CounterflowDiffusionFlame(gas;fuel="H2:1",oxidizer="O2:1",mdot_fuel=.24,
        mdot_oxidizer=.72,grid=range(0.,.01;length=5))
    f.multicomponent_data=MultiTransportData(path*".multicomponent.npz",gas;mechanism=path)
    u=f.state; B,N=size(u)
    u[2:n+1,:].=0
    u[1,:]=[.4,.7,.9,.75,.35]
    u[2,:]=[.18,.26,.4,.6,1.]
    u[5,:]=[.79,.71,.59,.39,0.]
    u[6,:]=[-1e-5,-2e-5,0.,0.,0.]
    for soret in (false,true), basis in (:mass,:mole)
        f.soret_enabled=soret; f.flux_gradient_basis=basis
        full=CounterflowWorkspace(f); frozen=CounterflowWorkspace(f)
        rf=similar(u); rz=similar(u); trial=copy(u)
        counterflow_residual!(rf,f,u,full); counterflow_residual!(rz,f,u,frozen)
        A=zeros(6B-2,B*N)
        Arrhenius._counterflow_mixture_face_jacobian!(A,f,u,full)
        @test all(isfinite,A)
        # At the left boundary all transport dependence is in its one face.
        # Forward differences exercise the right-hand derivative at zero.
        for m in (1,2,5)
            differences=map((1.,.5)) do step
                h=step*1e-6
                trial[m+1,1]=u[m+1,1]+h
                counterflow_residual!(rf,f,trial,full;update_excess=false)
                counterflow_residual!(rz,f,trial,frozen;update_transport=false,update_excess=false)
                trial[m+1,1]=u[m+1,1]
                (rf[2:n+1,1]-rz[2:n+1,1])/h
            end
            reference=2differences[2]-differences[1]
            actual=[A[4B-1+k-m,m+1] for k in 1:n]
            @test norm(actual-reference,Inf)<2e-8*max(norm(reference,Inf),1e-2)
        end
        # Both endpoints of the last face have one pure species.
        trial[:,N-1]=trial[:,N]
        counterflow_residual!(rf,f,trial,full)
        @test all(isfinite,Arrhenius._counterflow_jacobian!(f,trial,full,rf;update_transport=true))
    end
    # A positive FD step would change both the clipped MC coefficient branch
    # and (at zero mass flux) the selected upwind enthalpy gradient.
    f.transport_model=:multicomponent; f.soret_enabled=true; f.flux_gradient_basis=:mole
    f.pressure=.001one_atm
    u[2:n+1,:].+=.015; u[6,:].=-1e-9; u[B,3]=0.0
    full=CounterflowWorkspace(f); ref=CounterflowWorkspace(f)
    rf=similar(u); trial=copy(u); pert=similar(u)
    counterflow_residual!(rf,f,u,full)
    A=Arrhenius._counterflow_jacobian!(f,u,full,rf;update_transport=true)
    for (k,j,rows) in ((6,1,2:n+1),(B,3,1:B))
        changes=map((-1e-6,-2e-6)) do h
            trial[k,j]=u[k,j]+h
            counterflow_residual!(pert,f,trial,ref;update_excess=false)
            trial[k,j]=u[k,j]
            (pert[rows,j]-rf[rows,j])/h
        end
        reference=2changes[1]-changes[2]
        actual=[A[4B-1+l-k,(j-1)*B+k] for l in rows]
        @test norm(actual-reference,Inf)<1e-6*max(norm(reference,Inf),1e-2)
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

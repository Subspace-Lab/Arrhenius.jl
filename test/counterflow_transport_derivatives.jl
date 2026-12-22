using Arrhenius, Test, LinearAlgebra

# Distinct inlet maxima and positive face midpoints keep both centered probes
# on the same branches, including at the signed and trace-negative nodes.
function _scaled_transport_fixture(gas,fuel)
    n=gas.n_species
    f=CounterflowDiffusionFlame(gas;fuel,oxidizer="O2:1",mdot_fuel=.24,mdot_oxidizer=.72,
        P=.01one_atm,grid=range(0.,.007;length=5))
    u=f.state
    u[1,:]=[.32,.63,.89,.72,.42]
    u[end-2,:]=[.02,.05,.08,.06,.03]
    u[end-1,:].=-.3
    u[end,:]=[.24,.16,.07,-.23,-.72]
    for j in axes(u,2)
        y=[1.5+.35sin(.73k+j)+.28cos(.4k-1.3j) for k in 1:n]
        y[j==1 ? 1 : 4]+=1
        u[2:n+1,j].=y.*((.96+.01j)/sum(y))
    end
    u[6,2]=-1e-8
    u[7,3]=-2e-4
    return f
end

function _check_scaled_kernels(gas,X,scales)
    w=TransportWorkspace(gas)
    mu_scale=isnothing(scales) ? nothing : scales.mu
    T=1100.
    mu=Arrhenius._mixture_viscosity!(w,gas,T,X,mu_scale)
    @test (@allocated Arrhenius._mixture_viscosity!(w,gas,T,X,mu_scale)) == 0
    for basis in (:mole,:mass)
        pair=Arrhenius._mixture_transport!(w,gas,one_atm,T,X,basis,Val(true),scales)
        @test first(pair) == mu
        @test (@allocated Arrhenius._mixture_transport!(w,gas,one_atm,T,X,basis,Val(true),scales)) == 0
    end
end

function _check_scaled_faces(f,reference)
    u=f.state
    n=f.gas.n_species
    w=CounterflowWorkspace(f)
    ref=CounterflowWorkspace(reference)
    counterflow_residual!(similar(u),f,u,w)
    counterflow_residual!(similar(u),reference,u,ref)
    p,q=w.properties,ref.properties
    # The reference scales the fits themselves. Only the ordinary diffusion
    # prefactor still needs a species multiplier, before the flux correction.
    @test p.transport.diffusion == q.transport.diffusion
    @test p.diffusion_prefactor ≈ f.transport_scales.D .* q.diffusion_prefactor rtol=1e-15
    mu_error=maximum(abs.(w.viscosity ./ ref.viscosity .- 1))
    lambda_error=maximum(abs.(p.conductivity ./ q.conductivity .- 1))
    @test mu_error < 1e-13
    @test lambda_error < 1e-13
    if f.soret_enabled
        thermal_error=norm(p.thermal_diffusion-q.thermal_diffusion,Inf)/norm(q.thermal_diffusion,Inf)
        @test thermal_error < 1e-13
    end

    # Off the mass-fraction simplex the left-node correction removes
    # sum(Y_left) times the uncorrected flux. Check conservation separately.
    Y=@view u[2:n+1,:]
    gradient=f.flux_gradient_basis===:mass ? Y : q.X
    dz=diff(f.grid)'
    flux=-f.transport_scales.D .* q.diffusion_prefactor .* diff(gradient;dims=2) ./ dz
    flux .-= Y[:,1:end-1] .* sum(flux;dims=1)
    if f.soret_enabled
        T=u[1,:]
        flux .-= q.thermal_diffusion .* (2diff(T) ./ (T[1:end-1]+T[2:end]))' ./ dz
    end
    @test p.flux ≈ flux rtol=1e-13
    normalized=copy(u)
    normalized[2:n+1,:].=Y ./ sum(Y;dims=1)
    counterflow_residual!(similar(u),f,normalized,w)
    @test all(j -> abs(sum(j)) <= 1e-13*sum(abs,j), eachcol(p.flux))
end

function _scaled_transport_matrix(f,linear_solver)
    u=f.state
    B=size(u,1)
    w=CounterflowWorkspace(f;linear_solver)
    r=counterflow_residual!(similar(u),f,u,w)
    band=Arrhenius._counterflow_jacobian!(f,u,w,r;update_transport=true)
    J=zeros(length(u),length(u))
    for c in eachindex(u), i in max(1,c-2B+1):min(length(u),c+2B-1)
        J[i,c]=band[4B-1+i-c,c]
    end
    return J
end

function _check_scaled_transport_jacobian(f)
    u=f.state
    J=_scaled_transport_matrix(f,:banded)
    @test isequal(J,_scaled_transport_matrix(f,:block_tridiagonal))

    # Recompute the full residual for each sign, including both inlet
    # excess-species equations. A column norm can hide errors in small rows.
    w=CounterflowWorkspace(f)
    plus=similar(u); minus=similar(u); trial=copy(u)
    fd=similar(J)
    for c in eachindex(u)
        h=cbrt(eps())*max(abs(u[c]),.1)
        trial[c]=u[c]+h
        counterflow_residual!(plus,f,trial,w)
        trial[c]=u[c]-h
        counterflow_residual!(minus,f,trial,w)
        trial[c]=u[c]
        fd[:,c].=(vec(plus).-vec(minus))./(2h)
    end
    error(a,b)=abs(a-b)/(2e-5+1e-5*abs(b))
    column_error=maximum(error.(J,fd))
    @test column_error <= 1

    v=reshape(sin.(1:length(u)),size(u))
    h=cbrt(eps())*.1
    counterflow_residual!(plus,f,u+h*v,w)
    counterflow_residual!(minus,f,u-h*v,w)
    directional_error=maximum(error.(J*vec(v),vec(plus-minus)/(2h)))
    @test directional_error <= 1
end

@testset "Scaled mixture transport and counterflow Jacobian" begin
    for (mech,fuel) in (("h2o2","H2:1"),("gri30","CH4:1"))
        path=joinpath(@__DIR__,"..","mechanism",mech*".yaml")
        gas=CreateSolution(path)
        ks=1:gas.n_species
        scales=(D=1 .+ .35sin.(1.2ks), lambda=1 .+ .27cos.(.8ks), mu=1 .+ .48cos.(1.5ks))
        X=ks ./ sum(ks)
        _check_scaled_kernels(gas,X,nothing)
        _check_scaled_kernels(gas,X,scales)

        sidecar=path*".multicomponent.npz"
        if mech=="gri30" && !isfile(sidecar) && haskey(ENV,"CANTERA_MULTICOMPONENT_REFERENCE")
            sidecar=joinpath(ENV["CANTERA_MULTICOMPONENT_REFERENCE"],"gri30-transport.npz")
        end
        data=mech=="h2o2" || isfile(sidecar) ? MultiTransportData(sidecar,gas) : nothing
        fitted=deepcopy(gas)
        fitted.trans.species_viscosities_poly .*= sqrt.(scales.mu)'
        fitted.trans.thermal_conductivity_poly .*= scales.lambda'
        fitted_data=deepcopy(data)
        isnothing(data) || (fitted_data.viscosity_poly .*= sqrt.(scales.mu)')
        f=_scaled_transport_fixture(gas,fuel)
        reference=_scaled_transport_fixture(fitted,fuel)
        for soret in (false,true), basis in (:mass,:mole)
            soret && isnothing(data) && continue
            @testset "$mech $basis Soret=$soret" begin
                set_transport!(f,:mixture_averaged;data,flux_gradient_basis=basis,soret,
                    transport_scales=scales)
                set_transport!(reference,:mixture_averaged;data=fitted_data,flux_gradient_basis=basis,soret)
                _check_scaled_faces(f,reference)
                _check_scaled_transport_jacobian(f)
            end
        end
    end
end

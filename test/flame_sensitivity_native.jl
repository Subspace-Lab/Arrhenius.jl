isdefined(@__MODULE__,:IonTransportTests) || include("ion_transport_native.jl")

module FlameSensitivityTests
using Arrhenius, LinearAlgebra, NPZ, Test
using ..IonTransportTests: fixture
const A = Arrhenius
const mechanism = joinpath(@__DIR__,"..","mechanism","h2o2.yaml")
const gas = CreateSolution(mechanism)
const data = MultiTransportData(mechanism*".multicomponent.npz",gas)
const X = "H2:1.1,O2:1,AR:5"
const block = :block_tridiagonal

function scales(n=gas.n_species)
    return (D=collect(range(.8,1.2;length=n)),lambda=collect(range(1.2,.9;length=n)),
        mu=collect(range(.9,1.1;length=n)))
end
function premixed(;kwargs...)
    FreeFlame(gas;X,width=.06,discretization=:conservative,multicomponent_data=data,kwargs...)
end

@testset "premixed transport multipliers and workspace isolation" begin
    s = scales()
    f = premixed(;transport_scales=s)
    s.D[1] = 2.0
    @test f.transport_scales == scales()
    w = A._take_flame_workspace(f)
    @test w === A._take_flame_workspace(f)
    set_transport!(f,:mixture_averaged;transport_scales=s)
    @test !A._flame_workspace_matches(w,f)
    @test A._take_flame_workspace(f) !== w
    b = A._take_flame_workspace(f;linear_solver=block)
    @test size(b.band) == size(b.steady_jacobian) == (0,0)
    @test A._flame_assembly(b) === b.blocks
    @test !A._flame_workspace_matches(b,f)
    @test A._take_flame_workspace(f;linear_solver=block) === b
    set_transport!(f,:mixture_averaged;soret=true,flux_gradient_basis=:mass)
    @test f.transport_scales == s
    f.converged = true
    @test_throws ArgumentError set_transport!(f,:multicomponent)
    @test f.converged && f.soret_enabled && f.transport_scales == s
    set_transport!(f,:multicomponent;transport_scales=nothing)
    @test f.transport_scales === nothing && !f.converged
    @test_throws ArgumentError premixed(;transport_model=:multicomponent,transport_scales=s)
    @test_throws ArgumentError premixed(;transport_scales=(D=s.D,lambda=s.lambda))
    @test_throws ArgumentError premixed(;transport_scales=merge(s,(bad=s.D,)))
    for bad in (ones(2),true,trues(length(s.D)),ones(length(s.D),1),
            fill(Inf,length(s.D)),fill(NaN,length(s.D)),zeros(length(s.D)),-s.D)
        @test_throws ArgumentError premixed(;transport_scales=merge(s,(mu=bad,)))
    end
    burner = BurnerFlame(gas;X,mdot=.1,discretization=:conservative,
        multicomponent_data=data,transport_scales=s)
    @test burner.transport_scales == s && burner.transport_scales.mu !== s.mu
    set_temperature_profile!(burner,[0.,.175,1.],[300.,620.,1600.];grid_policy=:adaptive)
    z,u = burner.grid,burner.state
    @test_throws ArgumentError set_transport!(burner,:mixture_averaged;soret=true,transport_scales=(;))
    @test burner.grid === z && burner.state === u && burner.profile_grid_policy === :adaptive
    @test !burner.soret_enabled && burner.transport_scales == s
    for flame in (premixed(),burner)
        mktempdir() do dir
            path = joinpath(dir,"premixed.npz")
            set_transport!(flame,:mixture_averaged;transport_scales=nothing)
            save_flame(path,flame)
            plain = npzread(path)
            @test String(copy(plain["format_utf8"])) == "arrhenius-premixed-flame-v1"
            @test !any(startswith(k,"transport_scales_") for k in keys(plain))
            set_transport!(flame,:mixture_averaged;transport_scales=s)
            scaled = joinpath(dir,"scaled.npz")
            save_flame(scaled,flame)
            restore_flame!(flame,path)
            @test isnothing(flame.transport_scales)
            restore_flame!(flame,scaled)
            @test flame.transport_scales == s
            state,grid,original = flame.state,flame.grid,flame.transport_scales
            for fault in (:partial,:invalid,:multi)
                a = npzread(scaled)
                fault === :partial && delete!(a,"transport_scales_lambda")
                fault === :invalid && (a["transport_scales_D"][1] = NaN)
                fault === :multi && (a["transport_utf8"] = A._flame_utf8(:multicomponent))
                npzwrite(path,a)
                @test_throws ArgumentError restore_flame!(flame,path)
                @test flame.state === state && flame.grid === grid && flame.transport_scales === original
            end
        end
    end
end

@testset "ionized transport and solver exclusions" begin
    mktempdir() do dir
        g,_,_ = fixture(dir)
        kw = (;T=900.,X="Ar:0.7,He:0.3")
        @test_throws ArgumentError FreeFlame(g;kw...,transport_scales=scales())
        @test_throws ArgumentError BurnerFlame(g;kw...,mdot=.1,transport_scales=scales())
        f = FreeFlame(g;kw...)
        @test_throws ArgumentError set_transport!(f,:ionized_gas;transport_scales=scales())
        @test_throws ArgumentError A.FlameWorkspace(f;linear_solver=block)
        @test_throws ArgumentError solve!(f;linear_solver=block)
    end
end

function stencil_error(f,linear_solver)
    u = f.state
    B,N = size(u)
    w = A.FlameWorkspace(f;linear_solver)
    r = flame_residual!(similar(u),f,u,w)
    saved = base_arrays(w,N)
    J = A._flame_speed_jacobian!(f,u,w,r,true)
    @test saved == base_arrays(w,N)
    # Center every column independently, testing each neighboring row block
    # separately so a large diagonal chemistry entry cannot hide face errors.
    wp = A.FlameWorkspace(f;linear_solver)
    p = copy(u)
    err = 0.0
    for j in 1:N, k in 1:B
        step = 1e-6*max(.1,abs(u[k,j]))
        p[k,j] = u[k,j]+step
        plus = flame_residual!(similar(u),f,p,wp)
        p[k,j] = u[k,j]-step
        minus = flame_residual!(similar(u),f,p,wp)
        p[k,j] = u[k,j]
        col = (j-1)*B+k
        for i in max(1,j-1):min(N,j+1)
            fd = (plus[:,i]-minus[:,i])/(2step)
            got = [J[4B-1+(i-1)*B+l-col,col] for l in 1:B]
            err = max(err,norm(got-fd,Inf)/max(1.0,norm(fd,Inf)))
        end
    end
    return err
end

base_arrays(w,N) = map(copy,(w.X,w.rho,w.cp,w.h,w.source,w.entropy[:,1:N],
    w.flux,w.conductivity,w.diffusion_prefactor,w.multi_prefactor,w.thermal_diffusion,
    w.conservative.density_diffusion,w.conservative.enthalpy,w.conservative.cp,
    w.conservative.species_flux,w.conservative.enthalpy_flux))

function face_fixture(basis,soret,thermal)
    s = scales()
    s.D .*= thermal ? 12.0 : .35
    f = premixed(;flux_gradient_basis=basis,soret,transport_scales=s,
        grid=collect(range(0.,.001,length=5)))
    # Signed trace, off-normalized composition, both signs of the mass flux.
    for j in 1:5
        f.state[:,j] .= [.46+.064j, .04-.004j, .00002, .00003, .15-.009j,
            .00005, .013j, .00004, -.00001, .77+.001j, j <= 2 ? -.23 : .31]
    end
    w = A.FlameWorkspace(f)
    flame_residual!(similar(f.state),f,f.state,w)
    for j in 1:4
        cp = sum(.25*(f.state[k+1,j]+f.state[k+1,j+1])*(w.cp[k,j]+w.cp[k,j+1])/gas.MW[k]
            for k in eachindex(gas.MW))
        @test (w.conductivity[j]/cp < minimum(w.conservative.density_diffusion[:,j])) == thermal
    end
    return f
end

@testset "Péclet centering and scaled diffusion stencil" begin
    for basis in (:mass,:mole), soret in (true,false), thermal in (true,false)
        f = face_fixture(basis,soret,thermal)
        err = stencil_error(f,thermal ? :banded : block)
        @info "Premixed stencil" basis soret thermal err
        @test err < 1e-6
    end
end

@testset "premixed block Newton" begin
    for disc in (:finite_difference,:conservative), soret in (false,true)
        f = premixed(;discretization=disc,soret)
        b = deepcopy(f)
        solve!(f)
        solve!(b;linear_solver=block)
        @test f.grid == b.grid
        @test norm(f.state-b.state,Inf) < 1e-11
        @test abs(flame_speed(f)-flame_speed(b)) < 1e-11
        @test solver_options(b).linear_solver === block
        @test all(w -> isempty(w.band) && isempty(w.steady_jacobian),b.workspace)
        calls = solver_stats(b).newton_calls
        @test_throws ArgumentError solve!(b;linear_solver=:invalid)
        @test calls == solver_stats(b).newton_calls > 0
        @test_throws ArgumentError A.FlameWorkspace(f;linear_solver=:invalid)
    end
    staged = premixed(;discretization=:finite_difference,soret=true)
    solve!(staged;auto=true,linear_solver=block)
    @test staged.converged && staged.soret_enabled && all(w -> isempty(w.band),staged.workspace)
    f = BurnerFlame(gas;X,mdot=.1)
    b = deepcopy(f)
    solve!(f)
    solve!(b;linear_solver=block)
    @test f.grid == b.grid
    @test norm(f.state-b.state,Inf) < 1e-11
    @test abs(velocity(f)[1]-velocity(b)[1]) < 1e-11
end

@testset "reaction projection excludes the constraint and includes the outlet" begin
    f = premixed()
    f.dependent_species = 1 # H2 reacts. The usual dependent species Ar is inert.
    w = A.FlameWorkspace(f)
    u = f.state
    u[2:end-1,end] .= u[2:end-1,4]
    flame_residual!(similar(u),f,u,w)
    phi = zeros(size(u))
    phi[2,end] = 1
    @test iszero(A._flame_speed_projection(f,u,w,phi,:overall))
    phi[3,end] = 1
    @test !iszero(A._flame_speed_projection(f,u,w,phi,:overall))
end

function rate_change!(f,i,delta)
    r = f.gas.reaction
    r.Arrhenius_coeffs[i,1] *= exp(delta)
    slot = findfirst(==(i),r.index_falloff)
    isnothing(slot) || (r.Arrhenius_0[slot,1] *= exp(delta))
end

# Remove cached base-temperature reaction rates from the copy. The perturbed
# mechanism must be evaluated afresh. Keep the mesh and anchor fixed for the
# derivative of these discrete equations.
function solve_fd(change!,f;step=.005)
    speeds = map((-step,step)) do delta
        p = deepcopy(f)
        p.workspace = nothing
        change!(p,delta)
        solve!(p;refine_grid=false,domain_check=false)
        @test p.converged && p.grid == f.grid
        @test A._flame_newton!(p,A.FlameWorkspace(p);tolerance=1e-11)
        flame_speed(p)
    end
    return log(speeds[2]/speeds[1])/(2step)
end

function check_rates(f)
    grid,u,work = f.grid,f.state,f.workspace
    z,state = copy(grid),copy(u)
    timing,out = Ref{Any}(),Ref{Any}()
    s = flame_speed_sensitivities(f;timing,adjoint_out=out)
    b = flame_speed_sensitivities(f;solver=block)
    @test norm(s-b,Inf) < 1e-11
    @test timing[].solver === out[].solver === :banded
    @test timing[].n_grid == length(grid) && timing[].n_eq == size(u,1)
    @test timing[].n_reactions == length(s) == f.gas.n_reactions
    @test timing[].total_s >= timing[].jac_s > 0
    @test timing[].adjoint_residual == out[].adjoint_residual <= 1e-10*max(1,norm(out[].rhs,Inf))
    @test out[].flame_speed == flame_speed(f)
    @test eltype(out[].phi_u) === (out[].refined ? BigFloat : Float64)
    @test iszero(out[].rhs[:,2:end])
    @test out[].rhs[1,1] == inv(u[1,1]) && out[].rhs[end,1] == inv(u[end,1])
    MW = f.gas.MW
    @test out[].rhs[2:end-1,1] ≈ 1 ./ (MW .* sum(u[2:end-1,1]./MW))
    @test f.converged && f.grid === grid && f.state === u && f.workspace === work
    @test f.grid == z && f.state == state
    frozen = flame_speed_sensitivities(f;update_transport=false)
    @test norm(frozen-flame_speed_sensitivities(f;solver=block,update_transport=false),Inf) < 1e-11
    @test norm(s-frozen,Inf) > 1e-5
    high = flame_speed_sensitivities(f;falloff_mode=:high_p)
    low = flame_speed_sensitivities(f;falloff_mode=:low_p)
    falloff = f.gas.reaction.index_falloff
    @test norm(high+low-s,Inf) < 1e-12
    @test iszero(low[setdiff(eachindex(s),falloff)])
    @test !iszero(low[falloff])
    @info "Adjoint checks" n=length(MW) solver_error=norm(s-b,Inf) split_error=norm(high+low-s,Inf) timing=timing[]
    top = sortperm(abs.(s);rev=true)[1:2]
    push!(top,falloff[argmax(abs.(s[falloff]))])
    for i in unique(top)
        fd = solve_fd((p,delta)->rate_change!(p,i,delta),f)
        err = abs(s[i]/fd-1)
        @info "Premixed rate sensitivity" n=length(MW) f.transport_model i adjoint=s[i] fd err
        @test err < 5e-4
    end
    return out[].phi_u
end

function change_scale!(f,key,i,delta)
    s = deepcopy(f.transport_scales)
    s[key][i] *= exp(delta)
    set_transport!(f,:mixture_averaged;transport_scales=s,soret=true)
end

@testset "conservative speed adjoint and transport pullbacks" begin
    f = premixed(;soret=true,transport_scales=scales())
    @test_throws ArgumentError flame_speed_sensitivities(f)
    bad = premixed(;discretization=:finite_difference)
    bad.converged = true
    @test_throws ArgumentError flame_speed_sensitivities(bad)
    solve!(f;slope=.16,curve=.26)
    @test_throws ArgumentError flame_speed_sensitivities(f;solver=:bad)
    @test_throws ArgumentError flame_speed_sensitivities(f;falloff_mode=:bad)
    for k in (1,size(f.state,1)), value in (0.0,-1.0,Inf,NaN)
        old = f.state[k,1]
        f.state[k,1] = value
        @test_throws ArgumentError flame_speed_sensitivities(f)
        f.state[k,1] = old
    end
    saved = copy(f.state[:,1])
    f.state[2:end-1,1] .= 0.0
    @test_throws ArgumentError flame_speed_sensitivities(f)
    f.state[:,1] .= saved
    phi = check_rates(f)
    for (key,i) in ((:D,1),(:lambda,9),(:mu,1))
        step = 1e-5
        a,b = map((-step,step)) do delta
            p = deepcopy(f)
            change_scale!(p,key,i,delta)
            flame_residual!(similar(p.state),p)
        end
        adjoint = -dot(phi,(b-a)/(2step))
        fd = solve_fd((p,delta)->change_scale!(p,key,i,delta),f)
        err = abs(adjoint/fd-1)
        @info "Premixed transport pullback" key i adjoint fd err
        @test err < 1e-3
    end
    multi = premixed(;soret=true,transport_model=:multicomponent)
    solve!(multi;slope=.16,curve=.26)
    check_rates(multi)
    gri = CreateSolution(joinpath(@__DIR__,"..","mechanism","gri30.yaml"))
    methane = FreeFlame(gri;X="CH4:1,O2:2,N2:7.52",width=.04,discretization=:conservative)
    solve!(methane;slope=.16,curve=.26)
    check_rates(methane)
end

@testset "block factor reuse and transient mask" begin
    f = BurnerFlame(gas;X,mdot=.1,discretization=:conservative)
    set_temperature_profile!(f,[0.,1.],[300.,1400.])
    B,N = size(f.state)
    w = A.FlameWorkspace(f;linear_solver=block)
    # Poison the stencil to detect missing entries on reassembly.
    fill!(w.blocks,NaN)
    r = flame_residual!(similar(f.state),f,f.state,w)
    @test A._flame_jacobian(f,f.state,w,r) === w.blocks
    @test A._flame_matrix_isfinite(w.blocks,B)
    fill!(w.blocks,0.)
    for D in w.blocks.D, k in 1:B
        D[k,k] = 2.0
    end
    base = deepcopy(w.blocks.D)
    for rdt in (1e3,0.)
        piv = A._flame_factorize!(f,w,rdt)
        v = A._flame_backsolve!(w,piv,ones(B*N),2B-1)
        expected = [inv(2.0-(1 < j < N && 1 < k < B && k != f.dependent_species+1 ?
            rdt*A._flame_timescale : 0.0)) for k in 1:B,j in 1:N]
        @test reshape(v,B,N) ≈ expected
        @test w.blocks.D == base && w.jacobian_valid[] && w.jacobian_rdt[] == rdt
    end
    fill!(w.blocks,0.)
    @test_throws SingularException A._flame_factorize!(f,w,1.)
    @test !w.jacobian_valid[] && isnan(w.jacobian_rdt[])
end

@testset "transport probe restoration for both matrix formats" begin
    for model in (:mixture_averaged,:multicomponent), solver in (:banded,block)
        f = premixed(;transport_model=model,soret=true)
        u = f.state
        B,N = size(u)
        w = A.FlameWorkspace(f;linear_solver=solver)
        r = flame_residual!(similar(u),f,u,w)
        saved = base_arrays(w,N)
        J = A._flame_assembly(w)
        fill!(J,NaN)
        A._flame_transport_probes!(J,f,u,w,r,axes(u,1))
        @test saved == base_arrays(w,N)
        @test all(isfinite(J[4B-1+(i-j)*B+k-l,(j-1)*B+l])
            for j in 1:N for i in max(1,j-1):min(N,j+1) for k in 1:B for l in 1:B)
    end
end

@testset "rejected conservative assembly uses complete probes" begin
    f = premixed()
    u = f.state
    for solver in (:banded,block), update in (false,true)
        w = A.FlameWorkspace(f;linear_solver=solver)
        r = flame_residual!(similar(u),f,u,w)
        # Poison a derived flux input that the residual recomputes on each probe.
        # This rejects the analytic stencil without changing the physical state.
        w.conservative.enthalpy[3] = NaN
        @test !A._conservative_flame_jacobian!(f,u,w,r)
        before = solver_stats(f).residual_evals
        J = A._flame_speed_jacobian!(f,u,w,r,update)
        @test solver_stats(f).residual_evals-before == (update ? 6 : 3)*size(u,1)
        @test isnothing(w.auto_species[])
        @test A._flame_matrix_isfinite(J,size(u,1))
    end
end
end

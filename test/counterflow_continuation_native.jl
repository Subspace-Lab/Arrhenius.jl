using Test, Arrhenius, NPZ, LinearAlgebra

function _one_point_test_catalytic_jet(gas)
    n = gas.n_species
    # An inert one-site mechanism suffices for testing control dispatch.
    empty_reactions = zeros(n+1,0)
    elements = vcat(["Pt"],gas.elements)
    elemental = zeros(length(elements),n+1)
    elemental[1,1] = 1.
    elemental[2:end,2:end] = gas.ele_matrix
    coefficients = zeros(n+1,15)
    coefficients[:,1] .= 298.15
    surface = SurfaceMechanism("site",vcat(["PT"],gas.species_names),elements,1,n,
        2e-5,[1.],vcat([195.084],gas.MW),elemental,empty_reactions,empty_reactions,
        empty_reactions,empty_reactions,zeros(0,3),Bool[],zeros(1,0),zeros(1,0),
        zeros(1,0,4),Int[],Float64[],Float64[],Bool[],fill(2,n+1),coefficients,
        fill(one_atm,n+1),Float64[],[1.],fill(1/n,n),900.,one_atm,"")
    return CatalyticImpingingJet(gas,surface;reactants="H2:1,AR:4",mdot=.06,T_inlet=900.,T_surface=900.)
end

@testset "One-point control equations" begin
    gas = CreateSolution(joinpath(@__DIR__,"..","mechanism","h2o2.yaml"))
    seed = CounterflowDiffusionFlame(gas;fuel="H2:1",oxidizer="O2:1",
        mdot_fuel=.5,mdot_oxidizer=3.,T_oxidizer=500.,grid=range(0.,.018;length=12))
    solve!(seed;refine_grid=false,max_time_steps=100)
    dilute = CounterflowDiffusionFlame(gas;fuel="H2:1,AR:2",oxidizer="O2:1,AR:3.76",
        mdot_fuel=.08,mdot_oxidizer=.09,width=.018,grid=range(0.,.018;length=24))
    solve!(dilute;refine_grid=false)
    n = gas.n_species
    function check_jacobian(f, label)
        u = f.state
        w = CounterflowWorkspace(f)
        r = counterflow_residual!(similar(u),f,u,w)
        analytic = copy(Arrhenius._counterflow_jacobian!(f,u,w,r;analytic=true))
        finite_difference = Arrhenius._counterflow_jacobian!(f,u,w,r;analytic=false)
        relative_error = norm(analytic-finite_difference)/norm(finite_difference)
        @info "One-point Jacobian" label relative_error
        @test relative_error < 1e-6
    end
    for mode in (:fixed_fuel,:fixed_oxidizer,:equal_velocity,:equal_momentum,:fixed_ratio)
        @testset "$mode" begin
            f = deepcopy(seed)
            if mode in (:equal_velocity,:equal_momentum)
                f = deepcopy(dilute)
                f.oxidizer_mass_flux = f.fuel_mass_flux*Arrhenius._one_point_reservoir_ratio(f,mode)
                solve!(f;refine_grid=false,auto=false)
            end
            side = mode === :fixed_fuel ? :oxidizer : :fuel
            T = temperature(f)
            peak = argmax(T)
            jc = side === :fuel ? peak-1 : peak+1
            if mode === :equal_velocity
                # A lower fuel-side crossing gives a well-conditioned pin on
                # this coarse, diluted flame with the inlet velocities tied.
                target = minimum(T)+.6*(maximum(T)-minimum(T))
                jc = Arrhenius._counterflow_crossing(T,f.grid,target,true)
            end
            set_one_point_control!(f;temperature=T[jc],mode,side,decrement=.5)
            @test f.one_point_control.z == f.grid[jc]
            coupled = mode in Arrhenius._coupled_flux_modes
            @test size(f.state,1) == n+4+coupled
            if mode in (:equal_velocity,:equal_momentum)
                for inlet in (:fuel_Y,:oxidizer_Y)
                    changed=deepcopy(f)
                    Y=getproperty(changed,inlet)
                    Y .*= .9
                    Y[findfirst(==("AR"),gas.species_names)] += .1
                    @test_throws ArgumentError Arrhenius._validate_one_point_grid(changed)
                end
            end
            if mode === :fixed_ratio
                one = f.one_point_control
                key = Arrhenius._counterflow_jacobian_fingerprint(f,true)
                f.one_point_control = merge(one,(ratio=nextfloat(one.ratio),))
                @test Arrhenius._counterflow_jacobian_fingerprint(f,true) != key
                f.one_point_control = merge(one,(T=one.T-1.,))
                @test Arrhenius._counterflow_jacobian_fingerprint(f,true) == key
                f.one_point_control = one
            end
            check_jacobian(f,mode)
            if mode === :fixed_oxidizer
                @test_throws ArgumentError scale_counterflow_flame!(f;strain_factor=2.)
                @test_throws ArgumentError set_two_point_control!(f;temperature=T[jc])
                @test_throws ArgumentError pseudo_arclength!(f)
                mktempdir() do dir
                    path = joinpath(dir,"flame.npz")
                    @test_throws ArgumentError save_flame(path,f)
                    @test !isfile(path)
                    save_flame(path,seed)
                    restored = restore_flame!(deepcopy(f),path)
                    @test isnothing(restored.one_point_control)
                    @test isequal(restored.state,seed.state)
                end
            end
            solve!(f;refine_grid=false,cantera_compatible=mode===:fixed_ratio,
                loglevel=mode===:fixed_ratio ? 3 : 0)
            @test solver_stats(f).last_solve_options.auto === false
            residual = norm(counterflow_residual!(similar(f.state),f),Inf)
            @info "One-point mode solve" mode residual N=length(f.grid)
            @test residual < 1e-8
            @test Arrhenius._one_point_coupling_converged(f,f.state)
            @test mode !== :fixed_fuel || f.fuel_mass_flux === seed.fuel_mass_flux
            @test mode !== :fixed_oxidizer || f.oxidizer_mass_flux === seed.oxidizer_mass_flux
            disable_one_point_control!(f)
            @test size(f.state,1) == n+4
            @test norm(counterflow_residual!(similar(f.state),f),Inf) < 1e-8
        end
    end
    rates = extinction_strain_rates(seed)
    @test rates.max_axial_strain_rate === strain_rate(seed,:max)
    @test rates.global_strain_rate === strain_rate(seed,:mean)
    @test rates.characteristic_strain_rate === nothing

    reactants = "H2:1,O2:1,AR:5"
    twin = CounterflowTwinPremixedFlame(gas;reactants,mdot=.2,width=.02,
        grid=range(0.,.02;length=12))
    @testset "Opposed premixed one-point control" begin
        f=CounterflowPremixedFlame(gas;reactants="H2:1.6,O2:1,AR:7",mdot_reactants=.12,
            mdot_products=.06,T_reactants=373.,P=.05*one_atm,width=.2)
        for flame in (f,twin)
            @test_throws ArgumentError set_two_point_control!(flame;temperature=1000.)
        end
        solve!(f)
        flux=f.oxidizer_mass_flux
        T=temperature(f)
        target=f.fuel_temperature+.6*(maximum(T)-f.fuel_temperature)
        set_one_point_control!(f;temperature=target,mode=:fixed_oxidizer,decrement=.05)
        solve!(f;refine_grid=false,max_time_steps=0)
        @test f.converged && f.oxidizer_mass_flux === flux
        @test norm(counterflow_residual!(similar(f.state),f),Inf) < 1e-8
        rates=extinction_strain_rates(f)
        @test rates.max_axial_strain_rate == max(rates.fuel_max_strain_rate,rates.oxidizer_max_strain_rate) > 0
        v=velocity(f)
        @test rates.global_strain_rate == (abs(first(v))+abs(last(v)))/(last(f.grid)-first(f.grid))
    end
    solve!(twin;refine_grid=false,auto=false)
    set_one_point_control!(twin;side=:symmetry,decrement=.5)
    @test twin.one_point_control.z === last(twin.grid)
    check_jacobian(twin,:symmetry)
    solve!(twin;refine_grid=false)
    @test abs(temperature(twin)[end-1]-twin.one_point_control.T) < 1e-10
    @test abs(temperature(twin)[end]-twin.one_point_control.T) < 1e-10
    @test twin.oxidizer_mass_flux === 0.
    disable_one_point_control!(twin)
    @test norm(counterflow_residual!(similar(twin.state),twin),Inf) < 1e-8

    cold = CounterflowTwinPremixedFlame(gas;reactants,mdot=.2,width=.02,
        grid=range(0.,.02;length=5))
    cold.state[1,:] .= cold.fuel_temperature/1000
    @test extinct(cold)
    @test isnan(extinction_strain_rates(cold).characteristic_strain_rate)

    # The flat interior has no slope/curvature signal to keep its control node.
    plateau = CounterflowTwinPremixedFlame(gas;reactants,mdot=.2,width=.02,
        grid=range(0.,.02;length=8))
    plateau.state[1,:] .= [.3,.7,.9,.9,.9,.9,.9,.9]
    plateau.state[2:end,:] .= plateau.state[2:end,1]
    plateau.state[end,:] .= 0.
    set_one_point_control!(plateau;temperature=900.)
    z = plateau.grid[4]
    plateau.one_point_control = merge(plateau.one_point_control,(;z))
    keep = fill(-1,length(plateau.grid))
    Arrhenius._flame_refine_protect!(keep,plateau.flow)
    @test keep[4] == 1
    @test Arrhenius._refine_axisymmetric!(plateau;ratio=3.,slope=.2,curve=.3,
        prune=.1,grid_min=1e-10,max_points=100)
    @test z in plateau.grid

    for jet in (ImpingingJet(gas;reactants,mdot=.2,width=.02), _one_point_test_catalytic_jet(gas))
        before = (copy(jet.grid), copy(jet.state), jet.converged, jet.one_point_control)
        @test_throws ArgumentError set_one_point_control!(jet;temperature=900.)
        @test_throws ArgumentError disable_one_point_control!(jet)
        @test isequal((jet.grid,jet.state,jet.converged,jet.one_point_control),before)
    end
end

@testset "One-point continuation, handoff and rollback" begin
    gas = CreateSolution(joinpath(@__DIR__,"..","mechanism","h2o2.yaml"))
    f = CounterflowDiffusionFlame(gas;fuel="H2:1",oxidizer="O2:1",
        mdot_fuel=.5,mdot_oxidizer=3.,T_oxidizer=500.,grid=range(0.,.018;length=12))
    solve!(f;refine_grid=false)
    @test one_point_stats(f).termination_reason === :not_run
    two = only(two_point_control!(f;max_steps=1,temperature_decrement_schedule=[.5]))
    @test f.converged && f.control_points == two.control_points
    initial_z = two.control_points[1]
    seed = deepcopy(f)
    point = only(one_point_control!(f;mode=:fixed_ratio,direction=1,max_steps=1,
        temperature_decrement_schedule=[.25],max_time_steps=0))
    @test f.converged && isnothing(f.control_points)
    @test point isa OnePointControlPoint && point.step == 1
    @test point.control_z == initial_z
    @test point.control_temperature ≈ temperature(seed)[two.left_control_index]+.25 atol=1e-10
    @test point.grid == f.grid && point.grid !== f.grid
    @test point.state == f.state && point.state !== f.state
    @test one_point_stats(f).accepted_steps == 1
    @test one_point_stats(f).termination_reason === :schedule_complete
    @test one_point_stats(deepcopy(f)).termination_reason === :not_run
    @test solver_options(f).auto === false

    snapshot(x) = (;state=copy(x.state),grid=copy(x.grid),x.one_point_control,x.control_points,
        x.fuel_mass_flux,x.oxidizer_mass_flux,x.converged)
    before = snapshot(f)
    stats = one_point_stats(f)
    @test_throws ArgumentError one_point_control!(f;direction=0)
    @test one_point_stats(f) == stats
    @test_throws ErrorException one_point_control!(f;max_steps=1,max_points=5)
    @test isequal(snapshot(f),before)
    @test one_point_stats(f).termination_reason === :error

    marker = ErrorException("native counterflow continuation solver did not converge")
    caught = try
        one_point_control!(f;max_steps=2,interrupt=_ -> throw(marker))
        nothing
    catch err
        err
    end
    @test caught === marker
    @test one_point_stats(f).termination_reason === :interrupt
    @test one_point_stats(f).rejected_steps == 1
    @test isequal(snapshot(f),before)
    @test Arrhenius._is_recoverable_one_point_error(marker)
    @test Arrhenius._is_recoverable_one_point_error(LinearAlgebra.LAPACKException(1))
    @test !Arrhenius._is_recoverable_one_point_error(LinearAlgebra.LAPACKException(-1))
    @test !Arrhenius._is_recoverable_one_point_error(ErrorException("axisymmetric refinement exceeds max_points=5"))
    @test !Arrhenius._is_recoverable_one_point_error(ArgumentError("invalid grid"))
    @test !Arrhenius._is_recoverable_one_point_error(InterruptException())

    reactants = "H2:1,O2:1,AR:5"
    twin = CounterflowTwinPremixedFlame(gas;reactants,mdot=.2,width=.02,
        grid=range(0.,.02;length=12))
    solve!(twin;refine_grid=false,auto=false)
    initial_mdot = twin.fuel_mass_flux
    p = only(one_point_control!(twin;side=:symmetry,max_steps=1,
        temperature_decrement_schedule=[.5]))
    @test p.control_z == last(p.grid)
    @test p.control_temperature ≈ 1000*p.state[1,end-1] atol=1e-10
    @test one_point_stats(twin) == one_point_stats(twin.flow)
    @test one_point_stats(twin).initial_fuel_flux_change == p.fuel_mass_flux-initial_mdot
    before_twin = snapshot(twin)
    lapack_marker = LinearAlgebra.LAPACKException(1)
    caught = try
        one_point_control!(twin;max_steps=2,interrupt=_ -> throw(lapack_marker))
        nothing
    catch err
        err
    end
    @test caught === lapack_marker
    @test one_point_stats(twin).termination_reason === :interrupt
    @test isequal(snapshot(twin),before_twin)
    for unsupported in (ImpingingJet(gas;reactants,mdot=.2,width=.02), _one_point_test_catalytic_jet(gas))
        before_unsupported = snapshot(unsupported)
        @test_throws ArgumentError one_point_control!(unsupported)
        @test isequal(snapshot(unsupported),before_unsupported)
    end
end

@testset "Continuation grid interpolation" begin
    z = [0., 2., 5., 8.]
    u = [z'; (3 .* z .- 1)']
    u[1,1] = -0.0
    interp(x) = Arrhenius._continuation_interpolate_state(z, u, x)
    @test isequal(interp(z), u)
    @test interp([1., 3.5]) == (u[:,1:2] + u[:,2:3])/2
    @test isequal(interp(z[[1,3,4]]), u[:,[1,3,4]])
    @test interp([.5, 4.]) ≈ [.5 4.; .5 11.]
end

@testset "counterflow pseudo-arclength continuation" begin
    mechanism=joinpath(dirname(pathof(Arrhenius)),"..","mechanism","h2o2.yaml")
    if isfile(mechanism*".npz")
        gas=CreateSolution(mechanism)
        grid=collect(range(0,.018;length=12))
        f=CounterflowDiffusionFlame(gas;fuel="H2:1",oxidizer="O2:1",
            mdot_fuel=.5,mdot_oxidizer=3.,T_oxidizer=500.,width=.018,grid)
        @test continuation_stats(f).termination_reason === :not_run
        solve!(f;refine_grid=false,max_time_steps=100)
        for invalid in ((;jacobian_age=-1), (;target_corrector_iters=0), (;stop_after_turning_points=0),
                (;steps_after_turning_point=-1), (;parameter_bounds=(2.0,1.0)), (;min_temperature=NaN))
            @test_throws ArgumentError pseudo_arclength!(f;invalid...)
        end
        initial=deepcopy(f)
        base=(f.fuel_mass_flux,f.oxidizer_mass_flux)
        @testset "Chord-aware arclength step control" begin
            @test Arrhenius._continuation_target_iters(nothing,0)==5
            @test Arrhenius._continuation_target_iters(nothing,5)==8
            @test Arrhenius._continuation_target_iters(3,5)==3
            step_size=Arrhenius._continuation_step_size
            @test step_size(1.,.1,2.,8,7) ≈ sqrt(8/7)
            @test step_size(1.,.1,2.,5,7) ≈ sqrt(5/7)
            @test step_size(1.,.1,2.,8,1)==1.25
            @test step_size(1.,.1,2.,5,80)==.7
            @test step_size(1.,.9,2.,5,7)==.9
            @test step_size(1.,.1,1.05,8,7)==1.05

            ds=.05
            trace(;kwargs...)=pseudo_arclength!(deepcopy(initial);
                parameter=:inlet_flux_scale,steps=10,ds,kwargs...)
            chord=trace()
            explicit_chord=trace(;target_corrector_iters=8)
            conservative=trace(;target_corrector_iters=5)
            full=trace(;jacobian_age=0)
            explicit_full=trace(;jacobian_age=0,target_corrector_iters=5)
            step_bits(points)=reinterpret(UInt64,[p.next_step for p in points])
            @test first(chord).maximum_step ≈ 10ds
            @test step_bits(chord)==step_bits(explicit_chord)
            @test step_bits(full)==step_bits(explicit_full)
            @test length(chord)==length(conservative)==11
            @test any(2:length(chord)) do i
                point=chord[i]
                used_step=point.arclength-chord[i-1].arclength
                point.minimum_step < point.next_step < point.maximum_step &&
                    any(nit->isapprox(point.next_step/used_step,sqrt(8/nit);rtol=1e-12),6:8) &&
                    point.next_step>conservative[i].next_step
            end
        end
        for jacobian_age in (0,5)
            f=deepcopy(initial)
            # Exercise the default as well as explicit full Newton.
            age_options=jacobian_age==5 ? (;) : (;jacobian_age)
            curve=pseudo_arclength!(f;parameter=:inlet_flux_scale,steps=2,ds=.01,tolerance=1e-7,age_options...)
            stats=continuation_stats(f)
            @test length(curve)==3
            @test all(p->p.residual_inf<1e-7,curve)
            @test all(diff([p.arclength for p in curve]).>0)
            @test curve[2].parameter>curve[1].parameter
            @test f.fuel_mass_flux≈base[1]*curve[end].parameter rtol=1e-10
            @test f.oxidizer_mass_flux≈base[2]*curve[end].parameter rtol=1e-10
            @test all(size(p.state)==size(f.state) for p in curve)
            @test all(p->p.max_strain_rate>0,curve)
            @test !any(p.turning_point for p in curve)
            weak_flame=mktempdir() do dir
                checkpoint=joinpath(dir,"counterflow-continuation.npz")
                save_continuation_checkpoint(checkpoint,f,curve[2];parameter=:inlet_flux_scale)
                @test curve[2].grid == grid && curve[2].grid !== f.grid
                @test String(NPZ.npzread(checkpoint)["format_utf8"])=="arrhenius-counterflow-continuation-v1"
                f2=CounterflowDiffusionFlame(gas;fuel="H2:1",oxidizer="O2:1",
                    mdot_fuel=.5,mdot_oxidizer=3.,T_oxidizer=500.,width=.018,grid)
                resumed=pseudo_arclength!(f2;restart=checkpoint,steps=1,tolerance=1e-7,age_options...)
                @test resumed[1].state==curve[2].state
                @test resumed[1].arclength==curve[2].arclength
                @test resumed[1].tangent_state == curve[2].tangent_state
                @test resumed[1].tangent_parameter == curve[2].tangent_parameter
                @test resumed[1].parameter_scale == curve[2].parameter_scale
                if jacobian_age == 5
                    old = NPZ.npzread(checkpoint)
                    v1 = repr((f.fuel_temperature,f.oxidizer_temperature,f.fuel_Y,f.oxidizer_Y,
                        f.transport_model,f.soret_enabled,f.flux_gradient_basis,f.radiation_enabled,
                        f.boundary_emissivities,f.fixed_temperature))
                    @test String(copy(old["boundary_signature_utf8"])) == v1
                    scaled = deepcopy(f)
                    n = gas.n_species
                    set_transport!(scaled,:mixture_averaged;
                        transport_scales=(D=ones(n),lambda=ones(n),mu=ones(n)))
                    @test_throws ArgumentError restore_continuation_checkpoint!(scaled,checkpoint)
                    scaled_path = joinpath(dir,"scaled.npz")
                    save_continuation_checkpoint(scaled_path,scaled,curve[2];parameter=:inlet_flux_scale)
                    restore_continuation_checkpoint!(scaled,scaled_path)
                    @test scaled.state == curve[2].state
                    scaled.transport_scales.mu[end] = 1.1
                    @test_throws ArgumentError restore_continuation_checkpoint!(scaled,scaled_path)
                    for key in ("chord_state", "chord_parameter", "chord_age")
                        delete!(old, key)
                    end
                    # Old v1 files used an unaveraged state norm.
                    old["tangent_state"] ./= 3
                    old["tangent_parameter"] ./= 3
                    legacy = joinpath(dir,"old-v1.npz")
                    NPZ.npzwrite(legacy,old)
                    oldcurve = pseudo_arclength!(deepcopy(f2);restart=legacy,steps=1,tolerance=1e-7)
                    @test oldcurve[1].tangent_state ≈ curve[2].tangent_state
                    @test oldcurve[1].tangent_parameter ≈ curve[2].tangent_parameter
                end
                @test resumed[2].parameter≈curve[3].parameter rtol=1e-12
                @test resumed[2].state≈curve[3].state rtol=1e-9 atol=1e-10
                println("CONTINUATION_CHECKPOINT ", (;jacobian_age,stats,resumed_stats=continuation_stats(f2),
                    parameter_error=abs(resumed[2].parameter-curve[3].parameter),
                    state_error=maximum(abs,resumed[2].state-curve[3].state)))
                WeakRef(f2)
            end
            GC.gc()
            @test isnothing(weak_flame.value)
        end

        @testset "continuation engineering controls" begin
            options=(;parameter=:inlet_flux_scale,tolerance=1e-7)
            seed=deepcopy(initial)
            probe=pseudo_arclength!(seed;options...,steps=1,ds=.01)
            # The reversed tangent predicts a negative parameter for both the first step and its first halving.
            oversized=2.5probe[1].parameter/probe[1].tangent_parameter
            recovered=deepcopy(initial)
            retry=pseudo_arclength!(recovered;options...,steps=1,direction=-1,ds=oversized,min_ds=.0001)
            retry_stats=continuation_stats(recovered)
            @test retry[1].parameter+oversized*retry[1].tangent_parameter <= 0
            @test retry_stats.rejected_steps >= 2
            @test retry_stats.accepted_steps == 1
            @test retry_stats.steps == retry_stats.accepted_steps+retry_stats.rejected_steps
            @test retry[2].arclength == oversized/2.0^retry_stats.rejected_steps
            @test recovered.converged && recovered.state == retry[end].state
            @test recovered.fuel_mass_flux ≈ base[1]*retry[end].parameter rtol=1e-10
            @test recovered.oxidizer_mass_flux ≈ base[2]*retry[end].parameter rtol=1e-10
            @test retry[end].residual_inf < options.tolerance
            println("CONTINUATION_HALVING ", (;oversized,accepted_ds=retry[2].arclength,retry_stats))

            failed=deepcopy(initial)
            @test_throws ErrorException pseudo_arclength!(failed;options...,steps=1,direction=-1,
                ds=oversized,min_ds=oversized)
            failed_stats=continuation_stats(failed)
            @test failed_stats.rejected_steps == 1
            @test failed_stats.accepted_steps == 0
            @test failed_stats.corrector_iters == 0
            @test failed_stats.termination_reason == :min_ds
            @test failed.converged && failed.state == initial.state
            @test (failed.fuel_mass_flux,failed.oxidizer_mass_flux) == base
            println("CONTINUATION_MINIMUM_STEP ", failed_stats)

            stopped=deepcopy(initial)
            pmax=(probe[1].parameter+probe[2].parameter)/2
            points=pseudo_arclength!(stopped;options...,steps=4,ds=.01,parameter_bounds=(.9,pmax))
            bound_stats=continuation_stats(stopped)
            @test length(points) == 2
            @test points[1].parameter < pmax < points[end].parameter
            @test bound_stats.accepted_steps == 1
            @test bound_stats.rejected_steps == 0
            @test bound_stats.termination_reason == :parameter_bounds
            @test stopped.converged && stopped.state == points[end].state

            min_temperature=points[end].max_temperature+1
            cold=pseudo_arclength!(stopped;options...,steps=4,ds=.01,min_temperature)
            temp_stats=continuation_stats(stopped)
            @test length(cold) == 1
            @test cold[end].max_temperature < min_temperature
            @test temp_stats.steps == 0
            @test temp_stats.termination_reason == :min_temperature
            @test stopped.converged && stopped.state == points[end].state
            println("CONTINUATION_STOP ", (;bound_stats,temp_stats,pmax,min_temperature))

            conservative=pseudo_arclength!(deepcopy(initial);options...,steps=1,ds=.01,target_corrector_iters=1)
            @test conservative[end].minimum_step <= conservative[end].next_step < probe[end].next_step
            @test probe[end].next_step <= probe[end].maximum_step

        end

        controlled=two_point_control!(f;max_steps=1)
        @test length(controlled)==1
        @test controlled[1].max_temperature≈maximum(temperature(f))
        @test controlled[1].max_strain_rate>0
        @test controlled[1].solve_seconds>=0
        @test !isnothing(f.control_points)
        @test length(f.grid)==12
        @test controlled[1].state==f.state
    end
end


@testset "Cantera two-point control first fixed-grid step" begin
    mechanism=joinpath(dirname(pathof(Arrhenius)),"..","mechanism","h2o2.yaml")
    fixture=joinpath(dirname(pathof(Arrhenius)),"..","test","data","cantera_h2o2_two_point_12pt.npz")
    if isfile(mechanism*".npz") && isfile(fixture)
        ref=NPZ.npzread(fixture)
        gas=CreateSolution(mechanism)
        z=vec(Float64.(ref["initial_grid_m"])); Y=Matrix{Float64}(ref["initial_Y"])
        T=vec(Float64.(ref["initial_T_K"])); P=Float64(only(ref["pressure_Pa"]))
        mf=Float64(only(ref["initial_fuel_mdot"])); mo=Float64(only(ref["initial_oxidizer_mdot"]))
        f=CounterflowDiffusionFlame(gas;fuel="H2:1",oxidizer="O2:1",mdot_fuel=mf,
            mdot_oxidizer=mo,T_fuel=300.,T_oxidizer=500.,P,width=z[end]-z[1],grid=z)
        rho=P .* (1 ./ (Y*(1 ./ gas.MW))) ./ (Arrhenius.R .* T)
        f.state[1,:] .= T ./ 1000
        f.state[2:gas.n_species+1,:] .= permutedims(Y)
        f.state[gas.n_species+2,:] .= vec(Float64.(ref["initial_spreadRate"])) ./ Arrhenius._counterflow_Vscale
        f.state[gas.n_species+3,:] .= vec(Float64.(ref["initial_Lambda"])) ./ Arrhenius._counterflow_Lscale
        f.state[end,:] .= rho .* vec(Float64.(ref["initial_velocity_m_s"]))
        f.converged=true
        points=two_point_control!(f;max_steps=1,
            temperature_decrement_schedule=vec(Float64.(ref["curve_temperature_decrement_K"][1:1])))
        @test length(points)==1
        @test length(f.grid)==length(z) && f.grid==z
        @test points[1].max_temperature≈Float64(ref["Tmax_curve_K"][1]) rtol=1e-3
        @test points[1].max_strain_rate≈Float64(ref["strain_rate_curve_per_s"][1]) rtol=1e-3
    end
end


@testset "Cantera two-point S-curves on fixed grids" begin
    cases = (
        ("h2o2.yaml", "cantera_h2o2_two_point_12pt.npz", "H2:1", "O2:1"),
        ("gri30.yaml", "cantera_gri30_nh3h2_two_point_24pt.npz", "NH3:0.85,H2:0.15", "O2:0.21,N2:0.79"),
    )
    for (mechanism_name, fixture_name, fuel, oxidizer) in cases
        mechanism=joinpath(dirname(pathof(Arrhenius)),"..","mechanism",mechanism_name)
        fixture=joinpath(dirname(pathof(Arrhenius)),"..","test","data",fixture_name)
        if isfile(mechanism*".npz") && isfile(fixture)
            ref=NPZ.npzread(fixture)
            gas=CreateSolution(mechanism)
            z=vec(Float64.(ref["initial_grid_m"])); Y=Matrix{Float64}(ref["initial_Y"])
            T=vec(Float64.(ref["initial_T_K"])); P=Float64(only(ref["pressure_Pa"]))
            mf=Float64(only(ref["initial_fuel_mdot"])); mo=Float64(only(ref["initial_oxidizer_mdot"]))
            f=CounterflowDiffusionFlame(gas;fuel,oxidizer,mdot_fuel=mf,mdot_oxidizer=mo,
                T_fuel=Float64(only(get(ref,"T_fuel_K",[300.]))),T_oxidizer=Float64(only(get(ref,"T_oxidizer_K",[500.]))),
                P,width=z[end]-z[1],grid=z)
            rho=P .* (1 ./ (Y*(1 ./ gas.MW))) ./ (Arrhenius.R .* T)
            f.state[1,:] .= T ./ 1000
            f.state[2:gas.n_species+1,:] .= permutedims(Y)
            f.state[gas.n_species+2,:] .= vec(Float64.(ref["initial_spreadRate"])) ./ Arrhenius._counterflow_Vscale
            f.state[gas.n_species+3,:] .= vec(Float64.(ref["initial_Lambda"])) ./ Arrhenius._counterflow_Lscale
            f.state[end,:] .= rho .* vec(Float64.(ref["initial_velocity_m_s"]))
            f.converged=true
            hot_seed=mechanism_name=="gri30.yaml" ? deepcopy(f) : nothing
            schedule=vec(Float64.(ref["curve_temperature_decrement_K"]))
            curve=two_point_control!(f;max_steps=length(schedule),temperature_decrement_schedule=schedule)
            refT=vec(Float64.(ref["Tmax_curve_K"]))
            refA=vec(Float64.(ref["strain_rate_curve_per_s"]))
            @test length(curve)==length(refT)==length(refA)
            @test f.grid==z
            @test maximum(abs(curve[i].max_temperature-refT[i])/refT[i] for i in eachindex(refT))<1e-3
            @test maximum(abs(curve[i].max_strain_rate-refA[i])/refA[i] for i in eachindex(refA))<1e-3
            left_idx=vec(Int.(ref["curve_left_control_index"])) .+ 1
            right_idx=vec(Int.(ref["curve_right_control_index"])) .+ 1
            left_z=vec(Float64.(ref["curve_left_control_z_m"]))
            right_z=vec(Float64.(ref["curve_right_control_z_m"]))
            left_T=vec(Float64.(ref["curve_left_control_T_K"]))
            right_T=vec(Float64.(ref["curve_right_control_T_K"]))
            @test length(left_idx)==length(curve)==length(right_idx)
            @test all(curve[i].left_control_index==left_idx[i] for i in eachindex(curve))
            @test all(curve[i].right_control_index==right_idx[i] for i in eachindex(curve))
            max_dz=0.
            max_dT=0.
            differing_steps=Int[]
            for i in eachindex(curve)
                native=curve[i]
                nzL,nTL,nzR,nTR=native.control_points
                max_dz=max(max_dz,abs(nzL-left_z[i]),abs(nzR-right_z[i]))
                max_dT=max(max_dT,abs(nTL-left_T[i]),abs(nTR-right_T[i]))
                (native.left_control_index==left_idx[i] && native.right_control_index==right_idx[i]) || push!(differing_steps,i)
                @test isapprox(nTL,left_T[i];rtol=1e-3,atol=1e-5)
                @test isapprox(nTR,right_T[i];rtol=1e-3,atol=1e-5)
                println("CONTROL_POINT_STEP ",(mechanism=mechanism_name,step=i,
                    cantera_left=(index=left_idx[i],z=left_z[i],T=left_T[i]),
                    arrhenius_left=(index=native.left_control_index,z=nzL,T=nTL),
                    cantera_right=(index=right_idx[i],z=right_z[i],T=right_T[i]),
                    arrhenius_right=(index=native.right_control_index,z=nzR,T=nTR)))
            end
            println("CONTROL_POINT_SUMMARY ",(mechanism=mechanism_name,steps=length(curve),max_abs_dz=max_dz,max_abs_dT=max_dT,index_differing_steps=differing_steps))
            native_peak=argmax(p.max_strain_rate for p in curve)
            cantera_peak=argmax(refA)
            @test abs(curve[native_peak].max_strain_rate-refA[cantera_peak])/refA[cantera_peak]<1e-3
            @test abs(curve[native_peak].max_temperature-refT[cantera_peak])/refT[cantera_peak]<1e-3
            if mechanism_name=="h2o2.yaml"
                @testset "stop after a physical turning point" begin
                    turn_index=nothing
                    for delay in (0,2)
                        flame=deepcopy(f)
                        points=pseudo_arclength!(flame;parameter=:control_temperature,steps=160,ds=.003,
                            min_ds=1e-7,max_ds=.003,tolerance=1e-7,max_corrector_iters=36,
                            target_corrector_iters=36,state_scale=1000.,stop_after_turning_points=1,
                            steps_after_turning_point=delay)
                        stats=continuation_stats(flame)
                        delay==0 && (turn_index=length(points))
                        @test findall(p->p.turning_point,points) == [turn_index]
                        @test length(points) == turn_index+delay
                        @test stats.turning_points == 1
                        @test stats.accepted_steps == length(points)-1
                        @test stats.steps == stats.accepted_steps+stats.rejected_steps
                        @test stats.termination_reason == :turning_points
                        @test all(p->p.residual_inf<1e-7,points)
                        @test flame.converged && flame.state == points[end].state
                        println("CONTINUATION_TURN_STOP ", (;delay,turn_index,stats))
                    end
                end
                fold_state=copy(f.state); fold_control=f.control_points
                fold_mf=f.fuel_mass_flux; fold_mo=f.oxidizer_mass_flux
                arc_t0=time_ns()
                arc=pseudo_arclength!(f;parameter=:control_temperature,steps=40,ds=.003,
                    min_ds=1e-6,max_ds=.003,tolerance=1e-7,max_corrector_iters=36,state_scale=1000.)
                arc_seconds=(time_ns()-arc_t0)/1e9
                @test length(arc)==41
                @test abs(arc[1].max_strain_rate-refA[cantera_peak])/refA[cantera_peak]<1e-3
                @test abs(arc[1].max_temperature-refT[cantera_peak])/refT[cantera_peak]<1e-3
                @test all(p->p.residual_inf<1e-7,arc)
                @test isapprox(maximum(p.max_strain_rate for p in arc),refA[cantera_peak];rtol=1e-3)
                println("CONTROLLED_ARC_N12 ", (steps=length(arc)-1, points=length(arc), elapsed_s=arc_seconds, peak_strain=maximum(p.max_strain_rate for p in arc), peak_Tmax=arc[argmax(p.max_strain_rate for p in arc)].max_temperature))
                plus=arc; plus_seconds=arc_seconds
                f.state .= fold_state; f.control_points=fold_control
                f.fuel_mass_flux=fold_mf; f.oxidizer_mass_flux=fold_mo; f.converged=true
                minus_t0=time_ns()
                minus=pseudo_arclength!(f;parameter=:control_temperature,steps=1,ds=.0001,
                    min_ds=1e-6,max_ds=.0001,tolerance=1e-7,max_corrector_iters=36,state_scale=1000.,direction=-1)
                minus_seconds=(time_ns()-minus_t0)/1e9
                @test length(plus)==41 && length(minus)==2
                @test all(p->p.residual_inf<1e-7,plus) && all(p->p.residual_inf<1e-7,minus)
                @test isapprox(maximum(p.max_strain_rate for p in plus),refA[cantera_peak];rtol=1e-3)
                @test abs(minus[1].max_strain_rate-refA[cantera_peak])/refA[cantera_peak]<1e-3
                @test abs(minus[1].max_temperature-refT[cantera_peak])/refT[cantera_peak]<1e-3
                println("CONTROLLED_ARC_N12 direction=+1 ", (steps=length(plus)-1, seconds=plus_seconds, end_control_T=plus[end].parameter, peak_strain=maximum(p.max_strain_rate for p in plus)))
                println("CONTROLLED_ARC_N12 direction=-1 ", (steps=length(minus)-1, seconds=minus_seconds, end_control_T=minus[end].parameter, peak_strain=maximum(p.max_strain_rate for p in minus)))
            else
                @testset "Jacobian reuse through a physical turning point" begin
                    hot_seed.fuel_mass_flux=only(ref["fuel_mdot"])
                    hot_seed.oxidizer_mass_flux=only(ref["oxidizer_mdot"])
                    solve!(hot_seed;refine_grid=false,max_time_steps=200,max_points=length(z))
                    options=(;parameter=:inlet_flux_scale,steps=160,ds=.025,min_ds=5e-5,max_ds=.025,
                        target_corrector_iters=36,max_corrector_iters=36,parameter_scale=1.,
                        state_scale=1000/sqrt(length(hot_seed.state)),
                        tolerance=1e-8,stop_after_turning_points=1,steps_after_turning_point=2)
                    chord=deepcopy(hot_seed)
                    age5=pseudo_arclength!(chord;options...,jacobian_age=5)
                    chord_stats=continuation_stats(chord)
                    full_newton=deepcopy(hot_seed)
                    age0=pseudo_arclength!(full_newton;options...,jacobian_age=0)
                    full_stats=continuation_stats(full_newton)
                    @test length(age0) == length(age5)
                    turn=length(age5)-2
                    @test findall(p->p.turning_point,age0) == findall(p->p.turning_point,age5) == [turn]
                    @test full_stats.termination_reason == chord_stats.termination_reason == :turning_points
                    @test full_stats.accepted_steps == chord_stats.accepted_steps == length(age5)-1
                    @test all(p->p.residual_inf<options.tolerance,age0)
                    @test all(p->p.residual_inf<options.tolerance,age5)
                    @test age0[turn].parameter ≈ age5[turn].parameter rtol=1e-4
                    @test age0[turn].max_temperature ≈ age5[turn].max_temperature rtol=1e-4
                    @test age0[turn].max_strain_rate ≈ age5[turn].max_strain_rate rtol=1e-4
                    @test chord_stats.jacobian_evals <= .9full_stats.jacobian_evals
                    @test chord_stats.linear_solves >= chord_stats.jacobian_evals
                    @test chord_stats.corrector_iters >= chord_stats.accepted_steps
                    @test 0 <= chord_stats.deflated_solves <= chord_stats.linear_solves
                    println("CONTINUATION_JACOBIAN_AGE ", (;turn,age0=full_stats,age5=chord_stats,
                        strain_age0=age0[turn].max_strain_rate,strain_age5=age5[turn].max_strain_rate,
                        temperature_age0=age0[turn].max_temperature,temperature_age5=age5[turn].max_temperature,
                        max_residual_age0=maximum(p->p.residual_inf,age0),
                        max_residual_age5=maximum(p->p.residual_inf,age5)))
                end
            end
        end
    end
end

using LinearAlgebra

@testset "Continuation general-band matvec and Chan DBE" begin
    function pack_band(A, kl, ku)
        n = size(A, 2)
        ab = zeros(2kl + ku + 1, n)
        for j in 1:n, i in max(1, j-ku):min(n, j+kl)
            ab[kl+ku+1+i-j, j] = A[i,j]
        end
        return ab
    end
    A = [3.0 -2 0 0; 1 4 5 0; 6 7 -3 2; 0 8 9 4]
    ab = pack_band(A, 2, 1)
    ab[1:2, :] .= NaN  # LAPACK's extra pivot-fill rows are not part of A.
    v = [1.2, -3.4, 2.5, 0.7]
    @test Arrhenius._banded_matvec!(similar(v), ab, 2, 1, v) ≈ A*v rtol=1e-14

    # The first zero pivot triggers the shift, which then zeros the second diagonal.
    ab = pack_band(Diagonal([0.0, -sqrt(eps(Float64)), 1.0]), 1, 1)
    @test isnothing(Arrhenius._continuation_factor!((band=copy(ab), jacobian=similar(ab)), 1, 3))

    # Distinct left/right singular directions, with an exactly rank-one block at zero.
    U = [0.6 -0.8; 0.8 0.6]
    V = [1.0 1.0; -1.0 1.0] / sqrt(2)
    b = [0.4, -0.8, 1.2, 0.9]
    c = [0.6, 0.7, -0.5, 0.2]
    d = 0.35
    f = [-0.82, 0.23, 1.34, -0.58]
    g = -1.18
    work = Arrhenius._continuation_dbe_workspace(length(f))
    for sigma in (1e-6, 1e-10, 1e-14, 0.)
        A = zeros(4, 4)
        A[1:2, 1:2] = U * Diagonal([1.0, sigma]) * V'
        A[3:4, 3:4] = [2.0 0.75; -0.125 1.5]
        @test isapprox(minimum(svdvals(A)), sigma; atol=3eps())
        ab = pack_band(A, 1, 1)
        iszero(sigma) && (ab[1,:] .= NaN)  # Pivot-fill storage must not affect the shift.
        w = (band=copy(ab), jacobian=similar(ab))
        piv, shifted = Arrhenius._continuation_factor!(w, 1, length(f))
        @test shifted == iszero(sigma)
        @test isequal(w.jacobian, ab)
        x = similar(f)
        dp = Arrhenius._bordered_solve_chan_dbe!(x, w.jacobian, w.band, piv, 1, 1,
                                                 f, b, c, d, g, work)
        M = [A b; c' d]
        residual = norm(M * [x; dp] - [f; g], Inf)
        @test residual < 1e-12
        @test work.solves[] in (6, 7)  # Four inverse iterations, two RHSs, optional refinement.
        naive_residual = if shifted
            Inf  # Unshifted A has a zero pivot, making ordinary elimination undefined.
        else
            y, z = A \ f, A \ b
            naive_dp = (g - dot(c, y)) / (d - dot(c, z))
            norm(M * [y - naive_dp*z; naive_dp] - [f; g], Inf)
        end
        @test naive_residual > 1e-12
        # Exercise the same automatic selection used by the flame corrector.
        buffers = Arrhenius._continuation_workspace(zeros(2,2))
        buffers.r .= reshape(-f, 2, 2)
        buffers.fp .= reshape(b, 2, 2)
        buffers.cu .= reshape(c, 2, 2)
        stats = Arrhenius._ContinuationStats()
        auto_dp = Arrhenius._continuation_newton_step!(stats, buffers, w, piv, shifted, 1, d, -g)
        @test stats.deflated_solves == (sigma <= 1e-10)
        @test norm(M * [buffers.rhs; auto_dp] - [f; g], Inf) < (sigma <= 1e-10 ? 1e-12 : 1e-8)
        println("CHAN_DBE ", (; sigma, shifted, residual, naive_residual, solves=work.solves[]))
    end
end

@testset "Fixed-grid continuation policies" begin
    gas = CreateSolution(joinpath(dirname(pathof(Arrhenius)), "..", "mechanism", "h2o2.yaml"))
    function seed(N, pressure)
        grid = collect(range(0, .018; length=N))
        f = CounterflowDiffusionFlame(gas; fuel="H2:1", oxidizer="O2:1", mdot_fuel=.5,
            mdot_oxidizer=3., T_oxidizer=500., P=pressure, width=.018, grid)
        solve!(f; refine_grid=false, max_time_steps=100)
        return f
    end

    @testset "Cross-step reuse and RMS hyperplane" begin
        increments = Float64[]
        ds = .001
        for N in (12, 24)
            f = seed(N, one_atm)
            points = pseudo_arclength!(f; parameter=:inlet_flux_scale, steps=12, ds, max_ds=ds)
            stats = continuation_stats(f)
            @test stats.jacobian_evals < stats.accepted_steps
            push!(increments, points[2].parameter - points[1].parameter)
            for (i, pt) in pairs(points)
                w = [max(.05*maximum(abs, row), 1e-7) for row in eachrow(pt.state)]
                cu = similar(pt.state)
                Arrhenius._continuation_covector!(cu, pt.tangent_state, w)
                cp = pt.tangent_parameter / pt.parameter_scale^2
                @test pt.parameter_scale == max(abs(pt.parameter), 1.)
                @test dot(cu, pt.tangent_state) + cp*pt.tangent_parameter ≈ 1.0
                @test cu ≈ pt.tangent_state ./ w.^2 ./ length(cu)
                i == length(points) && continue
                dest = points[i+1]
                h = dest.arclength - pt.arclength
                pred = pt.state + h*pt.tangent_state
                ppred = pt.parameter + h*pt.tangent_parameter
                g(u,p) = Arrhenius._continuation_constraint(u,p,pred,ppred,cu,cp)
                @test g(pt.state,pt.parameter) ≈ -h atol=1e-13
                @test abs(g(dest.state,dest.parameter)) <= 1e-8
            end
        end
        # Different discretizations of the same flame, with identical ds and default weights.
        @test increments[1] ≈ increments[2] rtol=.05
    end

    @testset "Scaled startup at ten atmospheres" begin
        f = seed(12, 10one_atm)
        # Displace the temperature by a few tens of nanokelvin. The raw energy
        # and chemistry equations amplify this small backward error.
        j = argmax(@view(f.state[1,:]))
        f.state[1,j] *= 1 + 1e-11
        opts = (; parameter=:inlet_flux_scale, steps=3, ds=.001)
        @test_throws ArgumentError pseudo_arclength!(deepcopy(f); opts..., residual_norm=:inf)
        @test_throws ArgumentError pseudo_arclength!(deepcopy(f); opts..., tolerance=1e-20)
        @test_throws ArgumentError pseudo_arclength!(deepcopy(f); opts..., residual_norm=:unknown)
        for mode in (:auto, :scaled)
            arc = pseudo_arclength!(deepcopy(f); opts..., residual_norm=mode)
            @test length(arc) == 4
            @test arc[1].residual_inf > 1e-8
            @test arc[end].parameter > arc[1].parameter
        end
    end

    @testset "Shifted tangent factors stay local" begin
        # The first pivot is exactly singular. The same cache path seeds the tangent.
        band = zeros(4,3)
        band[3,:] .= [0., 1., 2.]
        w = (band=band, jacobian=similar(band))
        jac = Arrhenius._ContinuationJacobian(nothing, LinearAlgebra.BlasInt[], false, false, 0, false)
        _, shifted = Arrhenius._continuation_factor_cache!(jac, w, 1, ones(1,3), 1., 5)
        @test shifted && jac.shifted
        @test !jac.valid && isnothing(jac.reference)
    end
end

@testset "Adaptive counterflow pseudo-arclength" begin
    gas = CreateSolution(joinpath(dirname(pathof(Arrhenius)), "..", "mechanism", "h2o2.yaml"))
    grid = collect(range(0, .018; length=12))
    seed = CounterflowDiffusionFlame(gas; fuel="H2:1", oxidizer="O2:1", mdot_fuel=.5,
        mdot_oxidizer=3., T_oxidizer=500., width=.018, grid)
    solve!(seed; refine_grid=false, max_time_steps=100)
    opts = (; parameter=:inlet_flux_scale, state_scale=20., target_corrector_iters=30,
        max_corrector_iters=40, analytic=false, tolerance=1e-10, min_ds=1e-12)
    for invalid in ((;regrid_interval=0), (;regrid_passes=0), (;regrid_passes=5),
                    (;max_points=4), (;ratio=1.), (;prune=.3))
        @test_throws ArgumentError pseudo_arclength!(seed; opts..., refine_grid=true, invalid...)
    end

    @testset "Fixed-grid compatibility and rollback" begin
        fixed = deepcopy(seed)
        implicit = deepcopy(seed)
        small = (; ds=1e-10, max_ds=1e-10, steps=6, max_corrector_iters=1, tolerance=1e-7)
        ordinary = pseudo_arclength!(implicit; opts..., small...)
        reference = pseudo_arclength!(fixed; opts..., small..., refine_grid=false)
        bits(x) = reinterpret(UInt64, vec(x))
        @test continuation_stats(fixed) == continuation_stats(implicit)
        @test all(zip(ordinary,reference)) do (p,q)
            bits(p.state) == bits(q.state) && bits(p.tangent_state) == bits(q.tangent_state) &&
                bits(p.grid) == bits(q.grid) && bits([p.tangent_parameter]) == bits([q.tangent_parameter])
        end
        f = deepcopy(seed)
        rolled_back = pseudo_arclength!(f; opts..., small..., refine_grid=true)
        stats = continuation_stats(f)
        @test stats.regrids == 0 && stats.regrid_failures == 3
        @test stats.accepted_steps == small.steps
        @test all(zip(rolled_back,reference)) do (p,q)
            p.grid == q.grid && p.state == q.state && p.parameter == q.parameter
        end
        @test f.converged && f.state == fixed.state && f.grid == fixed.grid
        @test (f.fuel_mass_flux, f.oxidizer_mass_flux) == (fixed.fuel_mass_flux, fixed.oxidizer_mass_flux)

        # Overflow on advance two must restore advance one and preserve the original exception.
        f = deepcopy(seed)
        previous = last(pseudo_arclength!(deepcopy(seed); opts..., ds=.01, steps=1))
        @test_throws "exceeds max_points" pseudo_arclength!(f; opts..., ds=.01, steps=3,
            refine_grid=true, regrid_interval=2, max_points=12)
        @test f.grid == previous.grid && f.state == previous.state && f.converged
        @test f.fuel_mass_flux == previous.fuel_mass_flux

        # Pass one changes the dimensions. Overflow on pass two precedes the
        # commit of the enclosing advance and must restore the original seed.
        f = deepcopy(seed)
        @test_throws "exceeds max_points" pseudo_arclength!(f; opts..., ds=.045, steps=1,
            refine_grid=true, regrid_passes=2, max_points=20)
        @test continuation_stats(f).regrids == 1 && continuation_stats(f).accepted_steps == 0
        @test f.grid == seed.grid && f.anchor == seed.anchor && f.state == seed.state && f.converged

        # Restart follows the saved positive tangent even when the tangent
        # solver initializes its new-grid tangent with negative direction.
        mktempdir() do dir
            path = joinpath(dir,"orientation.npz")
            save_continuation_checkpoint(path, fixed, reference[1]; parameter=opts.parameter)
            resumed = deepcopy(seed)
            pts = pseudo_arclength!(resumed; opts..., restart=path, refine_grid=true, direction=-1,
                ds=.045, max_ds=.045, steps=5)
            changed = findfirst(i -> pts[i+1].grid != pts[i].grid, 1:length(pts)-1)
            @test !isnothing(changed)
            @test pts[changed+1].tangent_parameter > 0
        end
    end

    @testset "Fold and checkpoints, interval $interval" for interval in (1,2,5)
        f = deepcopy(seed)
        # Certify the initial point to the same bound as the returned branch.
        Arrhenius._counterflow_newton!(f, CounterflowWorkspace(f); tolerance=1e-11, maxiters=12)
        pts = pseudo_arclength!(f; opts..., refine_grid=true, regrid_interval=interval,
            ds=.045, max_ds=.045, steps=1500, residual_norm=:scaled, tolerance=3e-12,
            stop_after_turning_points=1, steps_after_turning_point=4)
        @test continuation_stats(f).regrids >= 1
        @test length(pts[end].grid) != length(pts[1].grid)
        @test f.grid == pts[end].grid && f.state == pts[end].state
        @test count(p -> p.turning_point, pts) == 1
        @test findfirst(p -> p.turning_point, pts) == length(pts)-4
        @test all(p -> p.grid == seed.grid, pts[1:interval])
        check = deepcopy(f)
        for p in pts
            @test length(p.grid) == size(p.state,2) && all(>(0),diff(p.grid))
            check.grid, check.state = p.grid, p.state
            check.fuel_mass_flux, check.oxidizer_mass_flux = p.fuel_mass_flux, p.oxidizer_mass_flux
            w = CounterflowWorkspace(check)
            r = similar(p.state)
            counterflow_residual!(r, check, p.state, w)
            J = Arrhenius._counterflow_jacobian!(check, p.state, w, r; analytic=false)
            scales = Arrhenius._counterflow_residual_scales!(w.scratch.residual_scales, J, p.state, 2size(r,1)-1)
            @test Arrhenius._continuation_scaled_residual(r, scales) <= 1e-11
        end
        @test pts[2].grid != f.grid
        mktempdir() do dir
            path = joinpath(dir,"point.npz")
            for p in (pts[2], pts[end])
                save_continuation_checkpoint(path, f, p; parameter=opts.parameter, overwrite=true)
                resumed = deepcopy(f)
                saved = restore_continuation_checkpoint!(resumed, path)
                @test resumed.grid == p.grid && resumed.state == p.state
                @test saved.tangent_state == p.tangent_state
            end
        end
    end
    @testset "Control temperature and premixed remeshing" begin
        f = deepcopy(seed)
        solve!(f; ratio=5., slope=.25, curve=.5)
        two_point_control!(f; max_steps=1)
        ctrl = pseudo_arclength!(f; parameter=:control_temperature, refine_grid=true,
            ds=.001, steps=5, tolerance=1e-7, state_scale=20., max_corrector_iters=60, analytic=false)
        @test continuation_stats(f).regrids > 0
        @test ctrl[end].state == f.state && ctrl[end].grid == f.grid
        @test f.control_points[1] in f.grid && f.control_points[3] in f.grid
        pre = CounterflowPremixedFlame(gas; reactants="H2:1.6,O2:1,AR:7", P=.05one_atm,
            width=.2, mdot_reactants=.12, mdot_products=.06, T_reactants=373.)
        solve!(pre; ratio=5., slope=.22, curve=.35)
        pts = pseudo_arclength!(pre; parameter=:fuel_mass_flux, refine_grid=true,
            ds=.001, steps=5, tolerance=1e-7, state_scale=20., max_corrector_iters=50, analytic=false)
        @test continuation_stats(pre).regrids > 0
        @test pre.grid == pts[end].grid && pre.state == pts[end].state
    end
end

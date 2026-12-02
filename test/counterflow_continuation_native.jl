using Test, Arrhenius, NPZ, LinearAlgebra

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
                @test String(NPZ.npzread(checkpoint)["format_utf8"])=="arrhenius-counterflow-continuation-v1"
                f2=CounterflowDiffusionFlame(gas;fuel="H2:1",oxidizer="O2:1",
                    mdot_fuel=.5,mdot_oxidizer=3.,T_oxidizer=500.,width=.018,grid)
                resumed=pseudo_arclength!(f2;restart=checkpoint,steps=1,tolerance=1e-7,age_options...)
                @test resumed[1].state==curve[2].state
                @test resumed[1].arclength==curve[2].arclength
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
        adaptive_seed=deepcopy(f)
        points=two_point_control!(f;max_steps=1,
            temperature_decrement_schedule=vec(Float64.(ref["curve_temperature_decrement_K"][1:1])))
        @test length(points)==1
        @test length(f.grid)==length(z) && f.grid==z
        @test points[1].max_temperature≈Float64(ref["Tmax_curve_K"][1]) rtol=1e-3
        @test points[1].max_strain_rate≈Float64(ref["strain_rate_curve_per_s"][1]) rtol=1e-3
        direct=deepcopy(f)
        # On this hot, coarse snapshot the unchanged chemistry equations can
        # exceed 1e-8 in absolute residual despite a certified steady state.
        disable_two_point_control!(f)
        handoff_residual = norm(counterflow_residual!(similar(f.state), f), Inf)
        resumed = one_point_control!(f; mode=:fixed_fuel, direction=1,
            temperature_decrement_schedule=[.1])
        @test length(resumed) == 1 && f.converged
        @test resumed[1].temperature_decrement == -.1
        handoff=only(one_point_control!(direct;mode=:fixed_fuel,direction=1,
            temperature_decrement_schedule=[.1]))
        @test isnothing(direct.control_points) && direct.converged
        @test handoff.state == only(resumed).state && direct.one_point_control == f.one_point_control
        println("TWO_POINT_SEED_RESIDUAL ", handoff_residual)
        adaptive = only(two_point_control!(adaptive_seed; refine_grid=true,
            temperature_decrement_schedule=[ref["curve_temperature_decrement_K"][1]]))
        @test length(adaptive_seed.grid) > length(z)
        @test adaptive_seed.grid[adaptive.left_control_index] == adaptive.control_points[1]
        @test adaptive_seed.grid[adaptive.right_control_index] == adaptive.control_points[3]
        @test adaptive.state == adaptive_seed.state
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
                        target_corrector_iters=36,max_corrector_iters=36,parameter_scale=1.,state_scale=1000.,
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


@testset "Chemkin one-point counterflow control" begin
    mechanism = joinpath(@__DIR__, "..", "mechanism", "h2o2.yaml")
    gas = CreateSolution(mechanism)
    grid = collect(range(0., .018; length=24))
    flame = CounterflowDiffusionFlame(gas; fuel="H2:1", oxidizer="O2:1",
        T_oxidizer=500., mdot_fuel=.5, mdot_oxidizer=3., width=.018, grid)
    solve!(flame; refine_grid=false)
    modes = (:fixed_fuel, :fixed_oxidizer, :equal_velocity, :equal_momentum, :fixed_ratio)
    target = 1500.
    n = gas.n_species

    @testset "control layout, round trip and bounds" begin
        for mode in (:uncontrolled, :two_point, modes...)
            f = deepcopy(flame)
            if mode === :two_point
                set_two_point_control!(f; temperature=target)
                @test_throws ArgumentError set_one_point_control!(f; temperature=target)
            elseif mode !== :uncontrolled
                set_one_point_control!(f; temperature=target, mode)
                @test_throws ArgumentError set_two_point_control!(f; temperature=target)
                @test !f.converged
                if mode === :fixed_ratio
                    @test f.one_point_control.ratio == flame.oxidizer_mass_flux/flame.fuel_mass_flux
                end
            end
            auxiliary = mode in (:two_point, :equal_velocity, :equal_momentum, :fixed_ratio)
            B, N = size(f.state)
            @test B == n + 4 + auxiliary
            @test N == length(grid)
            for j in (1, div(N, 2), N)
                bounds(k) = Arrhenius._cantera_counterflow_state_bounds(f, f.state, j, k)
                rho = f.pressure / (Arrhenius.R * temperature(f)[j] *
                    sum(f.state[k+1,j] / gas.MW[k] for k in 1:n))
                @test bounds(1) == Arrhenius._cantera_flame_temperature_bounds(f)
                @test bounds(n+1) == (-1e-7, 1e5)
                @test bounds(B-2) == (-1e20, 1e20) ./ Arrhenius._counterflow_Vscale
                @test bounds(B-1) == (-1e20, 1e20) ./ Arrhenius._counterflow_Lscale
                @test collect(bounds(B)) ≈ [-1e20, 1e20] .* rho
                if auxiliary
                    @test collect(bounds(n+2)) ≈ [-1e20, 1e20] .* rho
                end
            end
            if mode in modes
                if mode in (:equal_momentum, :equal_velocity, :fixed_ratio)
                    u = copy(f.state)
                    for actual in (-f.one_point_control.ratio, 0., NaN, Inf)
                        u[n+2,end] = actual*u[end,1]
                        @test !Arrhenius._one_point_coupling_converged(f,u)
                    end
                end
                # The same interior rows must acquire a pseudo-time diagonal in
                # the residual and in the cached band Jacobian.
                j = div(N,2)
                previous = copy(f.state)
                previous[:,j] .+= .01
                dt = 2e-5
                steady = counterflow_residual!(similar(f.state), f)
                transient = counterflow_residual!(similar(f.state), f; previous, dt)
                J = zeros(6B-2, B*N)
                Arrhenius._counterflow_transient_update!(J, f, Inf, dt)
                for k in (1, n+1, n+2, B-2, B-1, B)
                    differential = k <= (auxiliary ? n+1 : n+2)
                    shift = differential ? -Arrhenius._flame_timescale / dt : 0.
                    @test J[4B-1,(j-1)*B+k] ≈ shift rtol=2eps()
                    @test transient[k,j] - steady[k,j] ≈ shift*(f.state[k,j]-previous[k,j]) atol=1e-11
                end
                disable_one_point_control!(f)
                @test isnothing(f.one_point_control) && !f.converged
                @test reinterpret(UInt64, vec(f.state)) == reinterpret(UInt64, vec(flame.state))
                @test f.fuel_mass_flux == flame.fuel_mass_flux
                @test f.oxidizer_mass_flux == flame.oxidizer_mass_flux
            end
        end
    end

    @testset "control validation and continuation checkpoints" begin
        f = deepcopy(flame)
        for kwargs in ((;mode=:invalid), (;side=:invalid), (;decrement=7000.),
                       (;decrement=-7000.), (;mode=:fixed_ratio,ratio=0.))
            @test_throws ArgumentError set_one_point_control!(f; temperature=target, kwargs...)
        end
        @test isnothing(f.one_point_control) && f.converged
        displaced = deepcopy(f)
        set_one_point_control!(displaced; temperature=target)
        index = only(findall(==(displaced.one_point_control.z), displaced.grid))
        displaced.grid[index] = (displaced.grid[index] + displaced.grid[index+1])/2
        @test_throws ArgumentError solve!(displaced; refine_grid=false)
        invalid_seed = deepcopy(f)
        invalid_seed.state[end,1] += .1
        invalid_seed.converged = false
        @test_throws ArgumentError one_point_control!(invalid_seed; max_steps=1)
        twin = CounterflowTwinPremixedFlame(gas; reactants="H2:2,O2:1,AR:7", mdot=.12)
        side_error = ArgumentError("twin premixed flames require side = :fuel")
        @test_throws side_error set_one_point_control!(twin;temperature=target,side=:oxidizer)
        @test_throws side_error one_point_control!(twin;side=:oxidizer)
        for mode in modes
            mode === :fixed_oxidizer && continue
            @test_throws ArgumentError set_one_point_control!(twin; temperature=target, mode)
        end
        jet = ImpingingJet(gas; reactants="H2:2,O2:1,AR:7", mdot=.12)
        @test_throws ArgumentError set_one_point_control!(jet; temperature=target)
        # An inert one-site wall is sufficient to exercise the catalytic boundary.
        species = ["PT"; gas.species_names]
        stoich = zeros(n+1, 0)
        elements = zeros(length(gas.elements)+1, n+1)
        elements[1,1] = 1
        elements[2:end,2:end] .= gas.ele_matrix
        coefficients = zeros(n+1,15)
        coefficients[:,1] .= 298.15
        inert_site = SurfaceMechanism("inert Pt", species, ["Pt"; gas.elements], 1, n, 2e-5,
            [1.], [195.084; gas.MW], elements, stoich, stoich, stoich, stoich, zeros(0,3),
            Bool[], zeros(0,1), zeros(0,1), zeros(0,1,4), Int[], Float64[], Float64[], Bool[],
            fill(2,n+1), coefficients, fill(one_atm,n+1), Float64[], [1.], fill(1/n,n),
            300., one_atm, "")
        wall = CatalyticImpingingJet(gas, inert_site; reactants="H2:2,O2:1", mdot=.12)
        @test_throws ArgumentError set_one_point_control!(wall; temperature=target)
        mktempdir() do dir
            parameter = :inlet_flux_scale
            point = first(pseudo_arclength!(deepcopy(f); parameter, steps=1, ds=.001))
            checkpoint = joinpath(dir, "valid.npz")
            save_continuation_checkpoint(checkpoint, f, point; parameter)
            set_one_point_control!(f; temperature=target, mode=:fixed_fuel)
            solve!(f; refine_grid=false)
            controlled_state = copy(f.state)
            @test_throws ArgumentError pseudo_arclength!(f; parameter, steps=1)
            @test_throws ArgumentError save_continuation_checkpoint(joinpath(dir,"new.npz"), f, point; parameter)
            @test_throws ArgumentError restore_continuation_checkpoint!(f, checkpoint)
            @test f.converged && f.state == controlled_state && !isnothing(f.one_point_control)
        end
    end

    @testset "strain rates on a nonuniform grid" begin
        z = [0., .01, .025, .04, .05]
        reactants = "H2:2,O2:1,AR:7"
        opposed = CounterflowPremixedFlame(gas; reactants, mdot_reactants=.12,
            mdot_products=.06, width=.05, grid=z)
        twin = CounterflowTwinPremixedFlame(gas; reactants, mdot=.12, width=.05, grid=z)
        diffusion = CounterflowDiffusionFlame(gas; fuel="H2:1", oxidizer="O2:1",
            mdot_fuel=.5, mdot_oxidizer=3., width=.05, grid=z)
        for f in (diffusion, opposed, twin)
            # The peak at node 3 divides unequal one-sided strain maxima.
            f.state[1,:] .= [0.3, 0.9, 1.8, 1.1, 0.5]
            v = f isa CounterflowTwinPremixedFlame ? [2., 1., 3., 4., 0.] : [5., 1., 3., 2., -.5]
            for j in eachindex(z)
                rho = f.pressure / (Arrhenius.R * temperature(f)[j] *
                    sum(f.state[k+1,j]/gas.MW[k] for k in 1:n))
                f.state[end,j] = rho*v[j]
            end
            rates = extinction_strain_rates(f)
            @test rates.max_axial_strain_rate ≈ 400.
            if f isa CounterflowTwinPremixedFlame
                @test rates.fuel_max_strain_rate ≈ 100.
                @test rates.oxidizer_max_strain_rate ≈ 100.
                @test rates.global_strain_rate ≈ 80.
                @test rates.characteristic_strain_rate ≈ twin_flame_diagnostics(f).characteristic_strain_rate
                f.state[end,:] .= 0.
                @test isnan(extinction_strain_rates(f).characteristic_strain_rate)
            else
                @test rates.fuel_max_strain_rate ≈ 400.
                @test rates.oxidizer_max_strain_rate ≈ 250.
                @test rates.global_strain_rate ≈ 110.
                if f isa CounterflowDiffusionFlame
                    @test isnothing(rates.characteristic_strain_rate)
                else
                    @test isnan(rates.characteristic_strain_rate)
                    # A steep downstream drop alone cannot define a preheat minimum.
                    f.state[1,:] .= .3
                    f.state[1,end] = .301
                    f.state[end,:] .= density(f) .* [5., 4.9, 4.8, 1., -.5]
                    @test isnan(extinction_strain_rates(f).characteristic_strain_rate)
                end
            end
        end
    end

    @testset "controlled roots of the inlet-flux equations" begin
        # Start each mode on its own inlet-flux relation. A change of coupling
        # at fixed control temperature can instead select a different branch.
        seed = CounterflowDiffusionFlame(gas; fuel="H2:1,AR:2", oxidizer="O2:1,AR:3.76",
            mdot_fuel=.08, mdot_oxidizer=.09, width=.018, grid)
        solve!(seed; refine_grid=false)
        # Reservoir densities use the feed composition, which may differ
        # from the domain endpoint composition because of diffusive fluxes.
        rf = seed.pressure/(Arrhenius.R * seed.fuel_temperature * sum(seed.fuel_Y ./ gas.MW))
        ro = seed.pressure/(Arrhenius.R * seed.oxidizer_temperature * sum(seed.oxidizer_Y ./ gas.MW))
        for mode in modes
            f = deepcopy(seed)
            kwargs = mode === :fixed_ratio ? (; ratio=1.1) : (;)
            if mode in (:equal_velocity, :equal_momentum, :fixed_ratio)
                ratio = mode === :equal_velocity ? ro/rf : mode === :equal_momentum ? sqrt(ro/rf) : kwargs.ratio
                f.oxidizer_mass_flux = ratio * f.fuel_mass_flux
                solve!(f; refine_grid=false, auto=false)
            end
            crossing = minimum(temperature(f)) + .6*(maximum(temperature(f))-minimum(temperature(f)))
            set_one_point_control!(f; temperature=crossing, mode, decrement=2., kwargs...)
            solve!(f; refine_grid=false)
            ctrl = f.one_point_control
            j = only(findall(==(ctrl.z), f.grid))
            @test temperature(f)[j] ≈ ctrl.T atol=1e-7
            if mode in (:fixed_fuel, :fixed_oxidizer)
                # Give the fixed boundary an admissible, nonzero residual.
                perturbed = deepcopy(f)
                fixed = mode === :fixed_fuel ? :fuel_mass_flux : :oxidizer_mass_flux
                inlet = mode === :fixed_fuel ? 1 : length(f.grid)
                prescribed = getproperty(seed,fixed)
                perturbed.state[end,inlet] += 1e-9
                Arrhenius._store_one_point_fluxes!(perturbed)
                @test getproperty(perturbed,fixed) === prescribed
                disable_one_point_control!(perturbed)
                @test getproperty(perturbed,fixed) === prescribed
            end
            if mode === :fixed_ratio
                limited = deepcopy(f)
                iterations = Ref(0)
                @test !Arrhenius._counterflow_newton!(limited,CounterflowWorkspace(limited);
                    maxiters=0,tolerance=1e-30,iterations)
                @test 0 < iterations[] <= 100

                # A request above the adiabatic temperature enters the Newton
                # solve after switching inlet constraints, then exhausts the retry.
                oldgrid = f.grid
                before = deepcopy(f)
                failed = one_point_control!(f;mode=:fixed_fuel,direction=1,max_steps=1,
                    initial_temperature_decrement=3000.,max_temperature_decrement=3000.,
                    max_time_steps=0,refine_grid=true)
                @test isempty(failed) && solver_stats(f).newton_calls > 0
                @test f.grid == before.grid && f.grid !== oldgrid
                @test f.state == before.state && f.one_point_control == before.one_point_control
                @test (f.fuel_mass_flux,f.oxidizer_mass_flux,f.converged) ===
                      (before.fuel_mass_flux,before.oxidizer_mass_flux,before.converged)
            end
            mf, mo = f.fuel_mass_flux, f.oxidizer_mass_flux
            uf, uo = mf/rf, mo/ro
            if mode === :equal_velocity
                @test abs(uf-uo)/max(uf,uo) < 1e-12
            elseif mode === :equal_momentum
                @test abs(rf*uf^2-ro*uo^2)/(rf*uf^2) < 1e-12
            elseif mode === :fixed_ratio
                @test abs(mo/mf-kwargs.ratio) < 1e-12
            elseif mode === :fixed_fuel
                @test mf == seed.fuel_mass_flux
            else
                @test mo == seed.oxidizer_mass_flux
            end
            physical = vcat(f.state[1:n+1,:], f.state[end-2:end,:])
            controlled_residual = counterflow_residual!(similar(f.state), f)
            disable_one_point_control!(f)
            @test f.state == physical
            @test (f.fuel_mass_flux, f.oxidizer_mass_flux) == (mf, mo)
            restored = counterflow_residual!(similar(f.state), f)
            @test restored[1:n+1,:] == controlled_residual[1:n+1,:]
            @test restored[end-2,:] == controlled_residual[end-2,:]
            residual = norm(restored, Inf)
            @test residual < 1e-8
            println("ONE_POINT_EQUIVALENCE ", (;mode, residual, mf, mo))
        end
    end

    @testset "pruning protects a removable control coordinate" begin
        f = deepcopy(flame)
        f.state .= f.state[:,1:1]
        f.state[1,:] .= range(.8,1.2;length=length(f.grid))
        f.state[1,end] = 2.
        f.state[end,:] .= 0.
        unpinned = deepcopy(f)
        criteria = (;ratio=4.,slope=.8,curve=.8,prune=.4)
        Arrhenius._refine_flame!(unpinned;criteria...)
        z = first(setdiff(f.grid,unpinned.grid))
        j = only(findall(==(z),f.grid))
        set_one_point_control!(f;temperature=temperature(f)[j],mode=:fixed_oxidizer)
        @test f.one_point_control.z == z
        @test Arrhenius._refine_flame!(f;criteria...)
        @test z in f.grid
    end

    @testset "fixed fuel, opposite temperature flanks" begin
        v = velocity(flame)
        initial_strain = (abs(first(v)) + abs(last(v))) / (last(grid)-first(grid))
        for side in (:oxidizer, :fuel)
            f = deepcopy(flame)
            p = only(one_point_control!(f; mode=:fixed_fuel, side,
                temperature_decrement_schedule=[2.]))
            @test p.mode === :fixed_fuel && p.side === side
            @test p.fuel_mass_flux == flame.fuel_mass_flux
            @test p.grid[p.control_index] == p.control_point.z
            @test p.control_temperature ≈ temperature(flame)[p.control_index]-2 atol=1e-8
            peak = argmax(temperature(flame))
            if side === :oxidizer
                @test p.control_index > peak
                @test p.global_strain_rate > initial_strain
            else
                @test p.control_index < peak
                @test p.global_strain_rate < initial_strain
            end
            println("ONE_POINT_SIGN ", (;side, initial_strain, strain=p.global_strain_rate))
        end
    end
end

@testset "Premixed methane/air opposed by nitrogen under equal momentum" begin
    gas = CreateSolution(joinpath(@__DIR__, "..", "mechanism", "gri30.yaml"))
    reactants, products = "CH4:1,O2:2,N2:7.52", "N2:1"
    rho(x) = one_atm * dot(mole_fractions(gas, x), gas.MW) / (Arrhenius.R * 300.)
    rf, ro = rho(reactants), rho(products)
    mf = .8rf
    f = CounterflowPremixedFlame(gas; reactants, products, T_products=300.,
        width=.014, grid=range(0., .014; length=61),
        mdot_reactants=mf, mdot_products=mf * sqrt(ro/rf))
    solve!(f; refine_grid=false)
    p = only(one_point_control!(f; mode=:equal_momentum, side=:fuel,
        temperature_decrement_schedule=[2.]))
    @test f.converged && p.max_temperature > 1800
    @test abs((p.oxidizer_mass_flux^2/ro) / (p.fuel_mass_flux^2/rf) - 1) < 1e-12
    disable_one_point_control!(f)
    @test norm(counterflow_residual!(similar(f.state), f), Inf) < 1e-8

    v, z = velocity(f), f.grid
    peak = argmax(temperature(f))
    # Identify the first change from deceleration to acceleration on the hot jet.
    preheat = first(j for j in 2:peak-1 if v[j-1] > v[j] < v[j+1])
    upstream = maximum((v[j]-v[j+1])/(z[j+1]-z[j]) for j in 1:preheat-1)
    nodal = abs.(vcat((v[2]-v[1])/(z[2]-z[1]),
        (v[3:end]-v[1:end-2]) ./ (z[3:end]-z[1:end-2]), (v[end]-v[end-1])/(z[end]-z[end-1])))
    rates = extinction_strain_rates(f)
    @test rates.characteristic_strain_rate ≈ upstream
    @test 0 < rates.characteristic_strain_rate < rates.fuel_max_strain_rate
    @test rates.fuel_max_strain_rate ≈ maximum(nodal[1:peak])
    @test rates.oxidizer_max_strain_rate ≈ maximum(nodal[peak:end])
    @test rates.global_strain_rate ≈ (first(v)-last(v)) / (last(z)-first(z))
end

@testset "Twin flame crosses the extinction fold under one-point control" begin
    gas = CreateSolution(joinpath(@__DIR__, "..", "mechanism", "h2o2.yaml"))
    seed = CounterflowTwinPremixedFlame(gas; reactants="H2:1.6,O2:1,AR:7",
        mdot=.12, T=373., P=.05one_atm, width=.2)
    solve!(seed)
    # Approach the fold on the stable branch using prescribed inlet flux.
    for i in 1:10
        seed.fuel_mass_flux *= 1.3
        solve!(seed; refine_grid=false, auto=false)
    end
    for adaptive in (false, true)
        f = deepcopy(seed)
        points = one_point_control!(f; max_steps=14, initial_temperature_decrement=20.,
            max_temperature_decrement=60., refine_grid=adaptive)
        @test length(points) >= 3
        if length(points) >= 3
            flux = [p.fuel_mass_flux for p in points]
            peak = argmax(flux)
            @test 1 < peak < length(points)
            @test flux[peak] > 1.01*max(flux[1], flux[end])
            @test points[end].max_temperature < points[peak].max_temperature
            @test all(p -> p.mode === :fixed_oxidizer && p.side === :fuel &&
                p.oxidizer_mass_flux == 0.0, points)
            @test all(p -> p.grid[p.control_index] == p.control_point.z &&
                1000p.state[1,p.control_index] ≈ p.control_temperature, points)
            @test adaptive ? any(p -> p.grid != seed.grid, points) : all(p -> p.grid == seed.grid, points)
            @test f.converged && points[end].state == f.state
            println("ONE_POINT_TWIN_FOLD ", (;adaptive, peak, points=length(points),
                flux=(flux[1], flux[peak], flux[end]), nodes=length(f.grid)))
        end
    end
end

@testset "Two-point middle branch to one-point traceback" begin
    gas = CreateSolution(joinpath(@__DIR__, "..", "mechanism", "h2o2.yaml"))
    z = collect(range(0., .02; length=44))
    f = CounterflowDiffusionFlame(gas; fuel="H2:1,AR:4", oxidizer="O2:1,AR:3.76",
        mdot_fuel=.09, mdot_oxidizer=.12, width=.02, grid=z)
    solve!(f; refine_grid=false)
    branch = two_point_control!(f; max_steps=78, initial_temperature_decrement=12.,
        max_temperature_decrement=30., unstable_control_spacing=.85)
    peak = argmax(p.max_strain_rate for p in branch)
    @test 1 < peak < length(branch)
    if peak < length(branch)
        middle = last(branch)
        @test middle.max_temperature < branch[peak].max_temperature
        @test middle.max_strain_rate < branch[peak].max_strain_rate
        disable_two_point_control!(f)
        back = one_point_control!(f; direction=1, mode=:fixed_ratio, side=:fuel, max_steps=10,
            initial_control_spacing=.92, unstable_control_spacing=.97,
            initial_temperature_decrement=4., max_temperature_decrement=12.)
        @test length(back) >= 3
        if length(back) >= 3
            a = [p.max_strain_rate for p in back]
            turn = argmax(a)
            @test 1 < turn < length(back)
            @test a[turn] > middle.max_strain_rate
            @test back[end].max_temperature > back[turn].max_temperature > middle.max_temperature
            @test all(p -> p.temperature_decrement < 0 && p.grid == z, back)
            @test f.converged && f.state == back[end].state
            println("ONE_POINT_HANDOFF ", (;peak, turn, points=length(back),
                strain=(middle.max_strain_rate, a[turn], a[end])))
        end
    end
end

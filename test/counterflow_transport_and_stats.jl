using Arrhenius, Test, LinearAlgebra, NPZ

@testset "counterflow set_transport! and two_point_stats" begin
    h2_path = joinpath(@__DIR__, "..", "mechanism", "h2o2.yaml")
    gas = CreateSolution(h2_path)
    mc = Arrhenius.MultiTransportData(h2_path * ".multicomponent.npz", gas; mechanism=h2_path)
    bad_mc = Arrhenius.MultiTransportData(
        vcat(mc.species_names[2:end], mc.species_names[1]),
        mc.molecular_weights, mc.epsilon_over_k, mc.log_epsilon_ij_over_k,
        mc.rotational_heat_capacity, mc.rotational_relaxation,
        mc.viscosity_poly, mc.binary_poly, mc.astar_poly,
        mc.bstar_poly, mc.cstar_poly, mc.gas_constant)

    function snapshot_transport(f)
        return (f.transport_model, f.soret_enabled, f.multicomponent_data,
                f.flux_gradient_basis, f.transport_scales, f.converged)
    end

    n = gas.n_species
    scales = (D=collect(range(.8,1.2;length=n)), lambda=fill(1.1,n), mu=fill(.9,n))
    @testset "species transport scales and restart" begin
        f = CounterflowDiffusionFlame(gas; fuel="H2:1", oxidizer="O2:1,AR:4",
            mdot_fuel=.1, mdot_oxidizer=.5)
        w = Arrhenius._counterflow_workspace(f)
        w.jac_valid = f.converged = true
        input = (mu=copy(scales.mu), D=copy(scales.D), lambda=copy(scales.lambda))
        set_transport!(f, :mixture_averaged; transport_scales=input)
        @test !f.converged && !w.jac_valid
        for v in input
            fill!(v,0)
        end
        @test f.transport_scales == scales
        set_transport!(f, :mixture_averaged; data=mc, soret=true, flux_gradient_basis=:mass)
        @test f.transport_scales == scales
        for v in f.transport_scales
            fingerprint = Arrhenius._counterflow_jacobian_fingerprint(f,true)
            v[end] = nextfloat(v[end])
            @test Arrhenius._counterflow_jacobian_fingerprint(f,true) != fingerprint
            v[end] = prevfloat(v[end])
        end
        w.jac_valid = f.converged = true
        before = snapshot_transport(f)
        @test_throws ArgumentError set_transport!(f,:multicomponent;data=mc)
        for bad in (values(scales), (;D=scales.D), merge(scales,(extra=1,)),
                    (merge(scales,(mu=v,)) for v in (trues(n),ones(n-1),ones(n,1),
                        fill("1",n),zeros(n),fill(-1,n),fill(Inf,n),fill(NaN,n)))...)
            @test_throws ArgumentError set_transport!(f,:mixture_averaged;transport_scales=bad)
        end
        @test snapshot_transport(f) === before && w.jac_valid
        mktempdir() do dir
            path = joinpath(dir,"scaled.npz")
            save_flame(path,f)
            set_transport!(f,:multicomponent;data=mc,transport_scales=nothing)
            @test isnothing(f.transport_scales) && f.transport_model === :multicomponent
            restore_flame!(f,path)
            @test f.transport_scales == scales && f.soret_enabled && f.flux_gradient_basis === :mass
            original = ntuple(i->getfield(f,i),fieldcount(typeof(f)))
            for corrupt in (a->delete!(a,"transport_scales_mu"),
                            a->(a["transport_scales_lambda"][1]=NaN),
                            a->(a["transport_scales_D"]=ones(n-1)),
                            a->(a["transport_utf8"]=collect(codeunits("multicomponent"))))
                a = npzread(path)
                corrupt(a)
                broken = joinpath(dir,"broken.npz")
                npzwrite(broken,a)
                @test_throws ArgumentError restore_flame!(f,broken)
                @test ntuple(i->getfield(f,i),length(original)) === original
            end
            set_transport!(f,:mixture_averaged;transport_scales=nothing)
            plain = joinpath(dir,"plain.npz")
            save_flame(plain,f)
            @test !any(startswith("transport_scales_"),keys(npzread(plain)))
            set_transport!(f,:mixture_averaged;transport_scales=(mu=ones(n),D=1:n,lambda=ones(n)))
            @test f.transport_scales.D == collect(1:n)
            set_transport!(f,:mixture_averaged;transport_scales=(D=ones(n),lambda=ones(n),mu=ones(n)))
            @test !isnothing(f.transport_scales)
            restore_flame!(f,plain)
            @test isnothing(f.transport_scales)
        end
    end

    @testset "set_transport! diffusion and premixed counterflow validation and atomicity" begin
        diff = CounterflowDiffusionFlame(gas; fuel="H2:1", oxidizer="O2:1,AR:4",
            mdot_fuel=0.1, mdot_oxidizer=0.5, width=0.02, grid=collect(range(0.0, 0.02; length=12)))
        solve!(diff; refine_grid=false, auto=false, cantera_compatible=true)
        @test diff.converged
        w = Arrhenius._counterflow_workspace(diff)
        @test w.jac_valid

        before = snapshot_transport(diff)
        @test_throws ArgumentError set_transport!(diff, :unknown_model)
        @test_throws ArgumentError set_transport!(diff, :mixture_averaged; flux_gradient_basis=:volume)
        @test_throws ArgumentError set_transport!(diff, :mixture_averaged; soret=1)
        @test_throws ArgumentError set_transport!(diff, :mixture_averaged; data="not_data")
        @test_throws ArgumentError set_transport!(diff, :multicomponent)
        @test_throws ArgumentError set_transport!(diff, :mixture_averaged; soret=true)
        @test_throws ArgumentError set_transport!(diff, :multicomponent; data=bad_mc)
        @test snapshot_transport(diff) == before
        @test w.jac_valid

        @test set_transport!(diff, "multicomponent"; data=mc, soret=true, flux_gradient_basis=:mole) === diff
        @test diff.transport_model === :multicomponent
        @test diff.soret_enabled
        @test diff.multicomponent_data === mc
        @test diff.flux_gradient_basis === :mole
        @test !diff.converged
        @test !w.jac_valid

        solve!(diff; refine_grid=false, auto=false, cantera_compatible=true)
        @test diff.converged
        @test norm(counterflow_residual!(similar(diff.state), diff), Inf) < 1e-3
        w_mc = Arrhenius._counterflow_workspace(diff)
        @test w_mc.jac_valid

        # Same-settings call still marks unconverged and invalidates existing workspace Jacobian.
        @test set_transport!(diff, :multicomponent; data=mc, soret=true) === diff
        @test !diff.converged
        @test !w_mc.jac_valid

        # Switching back to mixture-averaged keeps data by default unless data=nothing is passed.
        @test set_transport!(diff, "mixture-averaged"; soret=false, flux_gradient_basis=:mass) === diff
        @test diff.transport_model === :mixture_averaged
        @test !diff.soret_enabled
        @test diff.multicomponent_data === mc
        @test diff.flux_gradient_basis === :mass

        @test set_transport!(diff, :mixture_averaged; data=nothing, soret=false, flux_gradient_basis=:mole) === diff
        @test diff.multicomponent_data === nothing
        @test diff.flux_gradient_basis === :mole

        # All three premixed counterflow wrappers forward to their inner flow and return the wrapper.
        premixed = CounterflowPremixedFlame(gas; reactants="H2:1,O2:1,AR:5",
            mdot_reactants=0.2, mdot_products=0.2, width=0.02)
        twin = CounterflowTwinPremixedFlame(gas; reactants="H2:1,O2:1,AR:5",
            mdot=0.2, width=0.02)
        jet = ImpingingJet(gas; reactants="H2:1,O2:1,AR:5", mdot=0.2, width=0.02)
        for wrapper in (premixed, twin, jet)
            wrapper.converged = true
            w_before = snapshot_transport(wrapper)
            @test_throws ArgumentError set_transport!(wrapper, :multicomponent)
            @test snapshot_transport(wrapper) == w_before
            @test set_transport!(wrapper, :multicomponent; data=mc, soret=true) === wrapper
            @test wrapper.transport_model === :multicomponent
            @test wrapper.soret_enabled
            @test wrapper.multicomponent_data === mc
            @test !wrapper.converged
            @test set_transport!(wrapper, :mixture_averaged; data=nothing, flux_gradient_basis=:mass) === wrapper
            @test wrapper.transport_model === :mixture_averaged
            @test !wrapper.soret_enabled
            @test wrapper.multicomponent_data === nothing
            @test wrapper.flux_gradient_basis === :mass
            set_transport!(wrapper,:mixture_averaged;transport_scales=scales)
            @test Arrhenius._flame_transport_scales(wrapper) == scales
            @test heat_release_rate(wrapper) == heat_release_rate(wrapper.flow)
        end

        # Verify wrapper Jacobian invalidation on a solved wrapper with cached workspace.
        twin_solved = CounterflowTwinPremixedFlame(gas; reactants="H2:1,O2:1,AR:5",
            mdot=0.2, width=0.02, grid=collect(range(0.0, 0.02; length=12)))
        solve!(twin_solved; refine_grid=false, auto=false)
        w_twin = Arrhenius._counterflow_workspace(twin_solved.flow)
        w_twin.jac_valid = true
        @test twin_solved.converged && w_twin.jac_valid
        @test set_transport!(twin_solved, :multicomponent; data=mc, soret=true) === twin_solved
        @test !twin_solved.converged && !w_twin.jac_valid
    end

    @testset "set_transport! catalytic jet rejects unsupported transport atomically" begin
        mktempdir() do directory
            ng = gas.n_species
            kH = findfirst(==("H"), gas.species_names)
            kH2 = findfirst(==("H2"), gas.species_names)
            elements = vcat(["Pt"], gas.elements)
            elemental = zeros(length(elements), ng + 1)
            elemental[1, 1] = 1.0
            elemental[2:end, 2:end] = gas.ele_matrix
            reactants = zeros(ng + 1, 1)
            products = zeros(ng + 1, 1)
            reactants[1, 1] = products[1, 1] = 1.0
            reactants[kH2 + 1, 1] = 1.0
            products[kH + 1, 1] = 2.0
            coefficients = zeros(ng + 1, 15)
            coefficients[:, 1] .= 298.15
            b(s) = collect(codeunits(s))
            path = joinpath(directory, "catalyst.npz")
            npzwrite(path, Dict{String,Any}(
                "surface_format_utf8" => b("arrhenius-surface-v1"),
                "phase_name_utf8" => b("site"),
                "species_names_utf8" => b(join(vcat(["PT"], gas.species_names), '\n')),
                "element_names_utf8" => b(join(elements, '\n')),
                "n_surface" => [1], "n_gas" => [ng],
                "site_density" => [2e-5], "site_sizes" => [1.0],
                "molecular_weights" => vcat([195.084], gas.MW),
                "elemental_matrix" => elemental, "reactants" => reactants,
                "products" => products, "orders" => reactants,
                "arrhenius" => reshape([10.0, 0.0, 0.0], 1, 3),
                "reversible" => [false], "coverage_a" => zeros(1, 1),
                "coverage_m" => zeros(1, 1), "coverage_energy" => zeros(1, 1, 4),
                "sticking_species" => [0], "sticking_order" => [0.0],
                "sticking_factor" => [0.0], "motz_wise" => [false],
                "thermo_type" => fill(2, ng + 1), "thermo_coefficients" => coefficients,
                "reference_pressure" => fill(one_atm, ng + 1),
                "initial_coverages" => [1.0],
                "initial_mole_fractions" => ones(ng) ./ ng,
                "initial_temperature" => [900.0], "initial_pressure" => [one_atm]))
            surf = SurfaceMechanism(path)
            cat = Arrhenius.CatalyticImpingingJet(gas, surf;
                reactants="H2:1,AR:4", mdot=0.06, T_inlet=900.0, T_surface=900.0)
            cat.converged = true
            before = snapshot_transport(cat)
            cat_msg = "catalytic jet currently requires mixture-averaged mole-gradient transport without Soret"
            for bad_call in (
                () -> set_transport!(cat, :multicomponent; data=mc),
                () -> set_transport!(cat, :mixture_averaged; data=mc, soret=true),
                () -> set_transport!(cat, :mixture_averaged; flux_gradient_basis=:mass),
            )
                err = try
                    bad_call()
                    nothing
                catch e
                    e
                end
                @test err isa ArgumentError && err.msg == cat_msg
            end
            @test_throws ArgumentError set_transport!(cat, :unknown_model)
            scale_error = ArgumentError("catalytic jet does not support transport_scales")
            @test_throws scale_error set_transport!(cat,:mixture_averaged;transport_scales=scales)
            @test snapshot_transport(cat) == before
            set_transport!(cat.flow,:mixture_averaged;transport_scales=scales)
            @test_throws scale_error solve!(cat)

            @test set_transport!(cat, "mixture-averaged"; data=nothing, soret=false, flux_gradient_basis=:mole) === cat
            @test cat.transport_model === :mixture_averaged
            @test !cat.soret_enabled
            @test cat.flux_gradient_basis === :mole
            @test !cat.converged
        end
    end

    @testset "two_point_stats counters and termination reasons" begin
        function counterflow_delta(before, after)
            return (
                newton_calls = after.newton_calls - before.newton_calls,
                newton_iterations = after.newton_iterations - before.newton_iterations,
                jacobians = after.jacobians - before.jacobians,
                fd_jacobians = after.fd_jacobians - before.fd_jacobians,
                chem_jac_failures = after.chem_jac_failures - before.chem_jac_failures,
                residual_evals = after.residual_evals - before.residual_evals,
                time_steps = after.time_steps - before.time_steps,
                time_step_failures = after.time_step_failures - before.time_step_failures,
                steady_failures = after.steady_failures - before.steady_failures,
            )
        end
        function snapshot_global()
            g = Arrhenius.COUNTERFLOW_STATS
            return (
                newton_calls = g.newton_calls,
                newton_iterations = g.newton_iterations,
                jacobians = g.jacobians,
                fd_jacobians = g.fd_jacobians,
                chem_jac_failures = g.chem_jac_failures,
                residual_evals = g.residual_evals,
                time_steps = g.time_steps,
                time_step_failures = g.time_step_failures,
                steady_failures = g.steady_failures,
            )
        end
        function check_matches_delta(tp, delta)
            for k in keys(delta)
                @test getproperty(tp, k) == getproperty(delta, k)
            end
        end

        seed = CounterflowDiffusionFlame(gas; fuel="H2:1", oxidizer="O2:1,AR:4",
            mdot_fuel=0.1, mdot_oxidizer=0.5, width=0.02,
            grid=collect(range(0.0, 0.02; length=12)))
        solve!(seed; refine_grid=false, auto=false)
        @test seed.converged

        # Before any trace, two_point_stats reports :not_run and all zeros.
        s0 = two_point_stats(seed)
        @test s0.termination_reason === :not_run
        @test s0.steps == 0 && s0.accepted_steps == 0 && s0.rejected_steps == 0
        @test s0.jacobians == 0 && s0.newton_calls == 0

        # 1. :max_steps and exact COUNTERFLOW_STATS delta match in both solver modes.
        for compat in (false, true)
            f = deepcopy(seed)
            g0 = snapshot_global()
            pts = two_point_control!(f; max_steps=2, initial_temperature_decrement=5.0,
                cantera_compatible=compat)
            delta = counterflow_delta(g0, snapshot_global())
            st = two_point_stats(f)
            @test st.termination_reason === :max_steps
            @test st.accepted_steps == length(pts) == 2
            @test st.rejected_steps == 0
            @test st.steps == 2
            @test st.branch_reversals == 0 && st.solver_failures == 0
            @test st.grid_changes == 0
            check_matches_delta(st, delta)

            # deepcopy of a traced flame reports :not_run.
            @test two_point_stats(deepcopy(f)).termination_reason === :not_run

            # Invalid arguments leave previous trace stats unchanged.
            @test_throws ArgumentError two_point_control!(f; max_steps=0)
            @test two_point_stats(f) == st
        end

        # 2. :schedule_complete (shorter, equal, empty) and :max_steps when length(schedule) > max_steps.
        for (sched, msteps, expected_acc, expected_reason) in (
                ([5.0, 5.0], 5, 2, :schedule_complete),
                ([5.0, 5.0], 2, 2, :schedule_complete),
                (Float64[], 3, 0, :schedule_complete),
                ([5.0, 5.0, 5.0], 2, 2, :max_steps))
            f = deepcopy(seed)
            g0 = snapshot_global()
            pts = two_point_control!(f; max_steps=msteps, temperature_decrement_schedule=sched)
            delta = counterflow_delta(g0, snapshot_global())
            st = two_point_stats(f)
            @test st.termination_reason === expected_reason
            @test st.accepted_steps == length(pts) == expected_acc
            @test st.steps == expected_acc
            check_matches_delta(st, delta)
        end

        # 3. :control_temperature_floor (no solve invoked on the floor step).
        begin
            f = deepcopy(seed)
            Tprof = temperature(f)
            target = minimum(Tprof) + 0.6 * (maximum(Tprof) - minimum(Tprof))
            jl = Arrhenius._counterflow_crossing(Tprof, f.grid, target, true)
            jr = Arrhenius._counterflow_crossing(Tprof, f.grid, target, false)
            # Land the lower control node strictly between inlet_T and inlet_T + 100 K.
            dT_floor = min(Tprof[jl] - f.fuel_temperature, Tprof[jr] - f.oxidizer_temperature) - 50.0
            g0 = snapshot_global()
            pts = two_point_control!(f; max_steps=5, initial_temperature_decrement=dT_floor,
                max_temperature_decrement=dT_floor, initial_control_spacing=0.6)
            delta = counterflow_delta(g0, snapshot_global())
            st = two_point_stats(f)
            @test isempty(pts)
            @test st.termination_reason === :control_temperature_floor
            @test st.steps == 0 && st.accepted_steps == 0 && st.rejected_steps == 0
            check_matches_delta(st, delta)
        end

        # 4. Pre-reset solve! ArgumentErrors (Amendment 2 & Stage 3 B1): must NOT accumulate stale seed stats.
        for bad_kwargs in (
                (; initial_time_step=-1.0),
                (; newton_options=NewtonPolicyOptions(; damping_trials=0)),
                (; newton_options=NewtonPolicyOptions(; step_bounds=:bad)),
                (; newton_options="invalid_options"))
            f = deepcopy(seed)
            solve!(f; refine_grid=false, auto=false)
            @test solver_stats(f).newton_calls > 0
            g0 = snapshot_global()
            @test_throws ArgumentError two_point_control!(f; max_steps=2, bad_kwargs...)
            delta = counterflow_delta(g0, snapshot_global())
            st = two_point_stats(f)
            @test st.termination_reason === :error
            @test st.steps == 0 && st.accepted_steps == 0 && st.rejected_steps == 0
            @test st.newton_calls == 0 && st.jacobians == 0 && st.residual_evals == 0
            check_matches_delta(st, delta)
        end

        # 5. :interrupt (custom exception in interrupt callback).
        begin
            struct StopTwoPointStatsTest <: Exception end
            f = deepcopy(seed)
            g0 = snapshot_global()
            @test_throws StopTwoPointStatsTest two_point_control!(f; max_steps=3,
                initial_temperature_decrement=5.0,
                interrupt=_ -> throw(StopTwoPointStatsTest()))
            delta = counterflow_delta(g0, snapshot_global())
            st = two_point_stats(f)
            @test st.termination_reason === :interrupt
            @test st.accepted_steps == 0 && st.rejected_steps == 1 && st.steps == 1
            check_matches_delta(st, delta)
        end

        # 6. :error on max_points overflow during adaptive refinement (propagates after solve! ran).
        begin
            f = deepcopy(seed)
            g0 = snapshot_global()
            @test_throws ErrorException two_point_control!(f; max_steps=2,
                initial_temperature_decrement=5.0, refine_grid=true, max_points=12)
            delta = counterflow_delta(g0, snapshot_global())
            st = two_point_stats(f)
            @test st.termination_reason === :error
            @test st.rejected_steps == 1 && st.steps == 1 && st.solver_failures == 0
            check_matches_delta(st, delta)
        end

        # 7. grid_changes > 0 under refine_grid=true.
        begin
            f = deepcopy(seed)
            g0 = snapshot_global()
            pts = two_point_control!(f; max_steps=2, initial_temperature_decrement=5.0,
                refine_grid=true, ratio=4.0, slope=0.1, curve=0.2, prune=0.05)
            delta = counterflow_delta(g0, snapshot_global())
            st = two_point_stats(f)
            @test st.termination_reason === :max_steps
            @test st.accepted_steps == length(pts) == 2
            @test st.grid_changes >= 1
            check_matches_delta(st, delta)
        end

        # 8. Solver failure outcomes (:error, :max_consecutive_errors, :strain_rate_tol),
        #    live branch-reversal rejection & exhaustion, and pre-solve errors.
        begin
            f = deepcopy(seed)
            # Scheduled solver failure gives :error with solver_failures==1.
            fail_opts = NewtonPolicyOptions(; counterflow_steady_maxiters=1, counterflow_transient_maxiters=1)
            g0 = snapshot_global()
            @test_throws ErrorException two_point_control!(f; max_steps=2,
                temperature_decrement_schedule=[5.0],
                max_time_steps=1,
                newton_options=fail_opts)
            delta = counterflow_delta(g0, snapshot_global())
            st = two_point_stats(f)
            @test st.termination_reason === :error
            @test st.solver_failures == 1 && st.rejected_steps == 1 && st.steps == 1
            check_matches_delta(st, delta)

            # Adaptive unscheduled failure with max_consecutive_errors=1 -> :max_consecutive_errors
            f2 = deepcopy(seed)
            g0 = snapshot_global()
            pts2 = two_point_control!(f2; max_steps=2, initial_temperature_decrement=5.0,
                max_consecutive_errors=1, max_time_steps=1,
                newton_options=fail_opts)
            delta = counterflow_delta(g0, snapshot_global())
            st2 = two_point_stats(f2)
            @test isempty(pts2)
            @test st2.termination_reason === :max_consecutive_errors
            @test st2.solver_failures == 1 && st2.rejected_steps == 1 && st2.steps == 1
            check_matches_delta(st2, delta)

            # Adaptive unscheduled failure with strain_rate_tol=2.0 -> :strain_rate_tol
            f3 = deepcopy(seed)
            g0 = snapshot_global()
            pts3 = two_point_control!(f3; max_steps=2, initial_temperature_decrement=5.0,
                strain_rate_tol=2.0, max_time_steps=1,
                newton_options=fail_opts)
            delta = counterflow_delta(g0, snapshot_global())
            st3 = two_point_stats(f3)
            @test isempty(pts3)
            @test st3.termination_reason === :strain_rate_tol
            @test st3.solver_failures == 1 && st3.rejected_steps == 1 && st3.steps == 1
            check_matches_delta(st3, delta)

            # Live branch-reversal fixture: retry (:max_steps), exhaustion (:max_consecutive_errors),
            # and low-strain termination (:strain_rate_tol) all via branch reversals.
            rev_seed = CounterflowDiffusionFlame(gas; fuel="H2:1", oxidizer="O2:1",
                mdot_fuel=0.5, mdot_oxidizer=3.0, T_oxidizer=500.0,
                grid=range(0.0, 0.018; length=12))
            solve!(rev_seed; refine_grid=false, max_time_steps=100)
            let rf = deepcopy(rev_seed)
                g0 = snapshot_global()
                rev_pts = two_point_control!(rf; max_steps=9,
                    initial_temperature_decrement=100.0, target_delta_Tmax=100.0,
                    unstable_control_spacing=0.8, cantera_compatible=true)
                delta = counterflow_delta(g0, snapshot_global())
                st_rev = two_point_stats(rf)
                @test length(rev_pts) == 6
                @test st_rev.accepted_steps == 6
                @test st_rev.branch_reversals == 1 && st_rev.solver_failures == 2
                @test st_rev.rejected_steps == 3 && st_rev.steps == 9
                @test st_rev.termination_reason === :max_steps
                check_matches_delta(st_rev, delta)
            end
            let rf2 = deepcopy(rev_seed)
                g0 = snapshot_global()
                rev_pts2 = two_point_control!(rf2; max_steps=15,
                    initial_temperature_decrement=100.0, target_delta_Tmax=100.0,
                    unstable_control_spacing=0.8, cantera_compatible=true)
                delta = counterflow_delta(g0, snapshot_global())
                st_rev2 = two_point_stats(rf2)
                @test length(rev_pts2) == 6
                @test st_rev2.accepted_steps == 6
                @test st_rev2.branch_reversals == 3 && st_rev2.solver_failures == 2
                @test st_rev2.rejected_steps == 5 && st_rev2.steps == 11
                @test st_rev2.termination_reason === :max_consecutive_errors
                check_matches_delta(st_rev2, delta)
            end
            let rf3 = deepcopy(rev_seed)
                g0 = snapshot_global()
                rev_pts3 = two_point_control!(rf3; max_steps=15,
                    initial_temperature_decrement=100.0, target_delta_Tmax=100.0,
                    unstable_control_spacing=0.8, strain_rate_tol=0.2,
                    cantera_compatible=true)
                delta = counterflow_delta(g0, snapshot_global())
                st_rev3 = two_point_stats(rf3)
                @test length(rev_pts3) == 6
                @test st_rev3.accepted_steps == 6
                @test st_rev3.branch_reversals == 1 && st_rev3.solver_failures == 2
                @test st_rev3.rejected_steps == 3 && st_rev3.steps == 9
                @test st_rev3.termination_reason === :strain_rate_tol
                check_matches_delta(st_rev3, delta)
            end

            # Pre-solve error inside set_two_point_control! (flat cold profile has no crossing):
            # does not increment steps or rejected_steps, and does not accumulate stale stats.
            flat = deepcopy(seed)
            flat.state[1, :] .= flat.fuel_temperature / 1000.0
            flat.converged = true
            g0 = snapshot_global()
            @test_throws ArgumentError two_point_control!(flat; max_steps=2,
                initial_temperature_decrement=5.0)
            delta = counterflow_delta(g0, snapshot_global())
            st_flat = two_point_stats(flat)
            @test st_flat.termination_reason === :error
            @test st_flat.steps == 0 && st_flat.accepted_steps == 0 && st_flat.rejected_steps == 0
            @test st_flat.newton_calls == 0 && st_flat.jacobians == 0
            check_matches_delta(st_flat, delta)
        end
    end
end

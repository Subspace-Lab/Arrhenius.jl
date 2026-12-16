using Test, Arrhenius, LinearAlgebra

function _native_esr_flame(mechanism)
    gas = CreateSolution(joinpath(@__DIR__, "..", "mechanism", mechanism * ".yaml"))
    hydrogen = mechanism == "h2o2"
    f = CounterflowDiffusionFlame(gas; fuel=hydrogen ? "H2:1" : "CH4:1",
        oxidizer=hydrogen ? "O2:1" : "O2:1,N2:3.76", mdot_fuel=hydrogen ? .5 : .12,
        mdot_oxidizer=hydrogen ? 3. : .18, T_oxidizer=hydrogen ? 500. : 300.,
        grid=range(0., hydrogen ? .018 : .03; length=hydrogen ? 12 : 24))
    solve!(f; refine_grid=false, max_time_steps=100)
    return f
end

function _native_esr_set_point!(f, point)
    f.grid = copy(point.grid)
    f.state = copy(point.state)
    f.fuel_mass_flux = point.fuel_mass_flux
    f.oxidizer_mass_flux = point.oxidizer_mass_flux
    return f
end

function _native_esr_scale_rate!(reaction, i, factor)
    reaction.Arrhenius_coeffs[i, 1] *= factor
    slot = findfirst(==(i), reaction.index_falloff)
    if !isnothing(slot)
        reaction.Arrhenius_0[slot, 1] *= factor
    end
end

function _native_esr_trace_fold!(f; ds, steps, scale, min_ds=ds/100)
    # The continuation startup checks its own tighter scaled backward error.
    Arrhenius._counterflow_newton!(f, CounterflowWorkspace(f); tolerance=1e-11, maxiters=12)
    points = pseudo_arclength!(f; parameter=:inlet_flux_scale, ds, max_ds=ds, min_ds,
        steps, state_scale=scale, stop_after_turning_points=1, max_corrector_iters=36,
        target_corrector_iters=30, tolerance=3e-12, residual_norm=:scaled)
    points[end].turning_point || error("ESR fixture did not bracket a fold: $(continuation_stats(f))")
    return points
end

# The reference quantity is the physical inlet mass flux at the fold. Restarting
# the trace renormalizes p, so compare fluxes rather than the local p values.
function _native_esr_local_fold!(f; ds=0.0005, steps=200, scale=20.)
    points = _native_esr_trace_fold!(f; ds, steps, scale)
    left, peak, right = points[end-2:end]
    left_span = peak.arclength - left.arclength
    right_span = right.arclength - peak.arclength
    left_slope = (peak.parameter - left.parameter) / left_span
    right_slope = (right.parameter - peak.parameter) / right_span
    curvature = (right_slope - left_slope) / (left_span + right_span)
    slope = right_slope - curvature * right_span
    offset = -slope / (2curvature)
    flux = peak.inlet_flux_base[1] * (peak.parameter + offset * (slope + curvature * offset))
    nearest = (left, peak, right)[argmin(abs.((offset + left_span, offset, offset - right_span)))]
    return (; point=nearest, flux)
end

function _native_esr_flux_fd(f, point, workspace)
    u, p = point.state, point.parameter
    base = point.inlet_flux_base
    step = .125
    residuals = map((-step, step)) do dp
        f.fuel_mass_flux, f.oxidizer_mass_flux = (p + dp) .* base
        counterflow_residual!(similar(u), f, u, workspace)
    end
    f.fuel_mass_flux, f.oxidizer_mass_flux = p .* base
    return (residuals[2] - residuals[1]) / (2step)
end

function _native_esr_progress!(out, gas, T, P, X, h, entropy, concentration, kinetics)
    concentration .= (P / (Arrhenius.R * T)) .* X
    Arrhenius.cal_s0_R!(entropy, gas, T, P, X)
    entropy .*= Arrhenius.R
    out .= Arrhenius.wdot!(similar(concentration), gas.reaction, T, concentration, entropy, h,
        kinetics; get_qdot=true, pressure=P)
    return out
end

# Construct the complete residual derivatives before solving. For high-pressure
# sensitivities perturb just the high-pressure A, evaluating net progress afresh.
function _native_esr_rhs(f, u, workspace; high_pressure=false, energy=true)
    gas, properties = f.gas, workspace.properties
    reaction = gas.reaction
    n, nr = gas.n_species, reaction.n_reactions
    B, N = size(u)
    rhs = zeros(B * N + 1, nr)
    entropy, concentration = zeros(n), zeros(n)
    kinetics = Arrhenius.KineticsWorkspace(reaction)
    progress = zeros(nr)
    stoich = Matrix(reaction.vk)
    for j in 2:N-1
        T = 1000u[1,j]
        X = view(properties.X, :, j)
        h = view(properties.h, :, j)
        evaluate!() = _native_esr_progress!(progress, gas, T, f.pressure, X, h,
            entropy, concentration, kinetics)
        evaluate!()
        rate_derivative = copy(progress)
        if high_pressure
            step = 1e-3
            for i in reaction.index_falloff
                A = reaction.Arrhenius_coeffs[i, 1]
                samples = map((-2step, -step, step, 2step)) do perturbation
                    reaction.Arrhenius_coeffs[i, 1] = A * exp(perturbation)
                    evaluate!()[i]
                end
                reaction.Arrhenius_coeffs[i, 1] = A
                rate_derivative[i] = (samples[1] - 8samples[2] + 8samples[3] - samples[4]) / (12step)
            end
        end
        mass_sources = stoich .* transpose(rate_derivative)
        factor = Arrhenius._flame_timescale / properties.rho[j]
        first_row = (j-1)*B + 1
        rhs[first_row .+ (1:n), :] .= -factor .* gas.MW .* mass_sources
        if energy
            cpmean = dot(view(u, 2:n+1, j), view(properties.cp, :, j) ./ gas.MW)
            rhs[first_row, :] .= vec(transpose(h) * mass_sources) .* (factor / (1000cpmean))
        end
    end
    return rhs
end

function _native_esr_dense_band(band, u)
    B = size(u, 1)
    bw = 2B-1
    m = length(u)
    J = zeros(m, m)
    for col in 1:m, row in max(1, col-bw):min(m, col+bw)
        J[row,col] = band[2bw+1+row-col,col]
    end
    return J
end

function _native_esr_forward(J, fp, point, rhs, constraint)
    u = point.state
    p = point.parameter
    if constraint === :arclength
        weights = [point.state_scale * max(.05maximum(abs, row), 1e-7) for row in eachrow(u)]
        cu = point.tangent_state ./ weights.^2 ./ length(u)
        cp = point.tangent_parameter / point.parameter_scale^2
    else
        peak = argmax(view(u, 1, :))
        tangent = normalize([2point.tangent_parameter/p, 1000point.tangent_state[1,peak]])
        cu = zeros(size(u))
        cu[1,peak] = 1000tangent[2]
        cp = 2tangent[1]/p
    end
    solution = [J vec(fp); transpose(vec(cu)) cp] \ rhs
    return solution[end, :] / p
end

function _native_esr_deflated_fold(f, point, constraints)
    u = f.state
    fp = vec(Arrhenius._esr_flux_derivative(f, u, point.inlet_flux_base))
    bw = 2size(u, 1) - 1
    return map((:banded, :block_tridiagonal)) do solver
        w = CounterflowWorkspace(f; linear_solver=solver)
        residual = counterflow_residual!(similar(u), f, u, w)
        Arrhenius._counterflow_jacobian!(f, u, w, residual; update_transport=true)
        pivots, shifted = Arrhenius._continuation_factor!(w, bw, length(u))
        product!(y, x) = Arrhenius._counterflow_product!(y, w, 'T', x)
        return map(constraints) do constraint
            cu, cp = Arrhenius._esr_constraint(point, constraint)
            solves = Ref(0)
            function solve_with_fault!(trans, v)
                Arrhenius._counterflow_backsolve!(w, pivots, trans, v)
                solves[] += 1
                # Spoil only the Schur trial at an interior temperature row.
                # The parameter denominator uses endpoint rows and stays intact.
                !shifted && solves[] == 1 && (v[size(u, 1) + 1] += max(1., norm(v, Inf)))
                return v
            end
            phi, residual, used_dbe = Arrhenius._esr_bordered_adjoint!(solve_with_fault!, product!,
                shifted, fp, vec(cu), cp, inv(point.parameter))
            @info "Native ESR forced fold DBE" solver constraint shifted residual
            @test used_dbe && residual <= 1e-10 * max(inv(point.parameter), 1.)
            Arrhenius._esr_projection(f, u, w, reshape(phi, size(u)), :overall)
        end
    end
end

function _native_esr_check_point(f, point; falloff=false, mutations=false)
    base = point.inlet_flux_base
    local_flame = _native_esr_set_point!(deepcopy(f), point)
    workspace = CounterflowWorkspace(local_flame)
    u = local_flame.state
    fp_fd = _native_esr_flux_fd(local_flame, point, workspace)
    fp = Arrhenius._esr_flux_derivative(local_flame, u, base)
    fp_error = norm(fp - fp_fd, Inf)
    @test fp_error < 1e-12
    excess_left = argmax(view(u, 2:f.gas.n_species+1, 1)) + 1
    excess_right = argmax(view(u, 2:f.gas.n_species+1, size(u, 2))) + 1
    @test fp[excess_left, 1] == fp[excess_right, end] == 0
    if mutations
        mutant = copy(fp)
        mutant[excess_left, 1] = base[1] * f.fuel_Y[excess_left-1]
        mutant[excess_right, end] = base[2] * f.oxidizer_Y[excess_right-1]
        fp_mutation = norm(mutant - fp_fd, Inf)
        @info "Native ESR boundary mutation" fp_mutation
        @test fp_mutation > .1
    end

    residual = counterflow_residual!(similar(u), local_flame, u, workspace)
    J = _native_esr_jacobian(local_flame, u, workspace, residual)
    rhs = _native_esr_rhs(local_flame, u, workspace)
    rhs_high = falloff ? _native_esr_rhs(local_flame, u, workspace; high_pressure=true) : nothing
    timing = Ref{Any}()
    constraints = (:arclength, :reduced_q)
    dbe = mutations ? _native_esr_deflated_fold(local_flame, point, constraints) : nothing
    for (ic, constraint) in pairs(constraints)
        sensitivities(solver; kwargs...) = extinction_strain_rate_sensitivities(f, point;
            fluxbase=base, solver, constraint, kwargs...)
        band = sensitivities(:banded; timing)
        band_timing = timing[]
        block = sensitivities(:block_tridiagonal; timing)
        block_timing = timing[]
        expected = _native_esr_forward(J, fp_fd, point, rhs, constraint)
        forward_error = norm(band - expected, Inf)
        block_error = norm(block - band, Inf)
        @info "Native ESR parity" n_species=f.gas.n_species point.parameter point.tangent_parameter constraint fp_error forward_error block_error band_timing block_timing
        @test forward_error < 1e-10
        @test block_error < 1e-11
        @test band_timing.bordered_residual <= 1e-10 * max(inv(point.parameter), 1.)
        @test block_timing.bordered_residual <= 1e-10 * max(inv(point.parameter), 1.)
        if falloff
            high = sensitivities(:banded; falloff_mode=:high_p)
            low = sensitivities(:banded; falloff_mode=:low_p)
            ids = f.gas.reaction.index_falloff
            @test any(>(0), f.gas.reaction.index_falloff_Troe)
            @test any(<(0), f.gas.reaction.index_falloff_Troe)
            identity_error = norm((high + low - band)[ids], Inf)
            fd_high = _native_esr_forward(J, fp_fd, point, rhs_high, constraint)
            high_error = norm((fd_high - high)[ids], Inf)
            @info "Native ESR falloff" constraint identity_error high_error
            @test identity_error < 1e-12
            @test high_error < 1e-10
            @test all(iszero, low[setdiff(eachindex(low), ids)])
        end
        if mutations
            dbe_forward_error = norm(dbe[1][ic] - expected, Inf)
            dbe_block_error = norm(dbe[2][ic] - dbe[1][ic], Inf)
            @info "Native ESR fold DBE parity" constraint dbe_forward_error dbe_block_error
            @test dbe_forward_error < 1e-10
            @test dbe_block_error < 1e-11
            no_energy = _native_esr_rhs(local_flame, u, workspace; energy=false)
            energy_error = norm(_native_esr_forward(J, fp_fd, point, no_energy, constraint) - band, Inf)
            transport_error = norm(sensitivities(:banded; update_transport=false) - band, Inf)
            @info "Native ESR mutations" constraint energy_error transport_error
            @test energy_error > 1e-2
            @test transport_error > 1e-4
        end
    end
end

function _native_esr_check_restoration(f, point)
    w = Arrhenius._counterflow_workspace(f)
    w.jac_valid, w.jac_age = true, 4
    snapshot() = (copy(f.grid), copy(f.state), f.anchor,
        f.fuel_mass_flux, f.oxidizer_mass_flux, f.converged, w.jac_valid, w.jac_age)
    original = snapshot()
    grid, state = f.grid, f.state
    base = point.inlet_flux_base
    explicit = extinction_strain_rate_sensitivities(f, point; fluxbase=base)
    @test snapshot() == original
    @test f.grid === grid && f.state === state
    @test Arrhenius._COUNTERFLOW_WORKSPACES[f] === w
    # A typed timing sink rejects the diagnostic tuple after assembly and
    # projection, exercising the finally block with the earlier point active.
    @test_throws MethodError extinction_strain_rate_sensitivities(f, point;
        fluxbase=base, timing=Ref(0))
    @test snapshot() == original
    @test f.grid === grid && f.state === state

    at_point = _native_esr_set_point!(deepcopy(f), point)
    implicit = extinction_strain_rate_sensitivities(at_point, point)
    @test norm(implicit - explicit, Inf) < 1e-11

    for options in ((; parameter=:pressure), (; constraint=:unknown),
                    (; solver=:unknown), (; falloff_mode=:unknown), (; fluxbase=(0., 1.)))
        @test_throws ArgumentError extinction_strain_rate_sensitivities(f, point; options...)
    end
    for changes in ((; parameter=0.), (; state=point.state[1:end-1, :]))
        fields = map(fieldnames(typeof(point))) do name
            get(changes, name, getfield(point, name))
        end
        bad_point = CounterflowContinuationPoint(fields...)
        @test_throws ArgumentError extinction_strain_rate_sensitivities(f, bad_point)
    end
    @test snapshot() == original

    controlled = deepcopy(at_point)
    target = minimum(temperature(controlled)) +
        .6 * (maximum(temperature(controlled)) - minimum(temperature(controlled)))
    set_two_point_control!(controlled; temperature=target)
    @test_throws ArgumentError extinction_strain_rate_sensitivities(controlled, point)
    controlled = deepcopy(at_point)
    set_one_point_control!(controlled; temperature=target)
    @test_throws ArgumentError extinction_strain_rate_sensitivities(controlled, point)

    adapter = Arrhenius._counterflow_property_adapter(at_point)
    properties = Arrhenius.FlameWorkspace(adapter)
    @test isempty(properties.band)
    @test isempty(properties.steady_jacobian)
    @test isempty(properties.perturbed)
    @test isempty(properties.residual_perturbed)
    @test isempty(properties.correction)
    block_workspace = CounterflowWorkspace(at_point; linear_solver=:block_tridiagonal)
    @test isempty(block_workspace.band)
    @test isempty(block_workspace.jacobian)
end

function _native_esr_check_soret(gas)
    mechanism = joinpath(@__DIR__, "..", "mechanism", "h2o2.yaml")
    data = Arrhenius.MultiTransportData(mechanism * ".multicomponent.npz", gas; mechanism)
    f = CounterflowDiffusionFlame(gas; fuel="H2:1", oxidizer="O2:1,AR:4",
        mdot_fuel=.1, mdot_oxidizer=.5, grid=range(0., .02; length=12))
    solve!(f; refine_grid=false, auto=false, cantera_compatible=true)
    set_transport!(f, :mixture_averaged; data, soret=true)
    solve!(f; refine_grid=false, auto=false, cantera_compatible=true)
    @test f.converged && f.soret_enabled && maximum(temperature(f)) > 1000
    Arrhenius._counterflow_newton!(f, CounterflowWorkspace(f); tolerance=1e-11, maxiters=12)
    point = first(pseudo_arclength!(f; parameter=:inlet_flux_scale, steps=1, ds=.001, state_scale=20.))
    full = extinction_strain_rate_sensitivities(f, point; fluxbase=point.inlet_flux_base)
    frozen = extinction_strain_rate_sensitivities(f, point; fluxbase=point.inlet_flux_base,
        update_transport=false)
    transport_error = norm(full - frozen, Inf)
    @info "Native ESR Soret transport mutation" transport_error
    @test transport_error > 1e-4
end

function _native_esr_check_recontinuation(seed, fold)
    step = log(1.01)
    point = fold.point
    constraints = (:arclength, :reduced_q)
    adjoints = map(constraints) do constraint
        extinction_strain_rate_sensitivities(seed, point; constraint, fluxbase=point.inlet_flux_base)
    end
    dominant = sortperm(abs.(first(adjoints)); rev=true)[1:3]
    for i in dominant
        fluxes = map((-step, step)) do delta
            perturbed = deepcopy(seed)
            _native_esr_scale_rate!(perturbed.gas.reaction, i, exp(delta))
            solve!(perturbed; refine_grid=false, auto=false, max_time_steps=100)
            localized = _native_esr_local_fold!(perturbed; ds=.001, steps=500)
            @test abs(localized.point.tangent_parameter) < .01
            localized.flux
        end
        finite_difference = log(fluxes[2] / fluxes[1]) / (2step)
        for (constraint, adjoint) in zip(constraints, adjoints)
            relative_error = abs(adjoint[i] / finite_difference - 1)
            @info "Native ESR recontinuation" reaction=i constraint fold_flux=fold.flux perturbed_fluxes=fluxes adjoint=adjoint[i] finite_difference relative_error
            @test relative_error < .02
        end
    end
end

function _native_esr_jacobian(f, u, workspace, residual)
    band = Arrhenius._counterflow_jacobian!(f, u, workspace, residual; update_transport=true)
    J = _native_esr_dense_band(band, u)
    counterflow_residual!(residual, f, u, workspace)
    return J
end

@testset "Native counterflow ESR sensitivities" begin
    threads = BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    try
        @testset "Hydrogen fold, recontinuation and restore" begin
            f = _native_esr_flame("h2o2")
            @test f.converged && maximum(temperature(f)) > 1500
            curve = _native_esr_trace_fold!(f; ds=.045, steps=1500, scale=20.)
            seed = _native_esr_set_point!(deepcopy(f), curve[end-4])
            fold = _native_esr_local_fold!(deepcopy(seed); ds=.001, steps=500)
            @info "Native ESR hydrogen fold" coarse_steps=length(curve)-1 fold.flux fold.point.tangent_parameter fold.point.residual_inf
            @test abs(fold.point.tangent_parameter) < .01
            _native_esr_check_point(f, fold.point; mutations=true)
            _native_esr_check_recontinuation(seed, fold)
            _native_esr_check_restoration(f, curve[2])
            _native_esr_check_soret(f.gas)
        end
        @testset "GRI-Mech forward and falloff pressure derivatives" begin
            f = _native_esr_flame("gri30")
            @test f.converged && maximum(temperature(f)) > 1200
            point = first(pseudo_arclength!(f; parameter=:inlet_flux_scale, steps=1, ds=.001))
            _native_esr_check_point(f, point; falloff=true)
        end
        @testset "Deflated transpose at a singular state Jacobian" begin
            J = [0. 2. 0.; 0. 1. 0.; 0. 0. 3.]
            shifted = lu(J + 1e-10I)
            fp, cu, cp, target = [1., 2., .1], [2., 1., .5], .5, .75
            function solve_shifted!(trans, v)
                return ldiv!(trans == 'N' ? shifted : transpose(shifted), v)
            end
            product!(y, x) = mul!(y, transpose(J), x)
            phi, residual, used_dbe = Arrhenius._esr_bordered_adjoint!(solve_shifted!,
                product!, true, fp, cu, cp, target)
            expected = [transpose(J) cu; transpose(fp) cp] \ [0., 0., 0., target]
            @info "Native ESR singular bordered solve" residual
            @test used_dbe
            @test residual < 1e-10
            @test norm(phi - expected[1:end-1], Inf) < 1e-10
        end
    finally
        BLAS.set_num_threads(threads)
    end
end

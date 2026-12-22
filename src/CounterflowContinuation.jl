"""A counterflow pseudo-arclength point, with its grid, state and oriented tangent.
Supported parameters: fuel_mass_flux, oxidizer_mass_flux, pressure, inlet_flux_scale (proportional scaling of both inlet mass fluxes), or control_temperature for a controlled diffusion flame.
The bordered correction uses banded block elimination with deflation near a simple fold.
"""
struct CounterflowContinuationPoint
    parameter::Float64
    max_temperature::Float64
    max_strain_rate::Float64
    state::Matrix{Float64}
    residual_inf::Float64
    arclength::Float64
    turning_point::Bool
    tangent_state::Matrix{Float64}
    tangent_parameter::Float64
    next_step::Float64
    minimum_step::Float64
    maximum_step::Float64
    parameter_scale::Float64
    state_scale::Float64
    pressure::Float64
    fuel_mass_flux::Float64
    oxidizer_mass_flux::Float64
    inlet_flux_base::Tuple{Float64,Float64}
    # Reconstruct the same chord on restart without saving band matrices or pivots.
    linearization::Union{Nothing,Tuple{Matrix{Float64},Float64,Int}}
    grid::Vector{Float64}
end

CounterflowContinuationPoint(args::Vararg{Any,18}) = CounterflowContinuationPoint(args..., nothing, Float64[])
CounterflowContinuationPoint(args::Vararg{Any,19}) = CounterflowContinuationPoint(args..., Float64[])

function _continuation_factor!(w, bw, n)
    copyto!(w.jacobian, w.band)
    for shifted in (false, true)
        if shifted
            # Only the inverse solves use a shift. DBE residuals use the original A.
            copyto!(w.band, w.jacobian)
            scale = maximum(abs, @view(w.band[bw+1:end, :]))
            shift = sqrt(eps(Float64)) * (iszero(scale) ? 1.0 : scale)
            @views w.band[2bw+1, :] .+= shift
        end
        try
            _, piv = LAPACK.gbtrf!(bw, bw, n, w.band)
            return piv, shifted
        catch err
            # Julia's gbtrf! reports a positive LAPACK info as LAPACKException.
            (err isa SingularException || (err isa LAPACKException && err.info > 0)) || rethrow()
        end
    end
    return nothing
end

function _continuation_factor!(w::_BlockCounterflowWorkspace,bw,n)
    a = w.blocks
    for shifted in (false,true)
        shift = 0.0
        if shifted
            scale = maximum(maximum(abs,block) for blocks in (a.L,a.D,a.U) for block in blocks)
            shift = sqrt(eps(Float64)) * (iszero(scale) ? 1.0 : scale)
        end
        try
            _factor_blocks!(a,shift)
            return w.pivots,shifted
        catch err
            (err isa SingularException || (err isa LAPACKException && err.info > 0)) || rethrow()
        end
    end
    return nothing
end

function _banded_matvec!(y, ab, kl, ku, x)
    fill!(y, 0)
    diag = kl + ku + 1
    @inbounds for j in eachindex(x)
        for i in max(1, j-ku):min(length(y), j+kl)
            y[i] += ab[diag+i-j, j] * x[j]
        end
    end
    return y
end

function _continuation_dbe_workspace(n)
    return (phi=zeros(n), psi=zeros(n), w1=zeros(n), w2=zeros(n), product=zeros(n),
            residual=zeros(n), solves=Ref(0))
end

"""Solve [A b; c' d] [x; dp] = [f; g] by deflating one small singular value."""
function _bordered_solve_chan_dbe!(x, ab, lu_band, piv, kl, ku, f, b, c, d, g, work)
    function solve_band!(trans, v)
        work.solves[] += 1
        LAPACK.gbtrs!(trans, kl, ku, length(v), lu_band, piv, v)
    end
    product!(y, v) = _banded_matvec!(y, ab, kl, ku, v)
    return _bordered_dbe_kernel!(x, solve_band!, product!, f, b, c, d, g, work)
end

function _bordered_dbe_kernel!(x, solve!, product!, f, b, c, d, g, work)
    (; phi, psi, w1, w2, product, residual, solves) = work
    solves[] = 0
    # At a simple fold, c has a nonzero projection onto the right null vector.
    copyto!(phi, c)
    iszero(norm(phi, Inf)) && fill!(phi, 1.0)
    normalize!(phi)
    for _ in 1:2
        copyto!(psi, phi)
        solve!('T', psi)
        normalize!(psi)
        copyto!(phi, psi)
        solve!('N', phi)
        normalize!(phi)
    end

    function solve_deflated!(v, rhs)
        along_left = dot(psi, rhs)
        @. v = rhs - along_left * psi
        solve!('N', v)
        along_right = dot(phi, v)
        @. v -= along_right * phi
    end
    solve_deflated!(w2, b)
    product!(product, w2)
    @. product = b - product
    a12 = dot(psi, product)
    a22 = d - dot(c, w2)
    product!(product, phi)
    a11, a21 = dot(psi, product), dot(c, phi)

    # Factor the exact 2-by-2 border with partial pivoting, once for both RHSs.
    swap_rows = abs(a21) > abs(a11)
    if swap_rows
        a11, a21 = a21, a11
        a12, a22 = a22, a12
    end
    iszero(a11) && throw(SingularException(1))
    multiplier = a21 / a11
    pivot = a22 - multiplier * a12
    iszero(pivot) && throw(SingularException(2))

    dp = 0.0
    copyto!(residual, f)
    border_rhs = g
    rhs_norm = max(norm(f, Inf), abs(g))
    for pass in 1:2
        solve_deflated!(w1, residual)
        product!(product, w1)
        @. product = residual - product
        h1, h2 = dot(psi, product), border_rhs - dot(c, w1)
        if swap_rows
            h1, h2 = h2, h1
        end
        delta = (h2 - multiplier * h1) / pivot
        alpha = (h1 - a12 * delta) / a11
        @. w1 = w1 - delta * w2 + alpha * phi
        if pass == 2
            x .+= w1
            return dp + delta
        end
        dp = delta
        product!(product, w1)
        @. residual = f - product - b * dp
        border_rhs = g - dot(c, w1) - d * dp
        copyto!(x, w1)
        max(norm(residual, Inf), abs(border_rhs)) <= 1e-11 * rhs_norm && break
    end
    return dp
end

"""One solution produced by two-point control, with its grid and control-node indices."""
struct TwoPointControlPoint
    control_temperature::Float64
    temperature_decrement::Float64
    max_temperature::Float64
    max_strain_rate::Float64
    fuel_mass_flux::Float64
    oxidizer_mass_flux::Float64
    state::Matrix{Float64}
    solve_seconds::Float64
    left_control_index::Int
    right_control_index::Int
    control_points::NTuple{4,Float64}
    grid::Vector{Float64}
end

function _two_point_next_decrement(step, delta, target, limit)
    if delta < .8target
        return min(step + 3., limit)
    elseif delta > target
        return step * (.9target / delta)
    end
    return step
end

function _two_point_failure_action(strain, amax, tol, scheduled, step, errors, limit)
    strain / amax < tol && return (:stop, step, errors)
    scheduled && return (:rethrow, step, errors)
    errors += 1
    return (errors >= limit ? :exhausted : :retry, step * .7, errors)
end

_two_point_branch_reversal(enabled::Bool, scheduled::Bool, strain::Float64,
    amax::Float64, Tmax_old::Float64, new_Tmax::Float64) =
    enabled && !scheduled && strain <= .98amax && new_Tmax > Tmax_old

Base.@kwdef mutable struct _TwoPointStats
    accepted_steps::Int = 0
    rejected_steps::Int = 0
    branch_reversals::Int = 0
    solver_failures::Int = 0
    grid_changes::Int = 0
    newton_calls::Int = 0
    newton_iterations::Int = 0
    jacobians::Int = 0
    fd_jacobians::Int = 0
    chem_jac_failures::Int = 0
    residual_evals::Int = 0
    time_steps::Int = 0
    time_step_failures::Int = 0
    steady_failures::Int = 0
    termination_reason::Symbol = :not_run
end

const _TWO_POINT_STATS = WeakKeyDict{CounterflowDiffusionFlame,_TwoPointStats}()
const _TWO_POINT_STATS_LOCK = ReentrantLock()

function _accumulate_two_point_solver_stats!(dst::_TwoPointStats, s::CounterflowStats)
    dst.newton_calls += s.newton_calls
    dst.newton_iterations += s.newton_iterations
    dst.jacobians += s.jacobians
    dst.fd_jacobians += s.fd_jacobians
    dst.chem_jac_failures += s.chem_jac_failures
    dst.residual_evals += s.residual_evals
    dst.time_steps += s.time_steps
    dst.time_step_failures += s.time_step_failures
    dst.steady_failures += s.steady_failures
    return dst
end

"""
    two_point_stats(flame::CounterflowDiffusionFlame)

Work performed by the most recent `two_point_control!` trace on `flame`.

Returns a named tuple with `steps` (`accepted_steps + rejected_steps`),
`accepted_steps`, `rejected_steps`, `branch_reversals`, `solver_failures`,
`grid_changes`, cumulative per-solve counters (`newton_calls`,
`newton_iterations`, `jacobians`, `fd_jacobians`, `chem_jac_failures`,
`residual_evals`, `time_steps`, `time_step_failures`, `steady_failures`),
and `termination_reason`.

`steps` counts attempted solves; control-temperature floor exits and errors
raised before `solve!` do not increment `steps` or `rejected_steps`.
`grid_changes` counts accepted steps whose mesh changed from the previous
accepted grid. Possible `termination_reason` values are `:not_run`,
`:max_steps`, `:schedule_complete`, `:control_temperature_floor`,
`:strain_rate_tol`, `:max_consecutive_errors`, `:interrupt`, and `:error`.
Invalid continuation arguments validated before stepping leave any previous
trace stats unchanged, and a `deepcopy` of `flame` reports `:not_run`.
"""
function two_point_stats(f::CounterflowDiffusionFlame)
    s = lock(_TWO_POINT_STATS_LOCK) do
        get(_TWO_POINT_STATS, f, _TwoPointStats())
    end
    return (; steps=s.accepted_steps + s.rejected_steps,
            s.accepted_steps, s.rejected_steps, s.branch_reversals,
            s.solver_failures, s.grid_changes, s.newton_calls,
            s.newton_iterations, s.jacobians, s.fd_jacobians,
            s.chem_jac_failures, s.residual_evals, s.time_steps,
            s.time_step_failures, s.steady_failures, s.termination_reason)
end

"""Trace a counterflow diffusion flame with Cantera's two-point temperature schedule.

At every step, choose control locations from the first/last crossing of the
current relative temperature, lower the selected temperatures by the current
decrement, and solve on the current grid. Set `refine_grid=true` to adapt the
grid at each step using `ratio`, `slope`, `curve`, `prune` and `max_points`.
The default refinement criteria and temperature schedule follow Cantera's
diffusion_flame_continuation example. A failed step restores the last accepted
flame. Adaptive runs also restore it when peak temperature rises after strain
has fallen to at most 98% of its running maximum. Set
`reject_branch_reversal=false` to follow the Cantera tutorial through such
a rise in either solver mode. Rejected solves count toward `max_steps` and are
recorded alongside cumulative solver work and the exit reason in
`two_point_stats(flame)` (while `solver_stats(flame)` holds the last individual
`solve!` call). The running maximum starts at the seed strain, including on
unstable-branch restarts. A grid-size limit or an exception from `interrupt`
then propagates.
"""
function two_point_control!(f::CounterflowDiffusionFlame; max_steps=1000,
        initial_temperature_decrement=20., max_temperature_decrement=100.,
        target_delta_Tmax=20., initial_control_spacing=.6,
        unstable_control_spacing=.95, strain_rate_tol=.1,
        temperature_decrement_schedule=nothing,refine_grid::Bool=false,
        ratio=4.,slope=.1,curve=.2,prune=.05,max_points=1200,interrupt=nothing,
        max_consecutive_errors=3, max_time_steps=100, initial_time_step=1.0e-5, loglevel=0,
        newton_options=nothing,cantera_compatible::Bool=false,reject_branch_reversal::Bool=true)
    (f.converged && !_has_control(f)) ||
        throw(ArgumentError("two-point continuation requires a converged flame with control disabled"))
    max_steps>=1 && max_consecutive_errors>=1 ||
        throw(ArgumentError("max_steps and max_consecutive_errors must be positive"))
    all(x->isfinite(x)&&x>0,(initial_temperature_decrement,max_temperature_decrement,
        target_delta_Tmax,strain_rate_tol)) || throw(ArgumentError("continuation schedule values must be positive and finite"))
    0<initial_control_spacing<unstable_control_spacing<1 ||
        throw(ArgumentError("require 0 < initial_control_spacing < unstable_control_spacing < 1"))

    schedule=isnothing(temperature_decrement_schedule) ? nothing : Float64.(temperature_decrement_schedule)
    isnothing(schedule) || all(x->isfinite(x)&&x>0,schedule) ||
        throw(ArgumentError("temperature_decrement_schedule must contain positive finite values"))
    if refine_grid
        _check_counterflow_refine_criteria(ratio,slope,curve,prune)
    end
    refinement=refine_grid ? (;ratio,slope,curve,prune,max_points) : (;)
    points=TwoPointControlPoint[]
    tp_stats=_TwoPointStats()
    reason=:error
    broke=false
    # A caller may throw even an ordinary solver exception to request a stop.
    in_interrupt=Ref(false)
    function checked_interrupt(count)
        in_interrupt[]=true
        interrupt(count)
        in_interrupt[]=false
        return nothing
    end
    solver_interrupt=isnothing(interrupt) ? nothing : checked_interrupt
    step=min(Float64(initial_temperature_decrement),Float64(max_temperature_decrement))
    Tmax_old=maximum(temperature(f)); amax=_two_point_max_strain_rate(f,f.state)
    strain=amax; errors=0
    try
        for i in 1:max_steps
            if !isnothing(schedule) && i>length(schedule)
                reason=:schedule_complete
                broke=true
                break
            end
            !isnothing(schedule) && (step=schedule[i])
            spacing=strain>.98amax ? initial_control_spacing : unstable_control_spacing
            target=minimum(temperature(f))+spacing*(maximum(temperature(f))-minimum(temperature(f)))
            saved_state=copy(f.state); saved_control=f.control_points
            saved_grid=copy(f.grid); saved_anchor=f.anchor
            saved_mf=f.fuel_mass_flux; saved_mo=f.oxidizer_mass_flux; saved_converged=f.converged
            function restore_step!()
                _invalidate_counterflow_jacobian!(f)
                f.grid=saved_grid; f.anchor=saved_anchor
                f.state=saved_state; f.control_points=saved_control
                f.fuel_mass_flux=saved_mf; f.oxidizer_mass_flux=saved_mo; f.converged=saved_converged
            end
            solve_ran=false
            stats_accumulated=false
            gen_before=_counterflow_solve_generation(f)
            try
                set_two_point_control!(f;temperature=target,decrement=step)
                ctrl=f.control_points
                if ctrl[2]<f.fuel_temperature+100 || ctrl[4]<f.oxidizer_temperature+100
                    restore_step!()
                    reason=:control_temperature_floor
                    broke=true
                    break
                end
                t0=time_ns()
                gen_before=_counterflow_solve_generation(f)
                solve!(f;refine_grid,refinement...,auto=false,max_time_steps,initial_time_step,loglevel,
                    interrupt=solver_interrupt,newton_options,cantera_compatible)
                solve_ran=true
                _accumulate_two_point_solver_stats!(tp_stats,solver_stats(f))
                stats_accumulated=true
                elapsed=(time_ns()-t0)/1e9
                left_index=findfirst(==(ctrl[1]),f.grid)
                right_index=findfirst(==(ctrl[3]),f.grid)
                (!isnothing(left_index) && !isnothing(right_index)) ||
                    error("two-point control coordinates must remain on the grid")
                new_Tmax=maximum(temperature(f)); new_strain=_two_point_max_strain_rate(f,f.state)
                if _two_point_branch_reversal(reject_branch_reversal,!isnothing(schedule),
                        strain,amax,Tmax_old,new_Tmax)
                    restore_step!()
                    tp_stats.rejected_steps+=1
                    tp_stats.branch_reversals+=1
                    attempted=step
                    action,step,errors=_two_point_failure_action(strain,amax,strain_rate_tol,
                        false,step,errors,max_consecutive_errors)
                    loglevel>0 && println("two-point step $i rejected branch reversal: Tmax=$Tmax_old -> $new_Tmax K, attempted dT=$attempted K, $action dT=$step K")
                    action===:retry && continue
                    reason=action===:stop ? :strain_rate_tol : :max_consecutive_errors
                    broke=true
                    break
                end
                Tmax=new_Tmax; strain=new_strain
                push!(points,TwoPointControlPoint(target,step,Tmax,strain,
                    f.fuel_mass_flux,f.oxidizer_mass_flux,copy(f.state),elapsed,
                    left_index,right_index,ctrl,copy(f.grid)))
                tp_stats.accepted_steps+=1
                f.grid!=saved_grid && (tp_stats.grid_changes+=1)
                errors=0
                delta=abs(Tmax-Tmax_old)
                if isnothing(schedule)
                    step=_two_point_next_decrement(step,delta,target_delta_Tmax,max_temperature_decrement)
                end
                amax=max(strain,amax); Tmax_old=Tmax
                loglevel>0 && println("two-point step $i: Tmax=$Tmax K strain=$strain 1/s dT=$step K")
            catch err
                failed_grid_size=length(f.grid)
                solve_ran=solve_ran || (_counterflow_solve_generation(f)!=gen_before)
                if solve_ran && !stats_accumulated
                    _accumulate_two_point_solver_stats!(tp_stats,solver_stats(f))
                    stats_accumulated=true
                end
                restore_step!()
                if in_interrupt[]
                    solve_ran && (tp_stats.rejected_steps+=1)
                    reason=:interrupt
                    rethrow()
                end
                # Only the solver's convergence failures warrant a smaller decrement.
                # Refinement overflow and invalid input must reach the caller.
                recoverable=_flame_recoverable_factorization_error(err) ||
                    (err isa ErrorException && err.msg in ("native counterflow continuation solver did not converge",
                        "native counterflow solver failed on $failed_grid_size points","counterflow refinement did not finish"))
                if !recoverable
                    solve_ran && (tp_stats.rejected_steps+=1)
                    reason=:error
                    rethrow()
                end
                tp_stats.rejected_steps+=1
                tp_stats.solver_failures+=1
                action,step,errors=_two_point_failure_action(strain,amax,strain_rate_tol,
                    !isnothing(schedule),step,errors,max_consecutive_errors)
                if action===:stop
                    reason=:strain_rate_tol
                    broke=true
                    break
                end
                if action===:rethrow
                    loglevel>0 && println("two-point scheduled step $i failed at target=$target K dT=$step K: ",sprint(showerror,err))
                    reason=:error
                    rethrow()
                end
                loglevel>0 && println("two-point step $i failed: ",sprint(showerror,err),"; retry dT=$step K")
                if action===:exhausted
                    reason=:max_consecutive_errors
                    broke=true
                    break
                end
            end
        end
        if !broke
            reason=!isnothing(schedule) && length(schedule)==max_steps ? :schedule_complete : :max_steps
        end
    finally
        tp_stats.termination_reason=reason
        lock(_TWO_POINT_STATS_LOCK) do
            _TWO_POINT_STATS[f]=tp_stats
        end
    end
    return points
end

function _two_point_max_strain_rate(f::CounterflowDiffusionFlame,u)
    n=f.gas.n_species; N=length(f.grid)
    velocity=Vector{Float64}(undef,N)
    @inbounds for j in 1:N
        sumY_over_MW=0.
        for k in 1:n
            sumY_over_MW+=u[k+1,j]/f.gas.MW[k]
        end
        velocity[j]=u[end,j]*R*(1000u[1,j])*sumY_over_MW/f.pressure
    end
    amax=0.
    @inbounds for j in 1:N
        if j==1
            rate=(velocity[2]-velocity[1])/(f.grid[2]-f.grid[1])
        elseif j==N
            rate=(velocity[N]-velocity[N-1])/(f.grid[N]-f.grid[N-1])
        else
            rate=(velocity[j+1]-velocity[j-1])/(f.grid[j+1]-f.grid[j-1])
        end
        amax=max(amax,abs(rate))
    end
    return amax
end

function _continuation_strain_rate(f,u)
    n=f.gas.n_species
    v=[u[end,j]*R*(1000u[1,j])*sum(u[k+1,j]/f.gas.MW[k] for k in 1:n)/f.pressure
        for j in axes(u,2)]
    return maximum(abs.(diff(v)./diff(f.grid)))
end

"""
    extinction_strain_rates(f)

Return the maximum absolute axial velocity gradient, its maxima on each side
of the thermal peak, the global strain rate, and the characteristic premixed
strain rate, all in s⁻¹. A twin flame reports the same maximum on both sides
and uses twice the inlet speed divided by the half-width for global strain.
On a converged twin, the inlet speed follows from the stored fuel mass flux.

The characteristic rate is absent (nothing) for diffusion flames and NaN for
premixed profiles without a resolvable upstream preheat interval.
"""
function extinction_strain_rates(f::Union{CounterflowDiffusionFlame,CounterflowPremixedFlame,CounterflowTwinPremixedFlame})
    z, u = f.grid, f.state
    n, N = f.gas.n_species, length(z)
    v = Vector{Float64}(undef, N)
    # Use the same accumulation and arithmetic as the existing diffusion maximum.
    for j in 1:N
        sumY_over_MW = 0.
        for k in 1:n
            sumY_over_MW += u[k+1,j]/f.gas.MW[k]
        end
        v[j] = u[end,j]*R*(1000u[1,j])*sumY_over_MW/f.pressure
    end
    rates = map(1:N) do j
        lo, hi = max(j-1,1), min(j+1,N)
        return (v[hi]-v[lo])/(z[hi]-z[lo])
    end
    peak = argmax(@view u[1,:])
    twin = f isa CounterflowTwinPremixedFlame
    max_axial_strain_rate = maximum(abs, rates)
    fuel_max_strain_rate = maximum(abs, @view rates[1:peak])
    oxidizer_max_strain_rate = twin ? fuel_max_strain_rate : maximum(abs, @view rates[peak:end])
    # Match the existing diffusion mean's velocity accumulation at the inlets.
    endpoint_velocity = velocity(f)
    global_strain_rate = (twin ? 2*abs(endpoint_velocity[1]) :
        abs(endpoint_velocity[1])+abs(endpoint_velocity[end]))/(z[end]-z[1])
    characteristic_strain_rate = if twin
        try
            twin_flame_diagnostics(f).characteristic_strain_rate
        catch err
            err isa ArgumentError ? NaN : rethrow()
        end
    elseif f isa CounterflowPremixedFlame
        preheat = peak > 1 ? argmin(@view v[1:peak-1]) : 1
        preheat > 1 && !extinct(f) ?
            maximum(abs, diff(v[1:preheat])./diff(z[1:preheat])) : NaN
    else
        nothing
    end
    return (;max_axial_strain_rate, fuel_max_strain_rate, oxidizer_max_strain_rate,
        global_strain_rate, characteristic_strain_rate)
end

function _continuation_parameter(f,name::Symbol,fluxbase=nothing)
    _has_one_point_control(f) && throw(ArgumentError("disable one-point control before pseudo-arclength continuation"))
    name in (:fuel_mass_flux,:oxidizer_mass_flux,:pressure,:inlet_flux_scale,:control_temperature) ||
        throw(ArgumentError("parameter must be :fuel_mass_flux, :oxidizer_mass_flux, :pressure, :inlet_flux_scale, or :control_temperature"))
    if name===:control_temperature
        f isa CounterflowDiffusionFlame && !isnothing(f.control_points) ||
            throw(ArgumentError(":control_temperature requires enabled diffusion two-point control"))
        return Float64((f.control_points[2]+f.control_points[4])/2)
    end
    isnothing(f.control_points) || throw(ArgumentError("disable two-point control before flux or pressure pseudo-arclength continuation"))
    if name===:inlet_flux_scale
        isnothing(fluxbase) && throw(ArgumentError("internal inlet flux baseline is missing"))
        scale=f.fuel_mass_flux/fluxbase[1]
        isapprox(f.oxidizer_mass_flux/fluxbase[2],scale;rtol=1e-10,atol=0) ||
            throw(ArgumentError("inlet mass fluxes do not share a common scale"))
        return Float64(scale)
    end
    Float64(getproperty(f,name))
end
function _continuation_set_parameter!(f,name::Symbol,value,fluxbase=nothing)
    isfinite(value) && value>0 || throw(ArgumentError("continuation parameter must remain positive and finite"))
    if name===:inlet_flux_scale
        isnothing(fluxbase) && throw(ArgumentError("internal inlet flux baseline is missing"))
        f.fuel_mass_flux=fluxbase[1]*value; f.oxidizer_mass_flux=fluxbase[2]*value
    elseif name===:control_temperature
        isnothing(f.control_points) && throw(ArgumentError("two-point control is not enabled"))
        isnothing(fluxbase) && throw(ArgumentError("control-temperature offsets are missing"))
        c=f.control_points
        f.control_points=(c[1],Float64(value)+fluxbase[1],c[3],Float64(value)+fluxbase[2])
    else
        setproperty!(f,name,Float64(value))
    end
    f.converged=false; value
end

Base.@kwdef mutable struct _ContinuationStats
    accepted_steps::Int = 0
    rejected_steps::Int = 0
    corrector_iters::Int = 0
    jacobian_evals::Int = 0
    linear_solves::Int = 0
    deflated_solves::Int = 0
    turning_points::Int = 0
    regrids::Int = 0
    regrid_failures::Int = 0
    termination_reason::Symbol = :not_run
end

const _CONTINUATION_STATS = WeakKeyDict{CounterflowDiffusionFlame,_ContinuationStats}()
const _CONTINUATION_STATS_LOCK = ReentrantLock()

"""Work performed by the most recent pseudo-arclength trace on this flame."""
function continuation_stats(f)
    s = lock(_CONTINUATION_STATS_LOCK) do
        get(_CONTINUATION_STATS, _continuation_base(f), _ContinuationStats())
    end
    return (; steps=s.accepted_steps+s.rejected_steps, s.accepted_steps, s.rejected_steps,
            s.corrector_iters, s.jacobian_evals, s.linear_solves, s.deflated_solves,
            s.turning_points, s.regrids, s.regrid_failures, s.termination_reason)
end

function _continuation_interpolate_state(z_old, u_old, z_new)
    u_new = similar(u_old, size(u_old, 1), length(z_new))
    for (j, z) in pairs(z_new)
        k = searchsortedfirst(z_old, z)
        if z == z_old[k]
            @views u_new[:, j] .= u_old[:, k]
        elseif z == (z_old[k-1] + z_old[k])/2
            # Use the same arithmetic as _refine_flame! for inserted midpoints.
            @views @. u_new[:, j] = (u_old[:, k-1] + u_old[:, k])/2
        else
            t = (z-z_old[k-1])/(z_old[k]-z_old[k-1])
            @views @. u_new[:, j] = (1-t)*u_old[:, k-1] + t*u_old[:, k]
        end
    end
    return u_new
end

function _continuation_workspace(u)
    z = Vector{Float64}(undef, length(u))
    return (; u=similar(u), trial=similar(u), pred=similar(u), cu=similar(u),
            r=similar(u), fp=similar(u), rhs=similar(z), z, dbe=_continuation_dbe_workspace(length(u)))
end

function _continuation_fp!(fp, r, f, w, u, p, parameter, fluxbase)
    h = sqrt(eps(Float64))*max(abs(p), 1.0)
    _continuation_set_parameter!(f, parameter, p+h, fluxbase)
    counterflow_residual!(fp, f, u, w)
    @. fp = (fp-r)/h
    _continuation_set_parameter!(f, parameter, p, fluxbase)
end

function _continuation_constraint(u, p, pred, ppred, cu, cp)
    g = cp*(p-ppred)
    @inbounds for i in eachindex(u, pred, cu)
        g += cu[i]*(u[i]-pred[i])
    end
    return g
end

function _continuation_deflated_step!(s, work, w, piv, bw, fvec, cp, g)
    s.deflated_solves += 1
    function solve!(trans,v)
        work.dbe.solves[] += 1
        _counterflow_backsolve!(w,piv,trans,v)
    end
    product!(y,v) = _counterflow_product!(y,w,'N',v)
    try
        return _bordered_dbe_kernel!(work.rhs, solve!, product!,
            fvec, vec(work.fp), vec(work.cu), cp, g, work.dbe)
    finally
        s.linear_solves += work.dbe.solves[]
    end
end

function _continuation_newton_step!(s, work, w, piv, shifted, bw, cp, g)
    (; r, fp, rhs, z, cu) = work
    if !shifted
        rhs .= .-vec(r)
        copyto!(z, vec(fp))
        _counterflow_backsolve!(w,piv,'N',rhs)
        _counterflow_backsolve!(w,piv,'N',z)
        s.linear_solves += 2
        cz = dot(vec(cu), z)
        denom = cp-cz
        zmax = norm(z, Inf)
        if isfinite(denom) && abs(denom) > 1e-10*max(abs(cp), abs(cz), 1.0) &&
                isfinite(zmax) && zmax <= 1e8*max(norm(fp, Inf), 1.0)
            dp = (-g-dot(vec(cu), rhs))/denom
            @. rhs -= z*dp
            isfinite(dp) && all(isfinite, rhs) && return dp
        end
    end
    # The right hand side must survive the solve for the refinement residual.
    fvec = vec(work.trial)
    fvec .= .-vec(r)
    return _continuation_deflated_step!(s, work, w, piv, bw, fvec, cp, -g)
end

mutable struct _ContinuationJacobian
    reference::Union{Nothing,Tuple{Matrix{Float64},Float64}}
    piv::Vector{LinearAlgebra.BlasInt}
    shifted::Bool
    valid::Bool
    age::Int
    scales_valid::Bool
end

function _continuation_factor_cache!(jac, w, bw, u, p, jacobian_age)
    factor = _continuation_factor!(w, bw, length(u))
    jac.valid = false
    jac.age = 0
    isnothing(factor) && return nothing
    jac.piv, jac.shifted = factor
    # A shifted inverse belongs to this DBE solve only, including at startup.
    jac.valid = jacobian_age > 0 && !jac.shifted
    jac.reference = jac.valid ? (copy(u), p) : nothing
    return factor
end

function _continuation_build!(jac, f, w, s, u, p, r, bw, analytic, jacobian_age)
    _counterflow_jacobian!(f, u, w, r; analytic)
    s.jacobian_evals += 1
    factor = _continuation_factor_cache!(jac, w, bw, u, p, jacobian_age)
    _counterflow_residual_scales!(w.scratch.residual_scales, _counterflow_raw(w), u, bw)
    jac.scales_valid = true
    return factor
end

_continuation_scaled_residual(r, scales) = maximum(i -> abs(r[i])/scales[i], eachindex(r))

function _continuation_weights!(weights, u, ss)
    for k in axes(u, 1)
        weights[k] = ss * max(0.05 * maximum(abs, @view(u[k,:])), 1e-7)
    end
    return weights
end

function _continuation_norm(du, dp, weights, qs)
    squared = 0.0
    @inbounds for j in axes(du,2), k in axes(du,1)
        squared += abs2(du[k,j] / weights[k])
    end
    return sqrt(squared / length(du) + (dp/qs)^2)
end

function _continuation_covector!(cu, tu, weights)
    n = length(tu)
    @. cu = (tu / weights^2) / n
    return cu
end

function _continuation_correct!(f, w, work, s, jac, u0, p0, tu, tp, parameter, weights, qscale, ds;
        tolerance, maxiters, analytic, fluxbase, jacobian_age, residual_norm)
    (; u, trial, pred, cu, r, fp, rhs) = work
    @. pred = u0 + ds*tu
    ppred = p0 + ds*tp
    isfinite(ppred) && ppred > 0 && all(isfinite, pred) && all(>(0), @view(pred[1,:])) || return nothing
    copyto!(u, pred)
    p = ppred
    _continuation_covector!(cu, tu, weights)
    cp = tp/qscale^2
    bw = 2size(u,1)-1
    scales = w.scratch.residual_scales
    gtol = tolerance*max(1.,ds)
    last_step_norm = Inf
    for it in 1:maxiters
        s.corrector_iters += 1
        refresh = !jac.valid || jac.age >= jacobian_age
        while true
            _continuation_set_parameter!(f, parameter, p, fluxbase)
            counterflow_residual!(r, f, u, w)
            rn = norm(r, Inf)
            g = _continuation_constraint(u, p, pred, ppred, cu, cp)
            residual_norm !== :scaled && rn <= tolerance && abs(g) <= gtol && return (u,p,rn,it)
            if refresh
                isnothing(_continuation_build!(jac, f, w, s, u, p, r, bw, analytic, jacobian_age)) && return nothing
            end
            scaled = residual_norm !== :inf && jac.scales_valid
            measure = scaled ? _continuation_scaled_residual(r, scales) : rn
            auto_small = residual_norm === :auto && scaled && measure <= min(tolerance,1e-11) && abs(g) <= gtol
            if (residual_norm === :scaled && scaled && measure <= tolerance && abs(g) <= gtol) ||
                    (auto_small && last_step_norm <= tolerance)
                return (u,p,rn,it)
            end
            _continuation_fp!(fp, r, f, w, u, p, parameter, fluxbase)
            dp = try
                _continuation_newton_step!(s, work, w, jac.piv, jac.shifted, bw, cp, g)
            catch err
                err isa SingularException || rethrow()
                NaN
            end
            du = reshape(rhs, size(u))
            step_norm = residual_norm === :auto ? _continuation_norm(du, dp, weights, qscale) : Inf
            auto_small && step_norm <= tolerance && return (u,p,rn,it)
            merit_prev = hypot(measure, g)
            accepted = false
            alpha = 1.0
            for _ in 1:8
                pn = p + alpha*dp
                @. trial = u + alpha*du
                if isfinite(pn) && pn > 0 && all(isfinite, trial) && all(>(0), @view(trial[1,:]))
                    _continuation_set_parameter!(f, parameter, pn, fluxbase)
                    counterflow_residual!(fp, f, trial, w)
                    gn = _continuation_constraint(trial, pn, pred, ppred, cu, cp)
                    trial_measure = scaled ? _continuation_scaled_residual(fp, scales) : norm(fp,Inf)
                    merit_new = hypot(trial_measure, gn)
                    if merit_new < merit_prev
                        copyto!(u, trial)
                        p = pn
                        last_step_norm = alpha*step_norm
                        if !refresh
                            jac.age += 1
                            merit_new > 0.5*merit_prev && (jac.valid = false)
                        end
                        accepted = true
                        break
                    end
                end
                alpha *= 0.5
            end
            accepted && break
            refresh && return nothing
            refresh = true  # Retry this iterate with a fresh factorization.
        end
    end
    return nothing
end

function _continuation_tangent!(f, w, work, s, u, p, parameter, weights, qscale;
        analytic, fluxbase, direction, jacobian_age=0, initial_factor=nothing,
        jac=_ContinuationJacobian(nothing, w.pivots, false, false, 0, false))
    try
        (; r, fp, z) = work
        bw = 2size(u,1)-1
        factor = isnothing(initial_factor) ?
            _continuation_build!(jac, f, w, s, u, p, r, bw, analytic, jacobian_age) : initial_factor
        isnothing(factor) && error("initial continuation tangent has a singular Jacobian even after shifting")
        piv, shifted = factor
        _continuation_fp!(fp, r, f, w, u, p, parameter, fluxbase)
        copyto!(z, vec(fp))
        _counterflow_backsolve!(w,piv,'N',z)
        s.linear_solves += 1
        tp = Float64(direction)
        if shifted || !all(isfinite,z) || norm(z,Inf) > 1e8*max(1.0,norm(fp,Inf))
            # At a fold dp may vanish. Orient the homogeneous tangent by a state
            # row instead of fixing dp, which would leave a singular bordered system.
            c = vec(work.cu)
            if all(isfinite,z) && norm(z) > 0
                c .= (-direction/norm(z)) .* z
            else
                fill!(c, inv(sqrt(length(c))))
            end
            fill!(r, 0)
            tp = _continuation_deflated_step!(s, work, w, piv, bw, vec(r), 0.0, 1.0)
            du = reshape(copy(work.rhs), size(u))
            if !iszero(tp) && sign(tp) != direction
                du .*= -1
                tp = -tp
            end
        else
            du = reshape(-direction .* z, size(u))
        end
        nt = _continuation_norm(du, tp, weights, qscale)
        du ./= nt
        return du, tp/nt
    finally
        # Continuation may have factored a diagonally shifted band.
        w.jac_valid=false
    end
end

_continuation_base(f) = f isa CounterflowDiffusionFlame ? f : f.flow
_continuation_kind(f::CounterflowDiffusionFlame) = "diffusion"
_continuation_kind(f::CounterflowPremixedFlame) = "opposed_premixed"
_continuation_kind(f::CounterflowTwinPremixedFlame) = "twin_premixed"
_continuation_bytes(s) = collect(codeunits(string(s)))
_continuation_text(a,k) = String(vec(UInt8.(a[k])))
function _continuation_mechanism_signature(f)
    g=f.gas
    bytes2hex(SHA.sha256(repr((g.species_names,g.MW,g.thermo,g.reaction,g.trans);context=:limit=>false)))
end
function _continuation_boundary_signature(f)
    b=_continuation_base(f)
    signature=repr((b.fuel_temperature,b.oxidizer_temperature,b.fuel_Y,b.oxidizer_Y,b.transport_model,
        b.soret_enabled,b.flux_gradient_basis,b.radiation_enabled,b.boundary_emissivities,b.fixed_temperature))
    # Preserve the exact v1 string for unscaled checkpoints.
    isnothing(b.transport_scales) && return signature
    return signature * ":" * bytes2hex(SHA.sha256(repr(b.transport_scales;context=:limit=>false)))
end

"""Save a continuation point, tangent, grid, and next arc step to an NPZ checkpoint."""
function save_continuation_checkpoint(path::AbstractString,f,point::CounterflowContinuationPoint;parameter,overwrite=false)
    ispath(path) && !overwrite && throw(ArgumentError("checkpoint exists; use overwrite=true"))
    param=Symbol(parameter); b=_continuation_base(f)
    param in (:fuel_mass_flux,:oxidizer_mass_flux,:pressure,:inlet_flux_scale) ||
        throw(ArgumentError("unsupported continuation checkpoint parameter"))
    !_has_control(b) || throw(ArgumentError("checkpoints with temperature control are unsupported"))
    grid = isempty(point.grid) ? copy(b.grid) : copy(point.grid)
    length(grid) == size(point.state, 2) || throw(DimensionMismatch("checkpoint grid/state length mismatch"))
    length(grid) >= 5 && all(isfinite, grid) && all(>(0), diff(grid)) || throw(ArgumentError("invalid checkpoint grid"))
    d=Dict{String,Any}(
        "format_utf8"=>_continuation_bytes("arrhenius-counterflow-continuation-v1"),
        "kind_utf8"=>_continuation_bytes(_continuation_kind(f)),
        "parameter_utf8"=>_continuation_bytes(param),
        "mechanism_signature_utf8"=>_continuation_bytes(_continuation_mechanism_signature(f)),
        "species_names_utf8"=>_continuation_bytes(join(f.gas.species_names,"\n")),
        "boundary_signature_utf8"=>_continuation_bytes(_continuation_boundary_signature(f)),
        "grid"=>grid,"state"=>copy(point.state),"tangent_state"=>copy(point.tangent_state),
        "parameter_value"=>[point.parameter],"tangent_parameter"=>[point.tangent_parameter],
        "arclength"=>[point.arclength],"next_step"=>[point.next_step],
        "minimum_step"=>[point.minimum_step],"maximum_step"=>[point.maximum_step],
        "parameter_scale"=>[point.parameter_scale],"state_scale"=>[point.state_scale],
        "pressure"=>[point.pressure],"fuel_mass_flux"=>[point.fuel_mass_flux],
        "oxidizer_mass_flux"=>[point.oxidizer_mass_flux],"inlet_flux_base"=>collect(point.inlet_flux_base))
    if !isnothing(point.linearization) && size(point.linearization[1]) == size(point.state)
        u, p, age = point.linearization
        d["chord_state"] = u
        d["chord_parameter"] = [p]
        d["chord_age"] = [age]
    end
    npzwrite(path,d); path
end

"""Restore a checkpoint after verifying flame kind, mechanism, and boundary conditions."""
function restore_continuation_checkpoint!(f,path::AbstractString)
    a=npzread(path); b=_continuation_base(f)
    _continuation_text(a,"format_utf8")=="arrhenius-counterflow-continuation-v1" || throw(ArgumentError("unknown continuation checkpoint format"))
    _continuation_text(a,"kind_utf8")==_continuation_kind(f) || throw(ArgumentError("continuation checkpoint flame kind mismatch"))
    _continuation_text(a,"mechanism_signature_utf8")==_continuation_mechanism_signature(f) || throw(ArgumentError("continuation checkpoint mechanism mismatch"))
    _continuation_text(a,"species_names_utf8")==join(f.gas.species_names,"\n") || throw(ArgumentError("continuation checkpoint species order mismatch"))
    _continuation_text(a,"boundary_signature_utf8")==_continuation_boundary_signature(f) || throw(ArgumentError("continuation checkpoint boundary mismatch"))
    !_has_control(b) || throw(ArgumentError("disable temperature control before checkpoint restart"))
    z=vec(Float64.(a["grid"])); u=Matrix{Float64}(a["state"]); tu=Matrix{Float64}(a["tangent_state"]); n=f.gas.n_species
    length(z)>=5 && all(isfinite,z) && all(>(0),diff(z)) || throw(ArgumentError("invalid checkpoint grid"))
    size(u)==(n+4,length(z)) && all(isfinite,u) || throw(DimensionMismatch("invalid checkpoint state"))
    size(tu)==size(u) && all(isfinite,tu) || throw(DimensionMismatch("invalid checkpoint tangent"))
    p=only(a["parameter_value"]); tp=only(a["tangent_parameter"]); arc=only(a["arclength"])
    step=only(a["next_step"]); mind=only(a["minimum_step"]); maxd=only(a["maximum_step"])
    qs=only(a["parameter_scale"]); ss=only(a["state_scale"])
    all(isfinite,(p,tp,arc,step,mind,maxd,qs,ss)) && p>0 && arc>=0 && 0<mind<=step<=maxd && qs>0 && ss>0 ||
        throw(ArgumentError("invalid checkpoint continuation scalars"))
    fb=Tuple(Float64.(a["inlet_flux_base"])); length(fb)==2 && all(x->isfinite(x)&&x>=0,fb) ||
        throw(ArgumentError("invalid inlet-flux baseline"))
    param=Symbol(_continuation_text(a,"parameter_utf8"))
    param in (:fuel_mass_flux,:oxidizer_mass_flux,:pressure,:inlet_flux_scale) || throw(ArgumentError("invalid checkpoint parameter"))
    param===:inlet_flux_scale && !all(>(0),fb) && throw(ArgumentError("positive inlet-flux baseline required for proportional scaling"))
    pressure=only(a["pressure"]); mf=only(a["fuel_mass_flux"]); mo=only(a["oxidizer_mass_flux"])
    (isfinite(pressure)&&pressure>0&&isfinite(mf)&&mf>0&&isfinite(mo)&&mo>=0) || throw(ArgumentError("invalid checkpoint flame parameters"))
    linearization = if haskey(a, "chord_state")
        ref = Matrix{Float64}(a["chord_state"])
        rp, age = only(a["chord_parameter"]), only(a["chord_age"])
        size(ref) == size(u) && all(isfinite,ref) && isfinite(rp) && rp > 0 && age isa Integer && age >= 0 ||
            throw(ArgumentError("invalid checkpoint Jacobian reference"))
        (ref, Float64(rp), Int(age))
    end
    b.grid=z; b.state=u; b.pressure=pressure; b.fuel_mass_flux=mf; b.oxidizer_mass_flux=mo; b.converged=true
    _invalidate_counterflow_jacobian!(b)
    return (parameter=param,parameter_value=Float64(p),tangent_state=tu,tangent_parameter=Float64(tp),
        arclength=Float64(arc),next_step=Float64(step),min_ds=Float64(mind),max_ds=Float64(maxd),
        parameter_scale=Float64(qs),state_scale=Float64(ss),inlet_flux_base=fb,linearization=linearization)
end

function _continuation_point(f,p,u,rn,arc,turn,tu,tp,step,mind,maxd,qs,ss,fb,jac)
    b=_continuation_base(f)
    strain=(f isa CounterflowDiffusionFlame && !isnothing(f.control_points)) ?
        _two_point_max_strain_rate(f,u) : _continuation_strain_rate(f,u)
    CounterflowContinuationPoint(Float64(p),maximum(temperature(f)),strain,copy(u),
        Float64(rn),Float64(arc),Bool(turn),copy(tu),Float64(tp),Float64(step),Float64(mind),Float64(maxd),Float64(qs),Float64(ss),
        b.pressure,b.fuel_mass_flux,b.oxidizer_mass_flux,fb,
        jac.valid && !isnothing(jac.reference) && size(jac.reference[1]) == size(u) ?
            (jac.reference..., jac.age) : nothing, copy(b.grid))
end

function _continuation_project!(f, old_workspace, stats, p, tu, tp, parameter, qs, ss;
        tolerance, maxiters, analytic, fluxbase, jacobian_age, residual_norm, direction, parameter_scale)
    u = copy(f.state)
    weights = _continuation_weights!(Vector{Float64}(undef, size(u,1)), u, ss)
    nt = _continuation_norm(tu, tp, weights, qs)
    tu ./= nt
    tp /= nt
    # A pass can insert and prune the same number of nodes. The banded path
    # preserves the old factors. The compact path recycles its large blocks.
    if old_workspace.blocks isa _CounterflowBlocks
        a = _resize_blocks!(old_workspace.blocks,length(f.grid))
        w = _counterflow_workspace_with_blocks(_continuation_base(f),a)
    else
        w = _counterflow_workspace(f)
        w === old_workspace && (w = CounterflowWorkspace(f))
    end
    work = _continuation_workspace(u)
    jac = _ContinuationJacobian(nothing, w.pivots, false, false, 0, false)
    corrected = _continuation_correct!(f, w, work, stats, jac, u, p, tu, tp,
        parameter, weights, qs, 0.0; tolerance, maxiters, analytic, fluxbase, jacobian_age, residual_norm)
    isnothing(corrected) && return nothing
    u, p, rn, _ = corrected
    _continuation_set_parameter!(f, parameter, p, fluxbase)
    _continuation_base(f).state = copy(u)
    counterflow_residual!(work.r, f, u, w)
    initial_factor = _continuation_build!(jac, f, w, stats, u, p, work.r, 2size(u,1)-1, analytic, jacobian_age)
    isnothing(initial_factor) && return nothing
    scaled_limit = residual_norm === :scaled ? tolerance : min(tolerance, 1e-11)
    certified = (residual_norm !== :scaled && rn <= tolerance) ||
        (residual_norm !== :inf && _continuation_scaled_residual(work.r, w.scratch.residual_scales) <= scaled_limit)
    certified || return nothing

    _continuation_weights!(weights, u, ss)
    isnothing(parameter_scale) && (qs = max(abs(p), 1.))
    tu_new, tp_new = _continuation_tangent!(f, w, work, stats, u, p, parameter, weights, qs;
        analytic, fluxbase, direction, jacobian_age, initial_factor, jac)
    nt = _continuation_norm(tu, tp, weights, qs)
    tu ./= nt
    tp /= nt
    _continuation_covector!(work.cu, tu, weights)
    orient = dot(tu_new, work.cu) + tp_new*tp/qs^2
    threshold = eps() * max(1., abs(orient))
    flip = orient < -threshold
    if abs(orient) <= threshold
        raw = dot(tu_new, tu)
        flip = raw < 0 || (iszero(raw) && !iszero(tp) && sign(tp_new) != sign(tp))
    end
    if flip
        tu_new .*= -1
        tp_new = -tp_new
    end
    return copy(u), p, rn, tu_new, tp_new, w, work, jac, weights, qs
end

function _continuation_regrid!(f, stats, point, parameter, ss, regrid_passes, criteria;
        fluxbase, options...)
    b = _continuation_base(f)
    regridded = false
    for _ in 1:regrid_passes
        u, p, _, tu, tp, w, _, old_jac, _, qs = point
        saved_grid, saved_state, saved_anchor = copy(b.grid), copy(u), b.anchor
        mf, mo, ctrl = b.fuel_mass_flux, b.oxidizer_mass_flux, b.control_points
        _refine_flame!(b; criteria...) || break
        interpolated = _continuation_interpolate_state(saved_grid, tu, b.grid)
        projected = _continuation_project!(f, w, stats, p, interpolated, tp, parameter, qs, ss;
            fluxbase, options...)
        if isnothing(projected)
            b.grid, b.anchor, b.state = saved_grid, saved_anchor, saved_state
            b.fuel_mass_flux, b.oxidizer_mass_flux, b.control_points = mf, mo, ctrl
            _invalidate_counterflow_jacobian!(b)
            _continuation_set_parameter!(f, parameter, p, fluxbase)
            if w.blocks isa _CounterflowBlocks
                # The trial mesh reused the old blocks. Rebuild its factors on
                # the restored mesh before another inverse solve is attempted.
                _resize_blocks!(w.blocks,length(saved_grid))
                old_jac.valid = false
                old_jac.scales_valid = false
                old_jac.reference = nothing
            end
            stats.regrid_failures += 1
            return point, regridded, true
        end
        point = projected
        stats.regrids += 1
        regridded = true
    end
    return point, regridded, false
end

function _continuation_stop(point, min_temperature, parameter_bounds)
    if !isnothing(min_temperature) && point.max_temperature < min_temperature
        return :min_temperature
    elseif !isnothing(parameter_bounds) && !(parameter_bounds[1] <= point.parameter <= parameter_bounds[2])
        return :parameter_bounds
    end
    return :steps
end

_continuation_target_iters(target_corrector_iters, jacobian_age) =
    isnothing(target_corrector_iters) ? (jacobian_age == 0 ? 5 : 8) : target_corrector_iters

_continuation_step_size(step, mind, maxd, target, nit) =
    clamp(step * clamp(sqrt(target / nit), 0.7, 1.25), mind, maxd)

"""
    pseudo_arclength!(f; parameter, steps=40, ds=0.05, tolerance=1e-8, residual_norm=:auto, ...)

Trace or restart a counterflow branch with a bordered Newton corrector.
Pass `linear_solver=:block_tridiagonal` for compact storage on large mechanisms.
The default is `:banded`.
The grid stays fixed by default. With `refine_grid=true`, check the grid every
`regrid_interval=1` accepted steps and make up to `regrid_passes=1` passes
(range 1–4). Each changed grid gets a zero-arclength bordered correction.
The state contribution to arclength is a weighted RMS over all grid unknowns.
Component weights and the default parameter scale follow each accepted state.
Supply `parameter_scale` to fix the parameter scale throughout a call.

On a fresh trace `ds` defaults to `0.05`, with `min_ds=ds/16` and
`max_ds=10ds`. Restart uses the saved next step and bounds unless overridden.
The step controller targets eight corrector iterations with the default
`jacobian_age=5`, or five with full Newton (`jacobian_age=0`). Pass
`target_corrector_iters` to set the target explicitly.

`:auto` accepts the raw infinity norm or a small row-scaled residual with a small
Newton correction. `:inf` requires the raw norm, and `:scaled` requires the
row-scaled norm in the corrector. All modes also enforce the hyperplane constraint.
Each point reports the raw infinity norm. Set `jacobian_age=0` for full Newton.
"""
function pseudo_arclength!(f;parameter=nothing,restart=nothing,steps=40,ds=nothing,min_ds=nothing,max_ds=nothing,
        tolerance=1e-8,residual_norm::Symbol=:auto,max_corrector_iters=18,parameter_scale=nothing,state_scale=nothing,analytic=true,direction=1,
        jacobian_age::Int=5, target_corrector_iters::Union{Nothing,Int}=nothing, stop_after_turning_points::Union{Nothing,Int}=nothing,
        steps_after_turning_point::Int=0, min_temperature::Union{Nothing,Real}=nothing,
        parameter_bounds::Union{Nothing,Tuple{Real,Real}}=nothing,
        refine_grid::Bool=false, ratio=4., slope=.1, curve=.2, prune=.05, max_points=1200,
        regrid_interval::Int=1, regrid_passes::Int=1,linear_solver::Symbol=:banded)
    _check_counterflow_linear_solver(linear_solver)
    (f isa CounterflowDiffusionFlame || f isa CounterflowPremixedFlame || f isa CounterflowTwinPremixedFlame) ||
        throw(ArgumentError("pseudo-arclength is implemented for diffusion, opposed premixed, and twin premixed flames"))
    _has_one_point_control(f) && throw(ArgumentError("disable one-point control before pseudo-arclength continuation"))
    residual_norm in (:auto, :scaled, :inf) || throw(ArgumentError("residual_norm must be :auto, :scaled, or :inf"))
    jacobian_age >= 0 || throw(ArgumentError("jacobian_age must be nonnegative"))
    target_iters = _continuation_target_iters(target_corrector_iters, jacobian_age)
    target_iters >= 1 || throw(ArgumentError("target_corrector_iters must be positive"))
    regrid_interval >= 1 || throw(ArgumentError("regrid_interval must be positive"))
    1 <= regrid_passes <= 4 || throw(ArgumentError("regrid_passes must be in 1:4"))
    if refine_grid
        _check_counterflow_refine_criteria(ratio, slope, curve, prune)
        max_points >= 5 || throw(ArgumentError("max_points must be at least 5"))
    end
    max_corrector_iters >= 1 || throw(ArgumentError("max_corrector_iters must be positive"))
    isnothing(stop_after_turning_points) || stop_after_turning_points >= 1 ||
        throw(ArgumentError("stop_after_turning_points must be positive"))
    steps_after_turning_point >= 0 || throw(ArgumentError("steps_after_turning_point must be nonnegative"))
    isnothing(parameter_bounds) || parameter_bounds[1] < parameter_bounds[2] ||
        throw(ArgumentError("parameter_bounds must be ordered (pmin, pmax)"))
    isnothing(min_temperature) || isfinite(min_temperature) || throw(ArgumentError("min_temperature must be finite"))
    direction in (-1,1) || throw(ArgumentError("direction must be -1 or 1"))
    steps>=1 || throw(ArgumentError("steps must be positive"))
    tolerance>0 && isfinite(tolerance) || throw(ArgumentError("positive finite tolerance required"))
    b=_continuation_base(f); saved=isnothing(restart) ? nothing : restore_continuation_checkpoint!(f,restart)
    parameter=isnothing(parameter) ? (isnothing(saved) ? :fuel_mass_flux : saved.parameter) : Symbol(parameter)
    isnothing(saved) || parameter===saved.parameter || throw(ArgumentError("restart parameter differs from checkpoint"))
    fb=isnothing(saved) ? (b.fuel_mass_flux,b.oxidizer_mass_flux) : saved.inlet_flux_base
    f.converged || throw(ArgumentError("initial flame must be converged"))
    p0=isnothing(saved) ? _continuation_parameter(f,parameter,parameter===:inlet_flux_scale ? fb : nothing) : saved.parameter_value
    controlbase=parameter===:control_temperature && isnothing(saved) ?
        (f.control_points[2]-p0,f.control_points[4]-p0) : nothing
    baseparam=parameter===:inlet_flux_scale ? fb : controlbase
    u0=copy(f.state)
    z0 = copy(b.grid)
    anchor0 = b.anchor
    qs=isnothing(parameter_scale) ? (isnothing(saved) ? max(abs(p0),1.) : saved.parameter_scale) : Float64(parameter_scale)
    ss=isnothing(state_scale) ? (isnothing(saved) ? 1. : saved.state_scale) : Float64(state_scale)
    isfinite(qs) && qs>0 || throw(ArgumentError("parameter_scale must be positive and finite"))
    isfinite(ss) && ss>0 || throw(ArgumentError("state_scale must be positive and finite"))
    step=Float64(isnothing(ds) ? (isnothing(saved) ? .05 : saved.next_step) : ds)
    mind=Float64(isnothing(min_ds) ? (isnothing(saved) ? step/16 : saved.min_ds) : min_ds)
    maxd=Float64(isnothing(max_ds) ? (isnothing(saved) ? 10step : saved.max_ds) : max_ds)
    isfinite(step) && 0<mind<=step<=maxd || throw(ArgumentError("require 0<min_ds<=ds<=max_ds"))
    weights = _continuation_weights!(Vector{Float64}(undef, size(u0,1)), u0, ss)
    linear_solver === :block_tridiagonal && _release_counterflow_workspace!(b)
    w = linear_solver === :banded ? _counterflow_workspace(f) : CounterflowWorkspace(b;linear_solver)
    work = _continuation_workspace(u0)
    jac = _ContinuationJacobian(nothing, w.pivots, false, false, 0, false)
    stats = _ContinuationStats(termination_reason=:error)
    pts = CounterflowContinuationPoint[]
    try
        _continuation_set_parameter!(f, parameter, p0, baseparam)
        counterflow_residual!(work.r, f, u0, w)
        rn0 = norm(work.r, Inf)
        initial_factor = nothing
        if !(rn0 <= tolerance)
            residual_norm === :inf && throw(ArgumentError("initial/restart residual $rn0 exceeds tolerance $tolerance"))
            initial_factor = _continuation_build!(jac, f, w, stats, u0, p0, work.r, 2size(u0,1)-1, analytic, jacobian_age)
            scaled_rn0 = _continuation_scaled_residual(work.r, w.scratch.residual_scales)
            startup_tol = residual_norm === :scaled ? tolerance : min(tolerance,1e-10)
            scaled_rn0 <= startup_tol || throw(ArgumentError("initial/restart scaled residual $scaled_rn0 exceeds $startup_tol (raw residual $rn0)"))
            isnothing(initial_factor) && isnothing(saved) && error("initial continuation tangent has a singular Jacobian even after shifting")
        end
        if isnothing(saved)
            tu,tp=_continuation_tangent!(f,w,work,stats,u0,p0,parameter,weights,qs;analytic,fluxbase=baseparam,direction,jacobian_age,initial_factor,jac)
            arc=0.
        else
            tu,tp,arc=saved.tangent_state,saved.tangent_parameter,saved.arclength
            if !isnothing(saved.linearization)
                ref, rp, age = saved.linearization
                if age < jacobian_age
                    _continuation_set_parameter!(f, parameter, rp, baseparam)
                    counterflow_residual!(work.r, f, ref, w)
                    bw = 2size(ref,1)-1
                    _continuation_build!(jac, f, w, stats, ref, rp, work.r, bw, analytic, jacobian_age)
                    jac.age = age
                    _continuation_set_parameter!(f, parameter, p0, baseparam)
                end
            end
            # Normalize old v1 tangents and explicit scale overrides in the current metric.
            nt = _continuation_norm(tu, tp, weights, qs)
            isfinite(nt) && nt > 0 || throw(ArgumentError("degenerate checkpoint tangent"))
            if !isapprox(nt, 1.; rtol=8eps())
                tu ./= nt
                tp /= nt
            end
        end
        lastsign = sign(tp)
        since_turn = 0
        consecutive_regrid_failures = 0
        regrid_disabled = false
        push!(pts,_continuation_point(f,p0,u0,rn0,arc,false,tu,tp,step,mind,maxd,qs,ss,fb,jac))
        reason = _continuation_stop(pts[end], min_temperature, parameter_bounds)
        while reason === :steps && stats.accepted_steps < steps
            builds_before = stats.jacobian_evals
            corrected = _continuation_correct!(f,w,work,stats,jac,u0,p0,tu,tp,parameter,weights,qs,step;
                tolerance,maxiters=max_corrector_iters,analytic,fluxbase=baseparam,jacobian_age,residual_norm)
            if isnothing(corrected)
                jac.valid = false
                jac.age = 0
                stats.rejected_steps += 1
                if step == mind
                    stats.termination_reason = :min_ds
                    error("pseudo-arclength corrector failed at min_ds=$mind")
                end
                step = max(mind,step/2)
                continue
            end
            u1,p1,rn,nit=corrected
            # A predictor accepted without an update has still advanced the chord by one step.
            nit == 1 && jac.valid && stats.jacobian_evals == builds_before && (jac.age += 1)
            dp = p1-p0
            turn = !iszero(dp) && !iszero(lastsign) && sign(dp) != lastsign
            iszero(dp) || (lastsign = sign(dp))
            du = work.trial
            @. du = u1-u0
            orient = dot(du, work.cu) + dp*tp/qs^2
            orient < 0 && (du .*= -1; dp *= -1)
            _continuation_weights!(weights, u1, ss)
            isnothing(parameter_scale) && (qs = max(abs(p1), 1.))
            nt = _continuation_norm(du, dp, weights, qs)
            isfinite(nt) && nt > 0 || error("degenerate pseudo-arclength secant")
            tu = du ./ nt
            tp = dp/nt
            arc += step
            step = _continuation_step_size(step, mind, maxd, target_iters, nit)
            _continuation_set_parameter!(f,parameter,p1,baseparam)
            b.state = copy(u1)
            next_accepted = stats.accepted_steps + 1
            if refine_grid && !regrid_disabled && next_accepted % regrid_interval == 0
                point = (u1, p1, rn, tu, tp, w, work, jac, weights, qs)
                point, regridded, failed = _continuation_regrid!(f, stats, point, parameter, ss,
                    regrid_passes, (; ratio, slope, curve, prune, max_points);
                    tolerance, maxiters=max_corrector_iters, analytic, fluxbase=baseparam,
                    jacobian_age, residual_norm, direction, parameter_scale)
                u1, p1, rn, tu, tp, w, work, jac, weights, qs = point
                regridded && (consecutive_regrid_failures = 0)
                if failed
                    consecutive_regrid_failures += 1
                    regrid_disabled = consecutive_regrid_failures >= max(3, regrid_interval)
                end
                _continuation_set_parameter!(f, parameter, p1, baseparam)
                b.state = copy(u1)
            end
            push!(pts,_continuation_point(f,p1,u1,rn,arc,turn,tu,tp,step,mind,maxd,qs,ss,fb,jac))
            stats.accepted_steps += 1
            stats.turning_points += turn
            since_turn = turn ? 0 : since_turn+1
            u0 = copy(u1)
            z0 = copy(b.grid)
            anchor0 = b.anchor
            p0 = p1
            reason = _continuation_stop(pts[end], min_temperature, parameter_bounds)
            if reason === :steps && !isnothing(stop_after_turning_points) &&
                    stats.turning_points >= stop_after_turning_points && since_turn >= steps_after_turning_point
                reason = :turning_points
            end
        end
        stats.termination_reason = reason
    finally
        b.grid = z0
        b.anchor = anchor0
        b.state = copy(u0)
        _invalidate_counterflow_jacobian!(b)
        w.jac_valid = false
        if isfinite(p0) && p0 > 0
            _continuation_set_parameter!(f, parameter, p0, baseparam)
        end
        b.converged = true
        lock(_CONTINUATION_STATS_LOCK) do
            _CONTINUATION_STATS[b] = stats
        end
    end
    return pts
end
"""
    scale_counterflow_flame!(flame; strain_factor=1.0, pressure_factor=1.0)

Scale an uncontrolled diffusion flame as an initial guess for the next solve.
The Fiala–Sattelmayer similarity rules preserve temperature and composition
while changing the domain width, both inlet mass fluxes, spread rate, pressure
curvature and axial mass flux. The pressure scaling assumes strain ∝ pressure³ᐟ².
See [Fiala and Sattelmayer (2014)](https://doi.org/10.1155/2014/484372).
"""
function scale_counterflow_flame!(f::CounterflowDiffusionFlame; strain_factor=1.0,
        pressure_factor=1.0)
    s, r = Float64(strain_factor), Float64(pressure_factor)
    all(x -> isfinite(x) && x > 0, (s, r)) ||
        throw(ArgumentError("strain and pressure factors must be positive and finite"))
    !_has_control(f) && size(f.state, 1) == f.gas.n_species + 4 ||
        throw(ArgumentError("similarity scaling requires an uncontrolled diffusion flame"))
    _invalidate_counterflow_jacobian!(f)
    flux_factor = sqrt(s) * r^(5/4)
    f.grid .*= s^(-1/2) * r^(-5/4)
    f.pressure *= r
    f.fuel_mass_flux *= flux_factor
    f.oxidizer_mass_flux *= flux_factor
    @views f.state[end, :] .*= flux_factor
    @views f.state[end-2, :] .*= s * r^(3/2)
    @views f.state[end-1, :] .*= s^2 * r^4
    f.converged = false
    return f
end

const _OnePointFlame = Union{CounterflowDiffusionFlame,CounterflowPremixedFlame,CounterflowTwinPremixedFlame}

"""
An accepted one-point continuation solution. Each point owns its grid and state,
using about `8 * length(grid) * (size(state, 1) + 1)` bytes for those arrays.
On a 1,200-node GRI-Mech 3.0 grid, 100 points with coupled inlet fluxes use about
54 MiB for these arrays.
"""
struct OnePointControlPoint
    step::Int
    control_z::Float64
    control_temperature::Float64
    max_temperature::Float64
    fuel_mass_flux::Float64
    oxidizer_mass_flux::Float64
    max_strain_rate::Float64
    fuel_max_strain_rate::Float64
    oxidizer_max_strain_rate::Float64
    global_strain_rate::Float64
    characteristic_strain_rate::Union{Nothing,Float64}
    grid::Vector{Float64}
    state::Matrix{Float64}
end

Base.@kwdef mutable struct _OnePointStats
    accepted_steps::Int = 0
    rejected_steps::Int = 0
    solver_failures::Int = 0
    grid_changes::Int = 0
    initial_fuel_flux_change::Union{Nothing,Float64} = nothing
    work::CounterflowStats = CounterflowStats()
    termination_reason::Symbol = :not_run
end

const _ONE_POINT_STATS = WeakKeyDict{CounterflowDiffusionFlame,_OnePointStats}()
const _ONE_POINT_STATS_LOCK = ReentrantLock()
const _ONE_POINT_COUNTERS = (:newton_calls,:newton_iterations,:jacobians,:fd_jacobians,
    :chem_jac_failures,:residual_evals,:time_steps,:time_step_failures,:steady_failures,
    :regrids,:recoveries)

"""
    one_point_stats(f)

Return the most recent one-point trace's accepted and rejected solve counts,
cumulative solver counters and grids, first fuel mass flux change, and
termination reason. As with two_point_stats, invalid arguments checked before
stepping preserve the previous trace. A solve that throws after resetting its
per-solve counters contributes the work recorded up to that error. Use
solver_stats(f) for the most recent individual solve.
"""
function one_point_stats(f::_OnePointFlame)
    s = lock(_ONE_POINT_STATS_LOCK) do
        get(_ONE_POINT_STATS,_continuation_base(f),_OnePointStats())
    end
    work = (; (k=>getfield(s.work,k) for k in _ONE_POINT_COUNTERS)...)
    return (;steps=s.accepted_steps+s.rejected_steps,s.accepted_steps,s.rejected_steps,
        s.solver_failures,s.grid_changes,s.initial_fuel_flux_change,work...,
        grids=copy(s.work.grids),s.termination_reason)
end

function _accumulate_one_point_solver_stats!(total, current)
    for k in _ONE_POINT_COUNTERS
        setfield!(total,k,getfield(total,k)+getfield(current,k))
    end
    append!(total.grids,current.grids)
    return nothing
end

function _converged_control_seed(f)
    f.converged && return true
    _has_control(f) && return false
    # Certify a state whose control was already disabled without stepping off
    # the middle branch by calling the uncontrolled solver.
    return norm(counterflow_residual!(similar(f.state),f),Inf) < 1e-8
end

function _restore_control!(f, saved)
    f.grid, f.state, f.anchor = saved.grid, saved.state, saved.anchor
    f.control_points, f.one_point_control = saved.two, saved.one
    f.fuel_mass_flux, f.oxidizer_mass_flux = saved.mf, saved.mo
    f.converged = saved.converged
    _invalidate_counterflow_jacobian!(_continuation_base(f))
    return nothing
end

function _is_recoverable_one_point_error(err)
    _flame_recoverable_factorization_error(err) && return true
    err isa ErrorException || return false
    return err.msg in ("native counterflow continuation solver did not converge",
        "counterflow refinement did not finish","premixed counterflow solver did not converge",
        "premixed counterflow refinement did not finish","native premixed counterflow solver failed",
        "counterflow flame extinguished during refinement") ||
        occursin(r"^(?:native counterflow solver|(?:native )?premixed counterflow(?: solver)?) failed on \d+ points$",err.msg)
end

# The premixed solver handles factorization errors internally. Preserve the
# caller's interrupt even if it throws an exception of the same type.
struct _OnePointInterrupt{E} <: Exception
    error::E
end

"""
    one_point_control!(f; mode, side, direction=-1, control_fraction, control_temperature, flux_ratio, ...)

Continue a converged diffusion, opposed premixed, or twin flame by changing one
temperature constraint. Direction -1 lowers the temperature and +1 raises it.
The positive initial decrement and schedule entries are step magnitudes in
kelvin. With active two-point control, the first step uses the relative
temperature of the selected active node by default and releases the second
constraint without an uncontrolled solve.

An explicit control_temperature selects the initial crossing, or the initial
plane temperature for a twin with side=:symmetry. Other crossing targets use
control_fraction, measured from the selected inlet to the current peak. The
default away from an active control is 0.95. Set flux_ratio with mode=:fixed_ratio
to prescribe the oxidizer-to-fuel flux ratio. The keyword ratio controls grid
refinement. Solves that fail to converge can retry with a smaller decrement.
Grid limits, invalid arguments and interrupt exceptions propagate after rollback.
"""
function one_point_control!(f::_OnePointFlame; mode=nothing, side=nothing, direction= -1,
        control_fraction=nothing, control_temperature=nothing, flux_ratio=nothing,
        max_steps::Int=100, initial_temperature_decrement=5., max_temperature_decrement=20.,
        target_delta_Tmax=10., strain_rate_tol=.1, temperature_decrement_schedule=nothing,
        refine_grid::Bool=false, ratio=4., slope=.1, curve=.2, prune=.05, max_points=1200,
        max_consecutive_errors::Int=3, max_time_steps=100, initial_time_step=1e-5,
        interrupt=nothing, loglevel=0, newton_options=nothing, cantera_compatible::Bool=false)
    direction in (-1,1) || throw(ArgumentError("direction must be -1 or +1"))
    twin = f isa CounterflowTwinPremixedFlame
    active = f.one_point_control
    isnothing(mode) && (mode = !isnothing(active) ? active.mode : twin ? :fixed_oxidizer : :equal_momentum)
    mode in (:fixed_fuel,:fixed_oxidizer,_coupled_flux_modes...) ||
        throw(ArgumentError("unknown one-point control mode $mode"))
    twin && mode !== :fixed_oxidizer && throw(ArgumentError("twin flames require :fixed_oxidizer control"))
    isnothing(side) && (side = !isnothing(active) ? active.side : mode === :fixed_fuel ? :oxidizer : :fuel)
    side in (twin ? (:fuel,:symmetry) : (:fuel,:oxidizer)) ||
        throw(ArgumentError("invalid one-point control side $side for $(typeof(f))"))
    isempty(f.fixed_temperature) || throw(ArgumentError("one-point control conflicts with fixed_temperature"))
    max_steps >= 1 && max_consecutive_errors >= 1 ||
        throw(ArgumentError("max_steps and max_consecutive_errors must be positive"))
    all(x->isfinite(x) && x>0,(initial_temperature_decrement,max_temperature_decrement,
        target_delta_Tmax,strain_rate_tol,initial_time_step)) && max_time_steps >= 0 ||
        throw(ArgumentError("invalid one-point continuation schedule or time-step controls"))
    _check_counterflow_refine_criteria(ratio,slope,curve,prune)
    max_points >= 5 || throw(ArgumentError("max_points must be at least 5"))
    schedule = isnothing(temperature_decrement_schedule) ? nothing : Float64.(temperature_decrement_schedule)
    isnothing(schedule) || all(x->isfinite(x) && x>0,schedule) ||
        throw(ArgumentError("temperature_decrement_schedule must contain positive finite values"))
    inlet = side === :oxidizer ? f.oxidizer_temperature : f.fuel_temperature
    isnothing(control_temperature) || (control_temperature isa Real &&
        200 <= control_temperature <= 6000 && control_temperature > inlet) ||
        throw(ArgumentError("control_temperature must exceed the selected inlet and lie in 200–6000 K"))
    if mode === :fixed_ratio && isnothing(flux_ratio)
        flux_ratio = !isnothing(active) && active.mode === mode ? active.ratio :
            f.oxidizer_mass_flux/f.fuel_mass_flux
    end
    isnothing(flux_ratio) || (mode === :fixed_ratio && flux_ratio isa Real &&
        isfinite(Float64(flux_ratio)) && Float64(flux_ratio)>0) ||
        throw(ArgumentError("flux_ratio must be positive, finite and used with :fixed_ratio"))
    if !isnothing(active)
        _validate_one_point_grid(f)
    end
    _converged_control_seed(f) || throw(ArgumentError("one-point continuation requires a converged initial flame"))

    b = _continuation_base(f)
    Tmax_old = maximum(temperature(f))
    crossing = control_temperature
    fraction = isnothing(control_fraction) ? .95 : control_fraction
    if side !== :symmetry && isnothing(crossing) && isnothing(control_fraction)
        two = f.control_points
        node = !isnothing(two) ? (side === :fuel ? two[1] : two[3]) :
            !isnothing(active) && active.side === side ? active.z : nothing
        if !isnothing(node)
            jc = findfirst(==(node),f.grid)
            isnothing(jc) && throw(ArgumentError("the previous control coordinate must lie on the grid"))
            node_T = 1000*f.state[1,jc]
            relative_T = (node_T-inlet)/(Tmax_old-inlet)
            fraction = clamp(relative_T,.05,.99)
            relative_T == fraction && (crossing = node_T)
        end
    end
    fraction isa Real && isfinite(fraction) && 0 < fraction < 1 ||
        throw(ArgumentError("control_fraction must lie in (0, 1)"))
    in_interrupt = Ref(false)
    function checked_interrupt(count)
        in_interrupt[] = true
        try
            interrupt(count)
        catch err
            throw(_OnePointInterrupt(err))
        end
        in_interrupt[] = false
        return nothing
    end
    solver_interrupt = isnothing(interrupt) ? nothing : checked_interrupt
    points, stats = OnePointControlPoint[], _OnePointStats()
    step = min(Float64(initial_temperature_decrement),Float64(max_temperature_decrement))
    strain = amax = extinction_strain_rates(f).max_axial_strain_rate
    errors = 0
    reason = :error
    try
        for i in 1:max_steps
            if !isnothing(schedule)
                if i > length(schedule)
                    reason = :schedule_complete
                    return points
                end
                step = schedule[i]
            end
            target = isempty(points) ? crossing : nothing
            if side !== :symmetry && isnothing(target)
                target = inlet+fraction*(Tmax_old-inlet)
            end
            saved = (;grid=copy(f.grid),state=copy(f.state),f.anchor,two=f.control_points,
                one=f.one_point_control,mf=f.fuel_mass_flux,mo=f.oxidizer_mass_flux,f.converged)
            generation = _counterflow_solve_generation(b)
            accumulated = false
            try
                _has_two_point_control(f) && disable_two_point_control!(f)
                set_one_point_control!(f;temperature=target,mode,side,flux_ratio,decrement=-direction*step)
                solve!(f;auto=false,refine_grid,ratio,slope,curve,prune,max_points,max_time_steps,
                    initial_time_step,interrupt=solver_interrupt,loglevel,newton_options,cantera_compatible)
                _accumulate_one_point_solver_stats!(stats.work,solver_stats(f))
                accumulated = true
                one = f.one_point_control
                rates = extinction_strain_rates(f)
                Tmax = maximum(temperature(f))
                push!(points,OnePointControlPoint(i,one.z,one.T,Tmax,f.fuel_mass_flux,f.oxidizer_mass_flux,
                    rates.max_axial_strain_rate,rates.fuel_max_strain_rate,rates.oxidizer_max_strain_rate,
                    rates.global_strain_rate,rates.characteristic_strain_rate,copy(f.grid),copy(f.state)))
                if stats.accepted_steps == 0
                    stats.initial_fuel_flux_change = f.fuel_mass_flux-saved.mf
                    side === :symmetry && loglevel>0 &&
                        println("one-point symmetry first-step Δmdot=",stats.initial_fuel_flux_change," kg/(m² s)")
                end
                stats.accepted_steps += 1
                stats.grid_changes += f.grid != saved.grid
                errors = 0
                strain = rates.max_axial_strain_rate
                amax = max(amax,strain)
                isnothing(schedule) && (step = _two_point_next_decrement(step,abs(Tmax-Tmax_old),
                    target_delta_Tmax,max_temperature_decrement))
                Tmax_old = Tmax
                loglevel>0 && println("one-point step $i: Tcontrol=$(one.T) K Tmax=$Tmax K strain=$strain 1/s")
            catch err
                ran = _counterflow_solve_generation(b) != generation
                ran && !accumulated && _accumulate_one_point_solver_stats!(stats.work,solver_stats(f))
                ran && (stats.rejected_steps += 1)
                _restore_control!(f,saved)
                if in_interrupt[] || err isa InterruptException
                    reason = :interrupt
                    if err isa _OnePointInterrupt
                        throw(err.error)
                    end
                    rethrow()
                end
                _is_recoverable_one_point_error(err) || rethrow()
                stats.solver_failures += 1
                action, step, errors = _two_point_failure_action(strain,amax,strain_rate_tol,
                    !isnothing(schedule),step,errors,max_consecutive_errors)
                action === :rethrow && rethrow()
                loglevel>0 && println("one-point step $i failed: ",sprint(showerror,err))
                if action === :stop || action === :exhausted
                    reason = action === :stop ? :strain_rate_tol : :max_consecutive_errors
                    return points
                end
            end
        end
        reason = !isnothing(schedule) && length(schedule)==max_steps ? :schedule_complete : :max_steps
        return points
    finally
        stats.termination_reason = reason
        lock(_ONE_POINT_STATS_LOCK) do
            _ONE_POINT_STATS[b] = stats
        end
    end
end

one_point_control!(::AbstractPremixedCounterflow;kwargs...) =
    throw(ArgumentError("one-point control requires opposed jets or a twin flame"))

export scale_counterflow_flame!
export extinction_strain_rates
export OnePointControlPoint, one_point_control!, one_point_stats
export continuation_stats, two_point_stats, CounterflowContinuationPoint, TwoPointControlPoint, pseudo_arclength!, two_point_control!, save_continuation_checkpoint, restore_continuation_checkpoint!

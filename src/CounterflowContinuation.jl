"""Fixed-grid pseudo-arclength predictor-corrector for counterflow flames.
Supported parameters: fuel_mass_flux, oxidizer_mass_flux, pressure, inlet_flux_scale (proportional scaling of both inlet mass fluxes), or control_temperature for a controlled diffusion flame.
The bordered correction uses banded block elimination with deflation near a simple fold. The initial flame must be converged; no grid refinement is
performed during tracing.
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
end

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
    (; phi, psi, w1, w2, product, residual, solves) = work
    solves[] = 0
    function solve_band!(trans, v)
        solves[] += 1
        LAPACK.gbtrs!(trans, kl, ku, length(v), lu_band, piv, v)
    end

    # At a simple fold, c has a nonzero projection onto the right null vector.
    copyto!(phi, c)
    iszero(norm(phi, Inf)) && fill!(phi, 1.0)
    normalize!(phi)
    for _ in 1:2
        copyto!(psi, phi)
        solve_band!('T', psi)
        normalize!(psi)
        copyto!(phi, psi)
        solve_band!('N', phi)
        normalize!(phi)
    end

    function solve_deflated!(v, rhs)
        along_left = dot(psi, rhs)
        @. v = rhs - along_left * psi
        solve_band!('N', v)
        along_right = dot(phi, v)
        @. v -= along_right * phi
    end
    solve_deflated!(w2, b)
    _banded_matvec!(product, ab, kl, ku, w2)
    @. product = b - product
    a12 = dot(psi, product)
    a22 = d - dot(c, w2)
    _banded_matvec!(product, ab, kl, ku, phi)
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
        _banded_matvec!(product, ab, kl, ku, w1)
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
        _banded_matvec!(product, ab, kl, ku, w1)
        @. residual = f - product - b * dp
        border_rhs = g - dot(c, w1) - d * dp
        copyto!(x, w1)
        max(norm(residual, Inf), abs(border_rhs)) <= 1e-11 * rhs_norm && break
    end
    return dp
end

"""One solution produced by Cantera-style two-point control."""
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
    grid::Union{Nothing,Vector{Float64}}
end

# Preserve the original public constructor for previously captured fixed-grid data.
TwoPointControlPoint(T, decrement, Tmax, strain, mf, mo, state, seconds, left, right, controls) =
    TwoPointControlPoint(T,decrement,Tmax,strain,mf,mo,state,seconds,left,right,controls,nothing)

"""One accepted one-point solution, including its grid and imposed temperature [K]."""
struct OnePointControlPoint
    control_temperature::Float64
    temperature_decrement::Float64
    max_temperature::Float64
    max_strain_rate::Float64
    global_strain_rate::Float64
    oxidizer_max_strain_rate::Float64
    fuel_mass_flux::Float64
    oxidizer_mass_flux::Float64
    state::Matrix{Float64}
    solve_seconds::Float64
    control_index::Int
    control_point::NamedTuple{(:z,:T),Tuple{Float64,Float64}}
    mode::Symbol
    side::Symbol
    grid::Vector{Float64}
end

function _control_schedule(max_steps, max_consecutive_errors, initial_temperature_decrement,
        max_temperature_decrement, target_delta_Tmax, strain_rate_tol,
        initial_control_spacing, unstable_control_spacing, temperature_decrement_schedule)
    max_steps>=1 && max_consecutive_errors>=1 ||
        throw(ArgumentError("max_steps and max_consecutive_errors must be positive"))
    all(x->isfinite(x)&&x>0,(initial_temperature_decrement,max_temperature_decrement,
        target_delta_Tmax,strain_rate_tol)) || throw(ArgumentError("continuation schedule values must be positive and finite"))
    0<initial_control_spacing<unstable_control_spacing<1 ||
        throw(ArgumentError("require 0 < initial_control_spacing < unstable_control_spacing < 1"))
    schedule=isnothing(temperature_decrement_schedule) ? nothing : Float64.(temperature_decrement_schedule)
    isnothing(schedule) || all(x->isfinite(x)&&x>0,schedule) ||
        throw(ArgumentError("temperature_decrement_schedule must contain positive finite values"))
    return schedule
end

# Refinement can replace both the grid and the state before a later solve fails.
function _control_snapshot(f)
    (; grid=copy(f.grid), state=copy(f.state), anchor=f.anchor, two=f.control_points,
       one=f.one_point_control, mf=f.fuel_mass_flux, mo=f.oxidizer_mass_flux, converged=f.converged)
end
function _restore_control!(f, s)
    f.grid=s.grid; f.state=s.state; f.anchor=s.anchor
    f.control_points=s.two; f.one_point_control=s.one
    f.fuel_mass_flux=s.mf; f.oxidizer_mass_flux=s.mo; f.converged=s.converged
end

function _next_control_decrement(step, delta, target_delta_Tmax, max_temperature_decrement)
    delta < .8target_delta_Tmax && return min(step+3.,max_temperature_decrement)
    delta > target_delta_Tmax && return step*(.9target_delta_Tmax/delta)
    return step
end

"""Trace a counterflow diffusion flame with Cantera's two-point temperature schedule.

At every step, choose control locations from the first/last crossing of the
current relative temperature, lower the selected temperatures by the current
decrement, and solve on the current grid unless `refine_grid=true`. The initial schedule and
decrement adaptation follow Cantera's diffusion_flame_continuation example.
"""
function two_point_control!(f::CounterflowDiffusionFlame; max_steps=1000,
        initial_temperature_decrement=20., max_temperature_decrement=100.,
        target_delta_Tmax=20., initial_control_spacing=.6,
        unstable_control_spacing=.95, strain_rate_tol=.1,
        temperature_decrement_schedule=nothing, refine_grid::Bool=false,
        max_consecutive_errors=3, max_time_steps=100, initial_time_step=1.0e-5, loglevel=0)
    (f.converged && !_has_control(f)) ||
        throw(ArgumentError("two-point continuation requires a converged flame with control disabled"))
    schedule=_control_schedule(max_steps,max_consecutive_errors,initial_temperature_decrement,
        max_temperature_decrement,target_delta_Tmax,strain_rate_tol,
        initial_control_spacing,unstable_control_spacing,temperature_decrement_schedule)
    curve=TwoPointControlPoint[]
    step=min(Float64(initial_temperature_decrement),Float64(max_temperature_decrement))
    Tmax_old=maximum(temperature(f)); amax=_two_point_max_strain_rate(f,f.state)
    strain=amax; errors=0
    for i in 1:max_steps
        !isnothing(schedule) && i>length(schedule) && break
        !isnothing(schedule) && (step=schedule[i])
        spacing=strain>.98amax ? initial_control_spacing : unstable_control_spacing
        target=minimum(temperature(f))+spacing*(maximum(temperature(f))-minimum(temperature(f)))
        saved=_control_snapshot(f)
        try
            set_two_point_control!(f;temperature=target,decrement=step)
            ctrl=f.control_points
            if ctrl[2]<f.fuel_temperature+100 || ctrl[4]<f.oxidizer_temperature+100
                _restore_control!(f,saved)
                break
            end
            t0=time_ns()
            solve!(f;refine_grid,auto=false,max_time_steps,initial_time_step,loglevel)
            elapsed=(time_ns()-t0)/1e9
            left_index=findfirst(==(ctrl[1]),f.grid)
            right_index=findfirst(==(ctrl[3]),f.grid)
            Tmax=maximum(temperature(f)); strain=_two_point_max_strain_rate(f,f.state)
            push!(curve,TwoPointControlPoint(target,step,Tmax,strain,
                f.fuel_mass_flux,f.oxidizer_mass_flux,copy(f.state),elapsed,
                left_index,right_index,ctrl,copy(f.grid)))
            errors=0
            delta=abs(Tmax-Tmax_old)
            if isnothing(schedule)
                step=_next_control_decrement(step,delta,target_delta_Tmax,max_temperature_decrement)
            end
            amax=max(strain,amax); Tmax_old=Tmax
            loglevel>0 && println("two-point step $i: Tmax=$Tmax K strain=$strain 1/s dT=$step K")
        catch err
            _restore_control!(f,saved)
            err isa InterruptException && rethrow()
            strain/amax<strain_rate_tol && break
            if !isnothing(schedule)
                loglevel>0 && println("two-point scheduled step $i failed at target=$target K dT=$step K: ",sprint(showerror,err))
                rethrow(err)
            end
            step*=.7; errors+=1
            loglevel>0 && println("two-point step $i failed: ",sprint(showerror,err),"; retry dT=$step K")
            errors>=max_consecutive_errors && break
        end
    end
    return curve
end

@inline function _axial_gradient(v,z,j)
    left=max(firstindex(z),j-1)
    right=min(lastindex(z),j+1)
    (v[right]-v[left])/(z[right]-z[left])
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
        rate=_axial_gradient(velocity,f.grid,j)
        amax=max(amax,abs(rate))
    end
    return amax
end

const _ExtinctionFlame = Union{CounterflowDiffusionFlame,CounterflowPremixedFlame,CounterflowTwinPremixedFlame}

function _extinction_velocity_rates(f, v=velocity(f), peak=argmax(@view f.state[1,:]))
    z=f.grid
    twin=f isa CounterflowTwinPremixedFlame
    rates=[abs(_axial_gradient(v,z,j)) for j in eachindex(z)]
    fuel=maximum(@view rates[1:peak])
    oxidizer=twin ? fuel : maximum(@view rates[peak:end])
    global_rate=(twin ? 2abs(v[1]) : abs(v[1])+abs(v[end]))/(z[end]-z[1])
    return (; max_axial_strain_rate=maximum(rates), fuel_max_strain_rate=fuel,
        oxidizer_max_strain_rate=oxidizer, global_strain_rate=global_rate)
end

function _premixed_characteristic_strain(v, z, peak)
    d = abs.(diff(v) ./ diff(z))
    hi = min(peak, length(d))
    hi > 2 || return NaN
    expansion = argmax(@view d[1:hi])
    expansion > 2 || return NaN
    preheat = argmin(@view v[1:expansion-1])
    preheat > 1 && v[preheat] < v[1] &&
        v[preheat] < maximum(@view v[preheat+1:peak]) || return NaN
    return maximum(@view d[1:preheat-1])
end

"""Return axial and inlet-based extinction strain rates in s⁻¹.

`max_axial_strain_rate` is the maximum absolute nodal velocity gradient.
`fuel_max_strain_rate` and `oxidizer_max_strain_rate` restrict it to each side
of the temperature peak, including the peak. For twins both use the reactant side.
`global_strain_rate` divides the sum of the inlet speed magnitudes by the width
(twins use twice the reactant speed and the inlet-to-symmetry width).
`characteristic_strain_rate` uses the largest absolute forward gradient upstream
of the premixed preheat velocity minimum, or `NaN` if unresolved. Diffusion
flames return `nothing` for this diagnostic.
"""
function extinction_strain_rates(f::_ExtinctionFlame)
    v=velocity(f)
    peak=argmax(@view f.state[1,:])
    rates=_extinction_velocity_rates(f,v,peak)
    characteristic=if f isa CounterflowTwinPremixedFlame
        try
            twin_flame_diagnostics(f).characteristic_strain_rate
        catch err
            err isa ArgumentError || rethrow()
            NaN
        end
    elseif f isa CounterflowPremixedFlame
        _premixed_characteristic_strain(v,f.grid,peak)
    end
    return (; rates..., characteristic_strain_rate=characteristic)
end

function _converged_control_seed(f)
    f.converged && return true
    _has_control(f) && return false
    # Disabling two-point control invalidates the flag. Certify the restored
    # physical equations without taking an uncontrolled step near the fold.
    u=f.state
    w=CounterflowWorkspace(f)
    r=counterflow_residual!(similar(u),f,u,w)
    tol=1e-8 # steady counterflow Newton tolerance
    norm(r,Inf)<tol && return true
    _counterflow_constraints_converged(f,r,tol,w) || return false
    bw=2size(u,1)-1
    J=_counterflow_jacobian!(f,u,w,r)
    scales=_counterflow_residual_scales!(zeros(length(u)),J,u,bw)
    all(i->abs(r[i])<=tol*scales[i],eachindex(r)) || return false
    # The controlled solver also requires a small correction on a fresh Jacobian.
    try
        _,piv=LAPACK.gbtrf!(bw,bw,length(u),J)
        LAPACK.gbtrs!('N',bw,bw,length(u),J,piv,vec(r))
    catch err
        (err isa SingularException || (err isa LAPACKException && err.info>0)) || rethrow()
        return false
    end
    options=_newton_policy(NewtonPolicyOptions(),false)
    weights=_flame_correction_weights(f,u,false,options)
    return _flame_policy_correction_norm(r,weights,f,options)<1
end

"""
    one_point_control!(f; mode=nothing, side=nothing, direction=-1, refine_grid=false, ...)

Trace accepted one-point solutions by changing the temperature at an interior
grid point. A positive schedule gives step magnitudes in kelvin. `direction=-1`
lowers the imposed temperature and `direction=1` raises it. Each returned point
owns its grid and state and records the signed decrement and actual constraint.
The schedule keywords and retry limits follow [`two_point_control!`](@ref).
"""
function one_point_control!(f::_ExtinctionFlame; mode=nothing, side=nothing, direction=-1,
        max_steps=1000, initial_temperature_decrement=20., max_temperature_decrement=100.,
        target_delta_Tmax=20., initial_control_spacing=.6, unstable_control_spacing=.95,
        strain_rate_tol=.1, temperature_decrement_schedule=nothing, refine_grid::Bool=false,
        ratio=nothing, max_consecutive_errors=3, max_time_steps=100, initial_time_step=1e-5,
        loglevel=0)
    direction in (-1,1) || throw(ArgumentError("direction must be -1 or +1"))
    active=f.one_point_control
    if isnothing(mode)
        mode=!isnothing(active) ? active.mode :
            f isa CounterflowTwinPremixedFlame ? :fixed_oxidizer : :equal_momentum
    end
    mode in (:fixed_fuel,:fixed_oxidizer,:equal_velocity,:equal_momentum,:fixed_ratio) ||
        throw(ArgumentError("unknown one-point mode $mode"))
    f isa CounterflowTwinPremixedFlame && mode!==:fixed_oxidizer &&
        throw(ArgumentError("twin premixed flames require :fixed_oxidizer"))
    side=isnothing(side) ? (mode===:fixed_fuel ? :oxidizer : :fuel) : side
    side in (:fuel,:oxidizer) || throw(ArgumentError("side must be :fuel or :oxidizer"))
    f isa CounterflowTwinPremixedFlame && side!==:fuel &&
        throw(ArgumentError("twin premixed flames require side = :fuel"))
    isempty(f.fixed_temperature) || throw(ArgumentError("one-point control conflicts with fixed_temperature"))
    if mode===:fixed_ratio && isnothing(ratio)
        ratio=(!isnothing(active) && active.mode===mode) ? active.ratio : f.oxidizer_mass_flux/f.fuel_mass_flux
    end
    isnothing(ratio) || (mode===:fixed_ratio && ratio isa Real && isfinite(ratio) && ratio>0) ||
        throw(ArgumentError("ratio must be positive, finite and used with :fixed_ratio"))
    max_time_steps>=0 && isfinite(initial_time_step) && initial_time_step>0 ||
        throw(ArgumentError("invalid time-step controls"))
    schedule=_control_schedule(max_steps,max_consecutive_errors,initial_temperature_decrement,
        max_temperature_decrement,target_delta_Tmax,strain_rate_tol,
        initial_control_spacing,unstable_control_spacing,temperature_decrement_schedule)
    _converged_control_seed(f) || throw(ArgumentError("one-point continuation requires a converged initial flame"))
    points=OnePointControlPoint[]
    step=min(Float64(initial_temperature_decrement),Float64(max_temperature_decrement))
    Tmax_old=maximum(temperature(f))
    strain=amax=_extinction_velocity_rates(f).max_axial_strain_rate
    errors=0
    for i in 1:max_steps
        !isnothing(schedule) && i>length(schedule) && break
        !isnothing(schedule) && (step=schedule[i])
        spacing=strain>.98amax ? initial_control_spacing : unstable_control_spacing
        inlet=(side===:fuel || f isa CounterflowTwinPremixedFlame) ? f.fuel_temperature : f.oxidizer_temperature
        target=inlet+spacing*(Tmax_old-inlet)
        saved=_control_snapshot(f)
        try
            _has_two_point_control(f) && disable_two_point_control!(f)
            decrement=-direction*step
            set_one_point_control!(f;temperature=target,decrement,mode,side,ratio)
            ctrl=f.one_point_control
            start=time_ns()
            solve!(f;refine_grid,auto=false,max_time_steps,initial_time_step,loglevel)
            elapsed=(time_ns()-start)/1e9
            rates=_extinction_velocity_rates(f)
            Tmax=maximum(temperature(f))
            index=findfirst(==(ctrl.z),f.grid)
            push!(points,OnePointControlPoint(ctrl.T,decrement,Tmax,rates.max_axial_strain_rate,
                rates.global_strain_rate,rates.oxidizer_max_strain_rate,f.fuel_mass_flux,
                f.oxidizer_mass_flux,copy(f.state),elapsed,index,(z=ctrl.z,T=ctrl.T),mode,side,copy(f.grid)))
            strain=rates.max_axial_strain_rate
            if isnothing(schedule)
                step=_next_control_decrement(step,abs(Tmax-Tmax_old),target_delta_Tmax,max_temperature_decrement)
            end
            amax=max(strain,amax); Tmax_old=Tmax; errors=0
            loglevel>0 && println("one-point step $i: Tmax=$Tmax K strain=$strain 1/s")
        catch err
            _restore_control!(f,saved)
            err isa InterruptException && rethrow()
            (err isa Union{ArgumentError,ErrorException,SingularException} ||
                (err isa LAPACKException && err.info>0)) || rethrow()
            isnothing(schedule) || rethrow()
            loglevel>0 && println("one-point step $i failed at target=$target K: ",sprint(showerror,err))
            errors+=1
            (strain<strain_rate_tol*amax || errors>=max_consecutive_errors) && break
            step*=.7
        end
    end
    return points
end

function _continuation_strain_rate(f,u)
    n=f.gas.n_species
    v=[u[end,j]*R*(1000u[1,j])*sum(u[k+1,j]/f.gas.MW[k] for k in 1:n)/f.pressure
        for j in axes(u,2)]
    return maximum(abs.(diff(v)./diff(f.grid)))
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
            s.turning_points, s.termination_reason)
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
    try
        return _bordered_solve_chan_dbe!(work.rhs, w.jacobian, w.band, piv, bw, bw,
            fvec, vec(work.fp), vec(work.cu), cp, g, work.dbe)
    finally
        s.linear_solves += work.dbe.solves[]
    end
end

function _continuation_newton_step!(s, work, w, piv, shifted, bw, cp, g)
    (; r, fp, rhs, z, cu) = work
    n = length(r)
    if !shifted
        rhs .= .-vec(r)
        copyto!(z, vec(fp))
        LinearAlgebra.LAPACK.gbtrs!('N', bw, bw, n, w.band, piv, rhs)
        LinearAlgebra.LAPACK.gbtrs!('N', bw, bw, n, w.band, piv, z)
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

function _continuation_correct!(f, w, work, s, u0, p0, tu, tp, parameter, weights, qscale, ds;
        tolerance, maxiters, analytic, fluxbase, jacobian_age)
    (; u, trial, pred, cu, r, fp, rhs) = work
    @. pred = u0 + ds*tu
    ppred = p0 + ds*tp
    isfinite(ppred) && ppred > 0 && all(isfinite, pred) && all(>(0), @view(pred[1,:])) || return nothing
    copyto!(u, pred)
    p = ppred
    @. cu = tu / weights^2
    cp = tp/qscale^2
    bw = 2size(u,1)-1
    jac_age::Int = 0
    piv = w.pivots
    shifted = false
    for it in 1:maxiters
        s.corrector_iters += 1
        refresh = it == 1 || jac_age == 0 || jac_age >= jacobian_age
        while true
            _continuation_set_parameter!(f, parameter, p, fluxbase)
            counterflow_residual!(r, f, u, w)
            rn = norm(r, Inf)
            g = _continuation_constraint(u, p, pred, ppred, cu, cp)
            rn <= tolerance && abs(g) <= tolerance*max(1.,ds) && return (u,p,rn,it)
            if refresh
                _counterflow_jacobian!(f, u, w, r; analytic)
                s.jacobian_evals += 1
                factor = _continuation_factor!(w, bw, length(u))
                isnothing(factor) && return nothing
                piv, shifted = factor
                jac_age = 0
            end
            _continuation_fp!(fp, r, f, w, u, p, parameter, fluxbase)
            dp = try
                _continuation_newton_step!(s, work, w, piv, shifted, bw, cp, g)
            catch err
                err isa SingularException || rethrow()
                NaN
            end
            du = reshape(rhs, size(u))
            merit_prev = hypot(rn, g)
            accepted = false
            alpha = 1.0
            for _ in 1:8
                pn = p + alpha*dp
                @. trial = u + alpha*du
                if isfinite(pn) && pn > 0 && all(isfinite, trial) && all(>(0), @view(trial[1,:]))
                    _continuation_set_parameter!(f, parameter, pn, fluxbase)
                    counterflow_residual!(fp, f, trial, w)
                    gn = _continuation_constraint(trial, pn, pred, ppred, cu, cp)
                    merit_new = hypot(norm(fp,Inf), gn)
                    if merit_new < merit_prev
                        copyto!(u, trial)
                        p = pn
                        stalled = jac_age > 0 && merit_new > 0.5*merit_prev
                        jac_age = stalled ? 0 : jac_age+1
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
        analytic, fluxbase, direction)
    (; r, fp, z) = work
    bw = 2size(u,1)-1
    _counterflow_jacobian!(f, u, w, r; analytic)
    s.jacobian_evals += 1
    factor = _continuation_factor!(w, bw, length(u))
    isnothing(factor) && error("initial continuation tangent has a singular Jacobian even after shifting")
    piv, shifted = factor
    _continuation_fp!(fp, r, f, w, u, p, parameter, fluxbase)
    copyto!(z, vec(fp))
    LinearAlgebra.LAPACK.gbtrs!('N', bw, bw, length(u), w.band, piv, z)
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
    nt = sqrt(sum(abs2, du ./ weights) + (tp/qscale)^2)
    du ./= nt
    return du, tp/nt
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
    repr((b.fuel_temperature,b.oxidizer_temperature,b.fuel_Y,b.oxidizer_Y,b.transport_model,
        b.soret_enabled,b.flux_gradient_basis,b.radiation_enabled,b.boundary_emissivities,b.fixed_temperature))
end

"""Save a continuation point, tangent, grid, and next arc step to an NPZ checkpoint."""
function save_continuation_checkpoint(path::AbstractString,f,point::CounterflowContinuationPoint;parameter,overwrite=false)
    ispath(path) && !overwrite && throw(ArgumentError("checkpoint exists; use overwrite=true"))
    param=Symbol(parameter); b=_continuation_base(f)
    param in (:fuel_mass_flux,:oxidizer_mass_flux,:pressure,:inlet_flux_scale) ||
        throw(ArgumentError("unsupported continuation checkpoint parameter"))
    !_has_control(b) || throw(ArgumentError("disable temperature control before saving a continuation checkpoint"))
    d=Dict{String,Any}(
        "format_utf8"=>_continuation_bytes("arrhenius-counterflow-continuation-v1"),
        "kind_utf8"=>_continuation_bytes(_continuation_kind(f)),
        "parameter_utf8"=>_continuation_bytes(param),
        "mechanism_signature_utf8"=>_continuation_bytes(_continuation_mechanism_signature(f)),
        "species_names_utf8"=>_continuation_bytes(join(f.gas.species_names,"\n")),
        "boundary_signature_utf8"=>_continuation_bytes(_continuation_boundary_signature(f)),
        "grid"=>copy(b.grid),"state"=>copy(point.state),"tangent_state"=>copy(point.tangent_state),
        "parameter_value"=>[point.parameter],"tangent_parameter"=>[point.tangent_parameter],
        "arclength"=>[point.arclength],"next_step"=>[point.next_step],
        "minimum_step"=>[point.minimum_step],"maximum_step"=>[point.maximum_step],
        "parameter_scale"=>[point.parameter_scale],"state_scale"=>[point.state_scale],
        "pressure"=>[point.pressure],"fuel_mass_flux"=>[point.fuel_mass_flux],
        "oxidizer_mass_flux"=>[point.oxidizer_mass_flux],"inlet_flux_base"=>collect(point.inlet_flux_base))
    npzwrite(path,d); path
end

"""Restore a checkpoint after verifying flame kind, mechanism, and boundary conditions."""
function restore_continuation_checkpoint!(f,path::AbstractString)
    b=_continuation_base(f)
    !_has_control(b) || throw(ArgumentError("disable temperature control before checkpoint restart"))
    a=npzread(path)
    _continuation_text(a,"format_utf8")=="arrhenius-counterflow-continuation-v1" || throw(ArgumentError("unknown continuation checkpoint format"))
    _continuation_text(a,"kind_utf8")==_continuation_kind(f) || throw(ArgumentError("continuation checkpoint flame kind mismatch"))
    _continuation_text(a,"mechanism_signature_utf8")==_continuation_mechanism_signature(f) || throw(ArgumentError("continuation checkpoint mechanism mismatch"))
    _continuation_text(a,"species_names_utf8")==join(f.gas.species_names,"\n") || throw(ArgumentError("continuation checkpoint species order mismatch"))
    _continuation_text(a,"boundary_signature_utf8")==_continuation_boundary_signature(f) || throw(ArgumentError("continuation checkpoint boundary mismatch"))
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
    b.grid=z; b.state=u; b.pressure=pressure; b.fuel_mass_flux=mf; b.oxidizer_mass_flux=mo; b.converged=true
    return (parameter=param,parameter_value=Float64(p),tangent_state=tu,tangent_parameter=Float64(tp),
        arclength=Float64(arc),next_step=Float64(step),min_ds=Float64(mind),max_ds=Float64(maxd),
        parameter_scale=Float64(qs),state_scale=Float64(ss),inlet_flux_base=fb)
end

function _continuation_point(f,p,u,rn,arc,turn,tu,tp,step,mind,maxd,qs,ss,fb)
    b=_continuation_base(f)
    strain=(f isa CounterflowDiffusionFlame && !isnothing(f.control_points)) ?
        _two_point_max_strain_rate(f,u) : _continuation_strain_rate(f,u)
    CounterflowContinuationPoint(Float64(p),maximum(temperature(f)),strain,copy(u),
        Float64(rn),Float64(arc),Bool(turn),copy(tu),Float64(tp),Float64(step),Float64(mind),Float64(maxd),Float64(qs),Float64(ss),
        b.pressure,b.fuel_mass_flux,b.oxidizer_mass_flux,fb)
end

function _continuation_stop(point, min_temperature, parameter_bounds)
    if !isnothing(min_temperature) && point.max_temperature < min_temperature
        return :min_temperature
    elseif !isnothing(parameter_bounds) && !(parameter_bounds[1] <= point.parameter <= parameter_bounds[2])
        return :parameter_bounds
    end
    return :steps
end

"""Trace or restart a fixed-grid branch with a bordered pseudo-arclength Newton corrector."""
function pseudo_arclength!(f;parameter=nothing,restart=nothing,steps=40,ds=nothing,min_ds=nothing,max_ds=nothing,
        tolerance=1e-8,max_corrector_iters=18,parameter_scale=nothing,state_scale=nothing,analytic=true,direction=1,
        jacobian_age::Int=5, target_corrector_iters::Int=5, stop_after_turning_points::Union{Nothing,Int}=nothing,
        steps_after_turning_point::Int=0, min_temperature::Union{Nothing,Real}=nothing,
        parameter_bounds::Union{Nothing,Tuple{Real,Real}}=nothing)
    (f isa CounterflowDiffusionFlame || f isa CounterflowPremixedFlame || f isa CounterflowTwinPremixedFlame) ||
        throw(ArgumentError("pseudo-arclength is implemented for diffusion, opposed premixed, and twin premixed flames"))
    _has_one_point_control(f) && throw(ArgumentError("disable one-point control before pseudo-arclength continuation"))
    jacobian_age >= 0 || throw(ArgumentError("jacobian_age must be nonnegative"))
    target_corrector_iters >= 1 || throw(ArgumentError("target_corrector_iters must be positive"))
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
    qs=isnothing(parameter_scale) ? (isnothing(saved) ? max(abs(p0),1.) : saved.parameter_scale) : Float64(parameter_scale)
    ss=isnothing(state_scale) ? (isnothing(saved) ? 1. : saved.state_scale) : Float64(state_scale)
    isfinite(qs) && qs>0 || throw(ArgumentError("parameter_scale must be positive and finite"))
    isfinite(ss) && ss>0 || throw(ArgumentError("state_scale must be positive and finite"))
    step=Float64(isnothing(ds) ? (isnothing(saved) ? .05 : saved.next_step) : ds)
    mind=Float64(isnothing(min_ds) ? (isnothing(saved) ? step/16 : saved.min_ds) : min_ds)
    maxd=Float64(isnothing(max_ds) ? (isnothing(saved) ? 2step : saved.max_ds) : max_ds)
    isfinite(step) && 0<mind<=step<=maxd || throw(ArgumentError("require 0<min_ds<=ds<=max_ds"))
    weights=ss .* [max(.05*maximum(abs,@view(u0[k,:])),1e-7) for k in axes(u0,1)]
    w = CounterflowWorkspace(f)
    work = _continuation_workspace(u0)
    stats = _ContinuationStats(termination_reason=:error)
    pts = CounterflowContinuationPoint[]
    try
        _continuation_set_parameter!(f, parameter, p0, baseparam)
        counterflow_residual!(work.r, f, u0, w)
        rn0 = norm(work.r, Inf)
        rn0 <= tolerance || throw(ArgumentError("initial/restart residual $rn0 exceeds tolerance $tolerance"))
        if isnothing(saved)
            tu,tp=_continuation_tangent!(f,w,work,stats,u0,p0,parameter,weights,qs;analytic,fluxbase=baseparam,direction)
            arc=0.
        else
            tu,tp,arc=saved.tangent_state,saved.tangent_parameter,saved.arclength
        end
        lastsign = sign(tp)
        since_turn = 0
        push!(pts,_continuation_point(f,p0,u0,rn0,arc,false,tu,tp,step,mind,maxd,qs,ss,fb))
        reason = _continuation_stop(pts[end], min_temperature, parameter_bounds)
        while reason === :steps && stats.accepted_steps < steps
            corrected = _continuation_correct!(f,w,work,stats,u0,p0,tu,tp,parameter,weights,qs,step;
                tolerance,maxiters=max_corrector_iters,analytic,fluxbase=baseparam,jacobian_age)
            if isnothing(corrected)
                stats.rejected_steps += 1
                if step == mind
                    stats.termination_reason = :min_ds
                    error("pseudo-arclength corrector failed at min_ds=$mind")
                end
                step = max(mind,step/2)
                continue
            end
            u1,p1,rn,nit=corrected
            dp = p1-p0
            turn = !iszero(dp) && !iszero(lastsign) && sign(dp) != lastsign
            iszero(dp) || (lastsign = sign(dp))
            du = work.trial
            @. du = u1-u0
            orient = dot(du, work.cu) + dp*tp/qs^2
            orient < 0 && (du .*= -1; dp *= -1)
            @. work.r = du/weights
            nt = sqrt(sum(abs2, work.r) + (dp/qs)^2)
            isfinite(nt) && nt > 0 || error("degenerate pseudo-arclength secant")
            tu .= du ./ nt
            tp = dp/nt
            arc += step
            step = clamp(step*clamp(sqrt(target_corrector_iters/nit), 0.7, 1.25), mind, maxd)
            _continuation_set_parameter!(f,parameter,p1,baseparam)
            f.state .= u1
            push!(pts,_continuation_point(f,p1,u1,rn,arc,turn,tu,tp,step,mind,maxd,qs,ss,fb))
            stats.accepted_steps += 1
            stats.turning_points += turn
            since_turn = turn ? 0 : since_turn+1
            copyto!(u0,u1)
            p0 = p1
            reason = _continuation_stop(pts[end], min_temperature, parameter_bounds)
            if reason === :steps && !isnothing(stop_after_turning_points) &&
                    stats.turning_points >= stop_after_turning_points && since_turn >= steps_after_turning_point
                reason = :turning_points
            end
        end
        stats.termination_reason = reason
    finally
        _continuation_set_parameter!(f, parameter, p0, baseparam)
        f.state .= u0
        f.converged = true
        lock(_CONTINUATION_STATS_LOCK) do
            _CONTINUATION_STATS[b] = stats
        end
    end
    return pts
end
export continuation_stats, CounterflowContinuationPoint, TwoPointControlPoint, pseudo_arclength!, two_point_control!, save_continuation_checkpoint, restore_continuation_checkpoint!
export OnePointControlPoint, one_point_control!, extinction_strain_rates

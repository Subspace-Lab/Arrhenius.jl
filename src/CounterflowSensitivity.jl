# Inlet-scale derivative at fixed state. The excess-species rows enforce
# sum(Y) = 1 at the two inlets and contain no mass-flux term.
function _esr_flux_derivative(f, u, fluxbase)
    n = f.gas.n_species
    fp = zeros(size(u))
    mf, mo = fluxbase
    @views begin
        fp[2:n+1, 1] .= mf .* f.fuel_Y
        fp[2:n+1, end] .= mo .* f.oxidizer_Y
        fp[1 + argmax(u[2:n+1, 1]), 1] = 0
        fp[1 + argmax(u[2:n+1, end]), end] = 0
    end
    fp[end-1, 1] = -mf
    fp[end, end] = mo
    return fp
end

function _esr_constraint(point, constraint)
    u, p = point.state, point.parameter
    tu, tp = point.tangent_state, point.tangent_parameter
    size(tu) == size(u) || throw(ArgumentError("tangent and state dimensions must match"))
    if constraint === :arclength
        all(x -> isfinite(x) && x > 0, (point.state_scale, point.parameter_scale)) ||
            throw(ArgumentError("arclength scales must be finite and positive"))
        weights = _continuation_weights!(zeros(size(u, 1)), u, point.state_scale)
        cu = _continuation_covector!(similar(u), tu, weights)
        return cu, tp / point.parameter_scale^2
    end
    constraint === :reduced_q || throw(ArgumentError("unknown constraint $constraint"))
    j = argmax(@view u[1, :])
    1 < j < size(u, 2) || throw(ArgumentError("reduced_q requires an interior temperature maximum"))
    tlogM, tT = 2tp/p, 1000tu[1, j]
    scale = hypot(tlogM, tT)
    isfinite(scale) && scale > 0 || throw(ArgumentError("degenerate tangent in (log M, Tmax)"))
    cu = zeros(size(u))
    cu[1, j] = 1000 * (tT / scale)
    return cu, (2/p) * (tlogM / scale)
end

# Log-rate derivatives at fixed T and collider concentration.
# log10 F = lFc * d² / (d² + x²), with d = N - 0.14x. This form
# also has a finite derivative where the usual Troe quotient x/d has a pole.
function _esr_falloff_weight(reaction, cache, i, k, concentration, mode)
    efficiencies = reaction.efficiencies_coeffs
    collider = 0.0
    for slot in nzrange(efficiencies, i)
        collider += nonzeros(efficiencies)[slot] * concentration[rowvals(efficiencies)[slot]]
    end
    reduced = cache.low[k] * collider / cache.forward[i]
    broadening = 0.0
    troe = reaction.index_falloff_Troe[k]
    if troe > 0
        lFc = cache.log_fcent[troe]
        x = log10(reduced) - 0.4 - 0.67lFc
        N = 0.75 - 1.27lFc
        d = N - 0.14x
        broadening = -2lFc * d * x * N / (d*d + x*x)^2
    end
    return mode === :low_p ? inv(1 + reduced) + broadening :
                             reduced/(1 + reduced) - broadening
end

function _esr_projection(f, u, w, phi, mode)
    gas, props = f.gas, w.properties
    reaction = gas.reaction
    kinds = w.derivatives.reaction_kind
    rows, coefficients = rowvals(reaction.vk), nonzeros(reaction.vk)
    sensitivities = zeros(reaction.n_reactions)
    weights = similar(phi, gas.n_species)
    for j in 2:size(u, 2)-1
        T = 1000u[1, j]
        species_scale = _flame_timescale / props.rho[j]
        cpmean = 0.0
        for k in eachindex(gas.MW)
            props.C[k] = (f.pressure / (R*T)) * props.X[k, j]
            cpmean += u[k+1, j] * props.cp[k, j] / gas.MW[k]
        end
        energy_scale = isempty(f.fixed_temperature) ? species_scale/(1000cpmean) : 0.0
        for k in eachindex(weights)
            weights[k] = phi[k+1, j] * species_scale * gas.MW[k] -
                         phi[1, j] * energy_scale * props.h[k, j]
        end
        cache = props.rate_caches[j]
        rates = wdot!(props.source_scratch, reaction, T, props.C, @view(props.entropy[:, j]),
            @view(props.h[:, j]), props.kinetics; get_qdot=true, pressure=f.pressure,
            temperature_cache=cache)
        for i in eachindex(rates)
            dq = rates[i]
            iszero(dq) && continue
            if mode !== :overall
                k = kinds[i]
                if k > 0
                    dq *= _esr_falloff_weight(reaction, cache, i, k, props.C, mode)
                elseif mode === :low_p
                    continue
                end
            end
            projection = 0.0
            for slot in nzrange(reaction.vk, i)
                projection += coefficients[slot] * weights[rows[slot]]
            end
            sensitivities[i] -= projection * dq
        end
    end
    return sensitivities
end

# A stiff chemistry column can have large products which cancel to a tiny
# absolute residual. Accumulate their rounding errors as well as the terms
# themselves. Only the O(B*N) vectors need extra precision.
@inline function _esr_add_product(s, e, a, hi, lo)
    p = a*hi
    total = s+p
    z = total-s
    sum_error = (s-(total-z)) + (p-z)
    return total, e + (sum_error + (fma(a,hi,-p) + a*lo))
end

function _esr_column_product(A::Matrix{Float64}, B, col, hi, lo)
    bw = 2B-1
    s, e = 0.0, 0.0
    @inbounds for i in max(1,col-bw):min(length(hi),col+bw)
        s, e = _esr_add_product(s,e,A[2bw+1+i-col,col],hi[i],lo[i])
    end
    return s, e
end

function _esr_column_product(A::_CounterflowBlocks, B, col, hi, lo)
    j, k = fldmod1(col, B)
    s, e = 0.0, 0.0
    for node in max(1,j-1):min(length(A.D),j+1)
        block = node == j ? A.D[j] : (node < j ? A.U[node] : A.L[j])
        offset = (node-1)*B
        @inbounds for i in 1:B
            s, e = _esr_add_product(s,e,block[i,k],hi[offset+i],lo[offset+i])
        end
    end
    return s, e
end

_esr_transpose!(y,w,x) = _counterflow_product!(y,w,'T',x)
function _esr_transpose!(y,w,x::Vector{BigFloat})
    hi = Float64.(x)
    lo = Float64.(x .- hi)
    A = _counterflow_raw(w)
    B = size(w.perturbed,1)
    for j in eachindex(y)
        s, e = _esr_column_product(A,B,j,hi,lo)
        y[j] = BigFloat(s) + e
    end
    return y
end

function _esr_bordered_adjoint!(solve!, transpose_product!, shifted, fp, cu, cp, target;
                                phi_p_out::Union{Nothing,Ref}=nothing)
    tol = 1e-10 * max(target, 1.0)
    phi = similar(cu)
    residual = similar(cu)
    function residual_norm(phi_p)
        transpose_product!(residual, phi)
        @. residual += cu * phi_p
        return max(norm(residual, Inf), abs(dot(fp, phi) + cp*phi_p - target))
    end
    if !shifted
        copyto!(phi, cu)
        solve!('T', phi)
        projection = dot(fp, phi)
        denom = cp - projection
        if isfinite(denom) && abs(denom) > 1e-10 * max(abs(cp), abs(projection), 1.0)
            phi_p = target/denom
            phi .*= -phi_p
            err = residual_norm(phi_p)
            if err <= tol
                isnothing(phi_p_out) || (phi_p_out[] = phi_p)
                return phi, err, false
            end
        end
    end

    # Apply the continuation DBE kernel to A = Jᵀ: its right null vector
    # starts along fp, and every product uses the original, unshifted Jᵀ.
    work = _continuation_dbe_workspace(length(cu))
    function solve_transposed!(trans, v)
        work.solves[] += 1
        return solve!(trans == 'N' ? 'T' : 'N', v)
    end
    phi_p = _bordered_dbe_kernel!(phi, solve_transposed!, transpose_product!,
        zeros(length(cu)), cu, fp, cp, target, work)
    err = residual_norm(phi_p)
    if err <= tol
        isnothing(phi_p_out) || (phi_p_out[] = phi_p)
        return phi, err, true
    end

    # At atmospheric pressure some GRI chemistry columns have a Float64
    # cancellation floor above tol, including in the rounded solution itself.
    # Retain the low parts of the solution and residual during refinement.
    # The corrections still use the original compact Float64 factors.
    accurate_phi, accurate_p = BigFloat.(phi), BigFloat(phi_p)
    defect = similar(accurate_phi)
    for iteration in 0:3
        transpose_product!(defect, accurate_phi)
        @. defect = -(defect + cu * accurate_p)
        border = target - dot(fp, accurate_phi) - cp*accurate_p
        err = Float64(max(norm(defect, Inf), abs(border)))
        if err <= tol
            isnothing(phi_p_out) || (phi_p_out[] = accurate_p)
            return accurate_phi, err, true
        end
        iteration == 3 && break
        delta_p = _bordered_dbe_kernel!(phi, solve_transposed!, transpose_product!,
            Float64.(defect), cu, fp, cp, Float64(border), work)
        accurate_phi .+= phi
        accurate_p += delta_p
    end
    error("counterflow bordered adjoint residual $err exceeds $tol")
end

"""
    extinction_strain_rate_sensitivities(f, point; parameter=:inlet_flux_scale,
        constraint=:arclength, solver=:auto, update_transport=true,
        falloff_mode=:overall, fluxbase=nothing, timing=nothing, adjoint_out=nothing)

Return one logarithmic sensitivity of inlet strain rate per reaction in an
uncontrolled counterflow diffusion flame. At fixed inlet densities and geometry
the strain rate is proportional to the common inlet mass-flux scale `p`.
Evaluate at a localized turning point for extinction sensitivities. Away from
the fold the result is the derivative on the selected continuation section.

`:arclength` uses the saved continuation metric and tangent. `:reduced_q`
uses the tangent in (log momentum flux, peak temperature in K). Transport is
differentiated by default. `:overall` scales each reaction's net rate, while
`:high_p` and `:low_p` select individual falloff limits. For other reactions,
`:high_p` scales the whole rate and `:low_p` gives zero.

By default the two reference fluxes are the flame's current mass fluxes
divided by `point.parameter`. When analyzing an earlier point of a curve, pass
`fluxbase=point.inlet_flux_base`. The state, grid and cached Newton factors of
the flame are preserved. `:auto` uses block storage for 64 or more equations
per node. Set `timing=Ref{Any}()` to receive timings in seconds and the maximum
absolute residual of the two bordered equations.

Set `adjoint_out=Ref{Any}()` to also receive a named tuple with the bordered
adjoint `phi_u`, `phi_p` (both retain `BigFloat` precision after refinement),
the border `fp`, `cu`, `cp`, and `p_ext`, `fluxbase`, `target`, `constraint`,
`bordered_residual` and `used_dbe`. The matrices are independent copies in
the layout of `point.state`. With columns flattened, the adjoint satisfies
`J' * phi_u + cu * phi_p = 0` and `fp' * phi_u + cp * phi_p = target = 1/p`.
For a parameter θ that leaves the inlets, geometry, grid and section fixed,
`-dot(phi_u, ∂F/∂θ)` gives the derivative of log inlet strain rate.
"""
function extinction_strain_rate_sensitivities(
        f::CounterflowDiffusionFlame, point::CounterflowContinuationPoint;
        parameter::Symbol=:inlet_flux_scale, constraint::Symbol=:arclength,
        solver::Symbol=:auto, update_transport::Bool=true, falloff_mode::Symbol=:overall,
        fluxbase::Union{Nothing,Tuple{Float64,Float64}}=nothing,
        timing::Union{Nothing,Ref}=nothing,
        adjoint_out::Union{Nothing,Ref}=nothing)
    start = time_ns()
    _has_control(f) && throw(ArgumentError("extinction sensitivity requires an uncontrolled flame"))
    parameter === :inlet_flux_scale || throw(ArgumentError("expected parameter=:inlet_flux_scale"))
    solver in (:auto, :banded, :block_tridiagonal) || throw(ArgumentError("unknown solver $solver"))
    falloff_mode in (:overall, :high_p, :low_p) || throw(ArgumentError("unknown falloff mode $falloff_mode"))
    p, u = point.parameter, point.state
    isfinite(p) && p > 0 || throw(ArgumentError("inlet flux scale must be finite and positive"))
    B, N = size(u)
    B == f.gas.n_species+4 && N == length(point.grid) && N >= 3 ||
        throw(ArgumentError("continuation state and grid dimensions are incompatible with flame"))
    isempty(f.fixed_temperature) || length(f.fixed_temperature) == N ||
        throw(ArgumentError("fixed temperature profile must match the point grid"))
    base = isnothing(fluxbase) ? (f.fuel_mass_flux/p, f.oxidizer_mass_flux/p) : fluxbase
    all(x -> isfinite(x) && x > 0, base) || throw(ArgumentError("expected positive finite inlet fluxes"))
    cu, cp = _esr_constraint(point, constraint)
    fp = _esr_flux_derivative(f, u, base)
    method = solver === :auto ? (B >= 64 ? :block_tridiagonal : :banded) : solver
    saved = (f.grid, f.state, f.anchor, f.fuel_mass_flux, f.oxidizer_mass_flux, f.converged)
    try
        f.grid, f.state = point.grid, u
        f.fuel_mass_flux, f.oxidizer_mass_flux = p*base[1], p*base[2]
        w = CounterflowWorkspace(f; linear_solver=method)
        stats = CounterflowStats()
        jac_start = time_ns()
        r = counterflow_residual!(similar(u), f, u, w; stats)
        _counterflow_jacobian!(f, u, w, r; update_transport, stats)
        lu_start = time_ns()
        bw = 2B-1
        factor = _continuation_factor!(w, bw, length(u))
        isnothing(factor) && throw(SingularException(0))
        piv, shifted = factor
        solve_start = time_ns()
        solve!(trans, v) = _counterflow_backsolve!(w, piv, trans, v)
        transpose_product!(y, x) = _esr_transpose!(y, w, x)
        phi_p_ref = isnothing(adjoint_out) ? nothing : Ref{Any}(nothing)
        phi, bordered_residual, used_dbe = _esr_bordered_adjoint!(solve!, transpose_product!,
            shifted, vec(fp), vec(cu), cp, inv(p); phi_p_out=phi_p_ref)
        proj_start = time_ns()
        sensitivities = _esr_projection(f, u, w, reshape(phi, B, N), falloff_mode)
        stop = time_ns()
        if !isnothing(timing)
            timing[] = (; jac_s=(lu_start-jac_start)*1e-9, lu_s=(solve_start-lu_start)*1e-9,
                solve_s=(proj_start-solve_start)*1e-9, proj_s=(stop-proj_start)*1e-9,
                total_s=(stop-start)*1e-9, bordered_residual, solver=method, n_grid=N,
                n_eq=B, n_reactions=length(sensitivities), used_dbe)
        end
        if !isnothing(adjoint_out)
            adjoint_out[] = (; phi_u=copy(reshape(phi, B, N)), phi_p=phi_p_ref[],
                fp=copy(fp), cu=copy(cu), cp=Float64(cp), p_ext=Float64(p),
                fluxbase=base, target=inv(p), constraint, bordered_residual, used_dbe)
        end
        return sensitivities
    finally
        f.grid, f.state, f.anchor, f.fuel_mass_flux, f.oxidizer_mass_flux, f.converged = saved
    end
end
export extinction_strain_rate_sensitivities

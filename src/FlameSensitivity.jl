# Complete the frozen-transport stencil with the composition dependence of
# the mixture coefficients. Both endpoints give the same midpoint derivative.
function _conservative_mixture_face_jacobian!(A,f,u,w)
    gas, c = f.gas, w.conservative
    MW, n = gas.MW, gas.n_species
    B,N = size(u)
    scales = _flame_transport_scales(f)
    mass = f.flux_gradient_basis === :mass
    dflux = zeros(n,n)
    dmu, dlambda, dJ = zeros(n), zeros(n), zeros(n)
    thermal = f.soret_enabled ? (J=zeros(n,n), H=zeros(n,n), product=zeros(n,n)) : nothing
    projected, projected_thermal, gradient = zeros(n), zeros(n), zeros(n)
    for face in 1:N-1
        dz = f.grid[face+1] - f.grid[face]
        T = 500*(u[1,face]+u[1,face+1])
        dTdz = 1000*(u[1,face+1]-u[1,face])/dz
        meanMW = _flame_midpoint_composition!(w.ymid,w.xmid,@view(u[2:n+1,face]),
            @view(u[2:n+1,face+1]),MW,true)
        _mixture_composition_derivatives!(dmu,dlambda,dflux,w.transport,gas,
            f.pressure,T,w.xmid,meanMW,f.flux_gradient_basis,scales)
        lambda_projection = dot(dlambda,w.xmid)
        mul!(projected,dflux,w.xmid)
        if thermal !== nothing
            _mixture_soret_derivatives!(thermal.J,thermal.H,thermal.product,
                w.mixture_thermal::MixtureThermalDiffusionWorkspace,
                f.multicomponent_data::MultiTransportData,f.pressure,T,w.xmid,
                isnothing(scales) ? nothing : scales.mu)
            mul!(projected_thermal,thermal.J,w.xmid)
        end
        inverseMW, cpface = 0.0, 0.0
        @inbounds for k in 1:n
            y = u[k+1,face]+u[k+1,face+1]
            inverseMW += max(.5*y,0.0)/MW[k]
            cpface += .25*y*(w.cp[k,face]+w.cp[k,face+1])/MW[k]
            gradient[k] = mass ? (u[k+1,face+1]-u[k+1,face])/dz :
                (w.X[k,face+1]-w.X[k,face])/dz
        end
        # Differentiate only the limiting channel of the exponential fit.
        # The cpface derivative is already in _flame_face_derivatives!.
        dmin, kmin = findmin(@view c.density_diffusion[:,face])
        thermal_limited = w.conductivity[face]/cpface < dmin
        density_diffusion = thermal_limited ? w.conductivity[face]/cpface : dmin
        mdot = .5*(u[B,face]+u[B,face+1])
        Pe = abs(mdot)*dz/density_diffusion
        drdPe = .5*(mdot < 0 ? -1.0 : 1.0)*_flame_centering_derivative(Pe)
        @inbounds for m in 1:n
            clipped = u[m+1,face]+u[m+1,face+1] < 0
            clipped && continue
            dx = .5/(inverseMW*MW[m])
            dlambda_m = (dlambda[m]-lambda_projection)*dx
            # meanMW = sum(positive Y) / sum(positive Y/MW).
            dmean = MW[m]-meanMW
            mass_correction = mass ? f.pressure/(R*T)*dmean : 0.0
            flux_sum = 0.0
            for k in 1:n
                dprefactor = dflux[k,m]-projected[k]+mass_correction*w.transport.diffusion[k]
                isnothing(scales) || (dprefactor *= scales.D[k])
                dJ[k] = -dx*gradient[k]*dprefactor
                flux_sum += dJ[k]
            end
            d_dd = if thermal_limited
                dlambda_m/cpface
            else
                weight = mass ? meanMW : MW[kmin]
                dx*(meanMW/weight*(dflux[kmin,m]-projected[kmin]) +
                    f.pressure/(R*T)*dmean*w.transport.diffusion[kmin]) *
                    (isnothing(scales) ? 1.0 : scales.D[kmin])
            end
            drw = drdPe*(-Pe*d_dd/density_diffusion)
            dH = mdot*drw*(c.enthalpy[face+1]-c.enthalpy[face])-dlambda_m*dTdz
            for k in 1:n
                dJ[k] -= w.ymid[k]*flux_sum
                if thermal !== nothing
                    dJ[k] -= dx*(thermal.J[k,m]-projected_thermal[k])*(dTdz/T)
                end
                dH += .5*(w.h[k,face]+w.h[k,face+1])/MW[k]*dJ[k]
                dJ[k] += mdot*drw*(u[k+1,face+1]-u[k+1,face])
            end
            for node in face:face+1
                sign = node == face ? -1.0 : 1.0
                cell = node == 1 ? 1.0 : .5*(f.grid[min(node+1,N)]-f.grid[node-1])
                factor = node == 1 ? sign : sign*_flame_timescale/(w.rho[node]*cell)
                for col_node in face:face+1
                    for k in 1:n
                        k == f.dependent_species && continue
                        _flame_band_add!(A,B,node,k+1,col_node,m+1,factor*dJ[k])
                    end
                    if node > 1
                        _flame_band_add!(A,B,node,1,col_node,m+1,factor/(1000c.cp[node])*dH)
                    end
                end
            end
        end
    end
    return A
end

# Three colors suffice for a nearest-neighbor stencil. For multicomponent
# transport probe one node at a time, backing up just two dense face matrices.
function _flame_transport_probes!(A,f,u,w,r,columns)
    B,N = size(u)
    multi = f.transport_model === :multicomponent
    colors = multi ? N : 3
    p = copyto!(w.perturbed,u)
    r1, r2 = w.residual_perturbed, similar(r)
    c = w.conservative
    copyto!(w.base_X,w.X)
    copyto!(w.base_rho,w.rho)
    copyto!(w.base_cp,w.cp)
    copyto!(w.base_h,w.h)
    copyto!(w.base_source,w.source)
    copyto!(w.base_flux,w.flux)
    conductivity = copy(w.conductivity)
    thermal = copy(w.thermal_diffusion)
    density_diffusion = copy(c.density_diffusion)
    diffusion = multi ? nothing : copy(w.diffusion_prefactor)
    matrices = multi ? similar(w.multi_prefactor,B-2,B-2,2) : nothing
    faces = w.probe_faces
    for k in columns, color in 1:colors
        nodes = color:colors:N
        faces.count = 0
        for j in nodes
            w.steps[j] = cbrt(eps())*max(abs(u[k,j]),k == 1 ? .1 : 1e-5)
            for face in max(1,j-1):min(N-1,j)
                faces.count += 1
                faces.indices[faces.count] = face
                if multi
                    @views copyto!(matrices[:,:,faces.count],w.multi_prefactor[:,:,face])
                end
            end
        end
        for (step,rp) in ((1,r1),(2,r2))
            for j in nodes
                p[k,j] = u[k,j]+step*w.steps[j]
            end
            flame_residual!(rp,f,p,w;update_transport=true,nodes,faces,probe=true,reuse_thermo=k!=1)
        end
        for j in nodes
            col = (j-1)*B+k
            for jj in max(1,j-1):min(N,j+1), kk in 1:B
                row = (jj-1)*B+kk
                A[4B-1+row-col,col] = (2*(r1[kk,jj]-r[kk,jj])-.5*(r2[kk,jj]-r[kk,jj]))/w.steps[j]
            end
            p[k,j] = u[k,j]
            w.rho[j] = w.base_rho[j]
            @views begin
                copyto!(w.X[:,j],w.base_X[:,j])
                copyto!(w.cp[:,j],w.base_cp[:,j])
                copyto!(w.h[:,j],w.base_h[:,j])
                copyto!(w.source[:,j],w.base_source[:,j])
            end
        end
        @views for (i,face) in enumerate(faces)
            w.conductivity[face] = conductivity[face]
            copyto!(w.flux[:,face],w.base_flux[:,face])
            copyto!(w.thermal_diffusion[:,face],thermal[:,face])
            copyto!(c.density_diffusion[:,face],density_diffusion[:,face])
            if multi
                copyto!(w.multi_prefactor[:,:,face],matrices[:,:,i])
            else
                copyto!(w.diffusion_prefactor[:,face],diffusion[:,face])
            end
        end
    end
    _conservative_flame_fluxes!(c,f,u,w)
    return A
end

function _flame_speed_jacobian!(f,u,w,r,update_transport)
    A = _flame_assembly(w)
    if !update_transport
        _conservative_flame_jacobian!(f,u,w,r) && return A
        return _flame_jacobian(f,u,w,r;analytic=false,update_transport=false)
    elseif f.transport_model === :mixture_averaged && _conservative_flame_jacobian!(f,u,w,r)
        _conservative_mixture_face_jacobian!(A,f,u,w)
        return _flame_transport_probes!(A,f,u,w,r,1:1)
    end
    _flame_matrix_clear!(A,size(u,1))
    return _flame_transport_probes!(A,f,u,w,r,axes(u,1))
end

_flame_raw(w) = w.steady_jacobian
_flame_raw(w::_BlockFlameWorkspace) = w.blocks
_flame_adjoint_solve!(w,pivots,bw,v) = LAPACK.gbtrs!('T',bw,bw,length(v),w.band,pivots,v)
_flame_adjoint_solve!(w::_BlockFlameWorkspace,pivots,bw,v) = _solve_blocks!(w.blocks,'T',v)

function _flame_transpose!(y,A::Matrix{Float64},bw,x)
    fill!(y,0.0)
    @inbounds for j in eachindex(y), i in max(1,j-bw):min(length(x),j+bw)
        y[j] += A[2bw+1+i-j,j]*x[i]
    end
    return y
end
_flame_transpose!(y,A::_CounterflowBlocks,bw,x) = _product_blocks!(y,A,'T',x)

function _flame_speed_adjoint!(w,pivots,rhs)
    B = size(rhs,1)
    bw = 2B-1
    A = _flame_raw(w)
    phi = vec(copy(rhs))
    _flame_adjoint_solve!(w,pivots,bw,phi)
    residual = _flame_transpose!(similar(phi),A,bw,phi)
    residual .-= vec(rhs)
    err = norm(residual,Inf)
    tol = 1e-10*max(norm(rhs,Inf),1.0)
    err <= tol && return phi,err,false

    # Keep the low part of the solution through projection. Only vectors
    # need extra precision. Each correction uses the same Float64 factors.
    accurate_phi = BigFloat.(phi)
    for iteration in 0:3
        hi = Float64.(accurate_phi)
        lo = Float64.(accurate_phi .- hi)
        for j in eachindex(residual)
            s,e = _esr_column_product(A,B,j,hi,lo)
            residual[j] = Float64((BigFloat(rhs[j])-s)-e)
        end
        err = norm(residual,Inf)
        err <= tol && return accurate_phi,err,true
        iteration == 3 && break
        _flame_adjoint_solve!(w,pivots,bw,residual)
        accurate_phi .+= residual
    end
    error("flame speed adjoint residual $err exceeds tolerance $tol")
end

function _flame_speed_projection(f,u,w,phi,falloff_mode)
    gas = f.gas
    reaction = gas.reaction
    kinds = w.conservative.derivatives.reaction_kind
    rows,coefficients = rowvals(reaction.vk),nonzeros(reaction.vk)
    sensitivities = zeros(eltype(phi),reaction.n_reactions)
    # The outlet half-cell reacts. Total enthalpy and the dependent-species
    # constraint have no explicit rate derivative.
    @inbounds for j in 2:size(u,2)
        T = 1000u[1,j]
        factor = _flame_timescale/w.rho[j]
        for k in eachindex(gas.MW)
            w.C[k] = f.pressure/(R*T)*w.X[k,j]
        end
        cache = w.rate_caches[j]
        rates = wdot!(w.source_scratch,reaction,T,w.C,@view(w.entropy[:,j]),
            @view(w.h[:,j]),w.kinetics;get_qdot=true,pressure=f.pressure,temperature_cache=cache)
        for i in eachindex(rates)
            dq = rates[i]
            iszero(dq) && continue
            if falloff_mode !== :overall
                k = kinds[i]
                if k > 0
                    dq *= _esr_falloff_weight(reaction,cache,i,k,w.C,falloff_mode)
                elseif falloff_mode === :low_p
                    continue
                end
            end
            projection = zero(eltype(phi))
            for slot in nzrange(reaction.vk,i)
                k = rows[slot]
                k == f.dependent_species && continue
                projection += phi[k+1,j]*factor*gas.MW[k]*coefficients[slot]
            end
            sensitivities[i] -= projection*dq
        end
    end
    return Float64.(sensitivities)
end

"""
    flame_speed_sensitivities(f::FreeFlame; solver=:auto, update_transport=true,
        falloff_mode=:overall, timing=nothing, adjoint_out=nothing)

Return the logarithmic flame speed derivative for each reaction rate at a
converged conservative free flame on its current grid. Transport derivatives
are included by default. Use `update_transport=false` to freeze coefficients.
`:auto` selects `:block_tridiagonal` for 64 or more equations per node and
`:banded` otherwise. The flame state and its Newton workspace are preserved.

`:overall` scales the net rate. For standard falloff kinetics `:high_p` and
`:low_p` select the individual pressure limits. For other reactions the
high-pressure result equals the overall result and the low-pressure result
is zero. Splitting requires temperature-cached kinetics.

Pass `timing=Ref{Any}()` for timings in seconds, dimensions, solver and
adjoint residual. Pass `adjoint_out=Ref{Any}()` for independent copies of
`phi_u` and `rhs` in state layout, flame speed, solver, residual and refinement
flag. The adjoint solves `J' * vec(phi_u) = vec(rhs)` with `rhs = ∂log(S_u)/∂u`
and retains `BigFloat` precision after refinement. For a parameter θ with
no direct effect on speed, `-dot(phi_u, ∂F/∂θ)` gives `∂log(S_u)/∂θ`.
"""
function flame_speed_sensitivities(f::FreeFlame;
        solver::Symbol=:auto, update_transport::Bool=true, falloff_mode::Symbol=:overall,
        timing::Union{Nothing,Ref}=nothing, adjoint_out::Union{Nothing,Ref}=nothing)
    start = time_ns()
    f.converged || throw(ArgumentError("solve the flame before computing sensitivities"))
    _conservative_flame(f) || throw(ArgumentError("sensitivities require the conservative discretization"))
    solver in (:auto,:banded,:block_tridiagonal) || throw(ArgumentError("unknown solver $solver"))
    falloff_mode in (:overall,:high_p,:low_p) || throw(ArgumentError("unknown falloff mode $falloff_mode"))
    reaction = f.gas.reaction
    if falloff_mode !== :overall && !isempty(reaction.index_falloff) &&
            !isempty(reaction.blowers_masel.reaction_indices)
        throw(ArgumentError("falloff splitting requires temperature-cached kinetics"))
    end
    u,MW = f.state,f.gas.MW
    B,N = size(u)
    method = solver === :auto ? (B >= 64 ? :block_tridiagonal : :banded) : solver
    inverseMW = sum(u[k+1,1]/MW[k] for k in eachindex(MW))
    su = u[B,1]*R*(1000u[1,1])*inverseMW/f.pressure
    isfinite(su) && su > 0 && isfinite(inverseMW) && inverseMW > 0 && u[1,1] > 0 && u[B,1] > 0 ||
        throw(ArgumentError("log speed requires positive finite inlet speed, temperature and density"))
    rhs = zeros(B,N)
    rhs[1,1] = inv(u[1,1])
    for k in eachindex(MW)
        rhs[k+1,1] = inv(MW[k]*inverseMW)
    end
    rhs[B,1] = inv(u[B,1])

    w = FlameWorkspace(f;linear_solver=method)
    jac_start = time_ns()
    r = flame_residual!(similar(u),f,u,w)
    _flame_speed_jacobian!(f,u,w,r,update_transport)
    lu_start = time_ns()
    bw = 2B-1
    _flame_save_steady_jacobian!(w,bw)
    pivots = _flame_factor_direct!(w,bw,length(u))
    solve_start = time_ns()
    phi,err,refined = _flame_speed_adjoint!(w,pivots,rhs)
    proj_start = time_ns()
    sensitivities = _flame_speed_projection(f,u,w,reshape(phi,B,N),falloff_mode)
    stop = time_ns()
    if !isnothing(timing)
        timing[] = (;jac_s=(lu_start-jac_start)*1e-9,lu_s=(solve_start-lu_start)*1e-9,
            solve_s=(proj_start-solve_start)*1e-9,proj_s=(stop-proj_start)*1e-9,
            total_s=(stop-start)*1e-9,adjoint_residual=err,solver=method,n_grid=N,n_eq=B,
            n_reactions=length(sensitivities),refined)
    end
    if !isnothing(adjoint_out)
        adjoint_out[] = (;phi_u=copy(reshape(phi,B,N)),rhs=copy(rhs),flame_speed=Float64(su),
            adjoint_residual=err,solver=method,refined)
    end
    return sensitivities
end
export flame_speed_sensitivities

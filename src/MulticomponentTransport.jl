# Dixon–Lewis multicomponent transport and mixture Soret, following Cantera
# MultiTransport.cpp and MixTransport.cpp
# at 726522be4e2a13454d8415b7ef799d621f665cf3. The translated equations retain
# Cantera's license:
# Copyright (c) 2001-2009, California Institute of Technology. All rights reserved.
# Copyright (c) 2009 Sandia Corporation. Under the terms of Contract
# AC04-94AL85000 with Sandia Corporation, the U.S. Government retains certain
# rights in this software.
# Copyright (c) 2011-2026, Cantera Developers. All rights reserved.
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
# - Redistributions of source code must retain the above copyright notice,
#   this list of conditions and the following disclaimer.
# - Redistributions in binary form must reproduce the above copyright notice,
#   this list of conditions and the following disclaimer in the documentation
#   and/or other materials provided with the distribution.
# - Neither the name of the California Institute of Technology, Sandia
#   Corporation nor the names of other contributors may be used to endorse or
#   promote products derived from this software without specific prior written
#   permission.
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
# ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE
# LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
# CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
# SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
# INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
# CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
# ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
# POSSIBILITY OF SUCH DAMAGE.

"Temperature-independent neutral ideal-gas collision fits and species constants."
struct MultiTransportData
    species_names::Vector{String}
    molecular_weights::Vector{Float64}
    epsilon_over_k::Vector{Float64}
    log_epsilon_ij_over_k::Matrix{Float64}
    rotational_heat_capacity::Vector{Float64}
    rotational_relaxation::Vector{Float64}
    viscosity_poly::Matrix{Float64}
    binary_poly::Array{Float64,3}
    astar_poly::Array{Float64,3}
    bstar_poly::Array{Float64,3}
    cstar_poly::Array{Float64,3}
    gas_constant::Float64
end

function MultiTransportData(path::AbstractString; mechanism=nothing)
    a = npzread(path)
    text(key) = String(vec(UInt8.(a[key])))
    text("format_utf8") == "arrhenius-multicomponent-v1" ||
        throw(ArgumentError("unsupported multicomponent sidecar format"))
    if mechanism !== nothing && haskey(a, "source_sha256_utf8")
        _matches_mechanism_hash(text("source_sha256_utf8"), mechanism) ||
            throw(ArgumentError("multicomponent sidecar does not match mechanism"))
    end
    names = String.(split(text("species_names_utf8"), '\n'))
    n = length(names)
    data = MultiTransportData(names, vec(a["molecular_weights"]),
        vec(a["epsilon_over_k"]), a["log_epsilon_ij_over_k"],
        vec(a["rotational_heat_capacity"]), vec(a["rotational_relaxation"]),
        a["viscosity_poly"], a["binary_poly"], a["astar_poly"],
        a["bstar_poly"], a["cstar_poly"], only(a["gas_constant"]))
    n > 1 || throw(ArgumentError("multicomponent transport requires at least two species"))
    size(data.viscosity_poly) == (5,n) && size(data.binary_poly) == (5,n,n) &&
        all(size(p) == (9,n,n) for p in (data.astar_poly,data.bstar_poly,data.cstar_poly)) ||
        throw(DimensionMismatch("invalid multicomponent polynomial dimensions"))
    all(length(v) == n for v in (data.molecular_weights,data.epsilon_over_k,
        data.rotational_heat_capacity,data.rotational_relaxation)) &&
        size(data.log_epsilon_ij_over_k) == (n,n) ||
        throw(DimensionMismatch("invalid multicomponent species dimensions"))
    all(all(isfinite,a) for a in (data.molecular_weights,data.epsilon_over_k,
        data.rotational_heat_capacity,data.rotational_relaxation,
        data.log_epsilon_ij_over_k,data.viscosity_poly,data.binary_poly,
        data.astar_poly,data.bstar_poly,data.cstar_poly)) &&
        all(>(0),data.molecular_weights) && all(>(0),data.epsilon_over_k) &&
        isfinite(data.gas_constant) && data.gas_constant > 0 ||
        throw(ArgumentError("invalid multicomponent transport constants"))
    return data
end

function MultiTransportData(path::AbstractString, gas::Solution; kwargs...)
    data = MultiTransportData(path; kwargs...)
    data.species_names == gas.species_names || throw(ArgumentError("transport species order mismatch"))
    data.molecular_weights ≈ gas.MW || throw(ArgumentError("transport molecular weights mismatch"))
    return data
end

"Reusable storage. `diffusion` is m²/s; `thermal_diffusion` is kg/(m s); `binary` stores pressure times diffusivity."
mutable struct MultiTransportWorkspace
    X::Vector{Float64}
    viscosity::Vector{Float64}
    binary::Matrix{Float64}
    astar::Matrix{Float64}
    bstar::Matrix{Float64}
    cstar::Matrix{Float64}
    rotational_relaxation::Vector{Float64}
    internal_heat_capacity::Vector{Float64}
    cp_R::Vector{Float64}
    L::Matrix{Float64}
    rhs::Vector{Float64}
    L00::Matrix{Float64}
    diffusion::Matrix{Float64}
    thermal_diffusion::Vector{Float64}
    conductivity::Float64
    L00_inv::Matrix{Float64}
    L01::Matrix{Float64}
    L11::Matrix{Float64}
    L12::Matrix{Float64}
    inv_D::Matrix{Float64}
    M::Matrix{Float64}
    S::Matrix{Float64}
    tmp::Matrix{Float64}
    D22_inv::Vector{Float64}
    rhs1::Vector{Float64}
    rhs2::Vector{Float64}
    a00::Vector{Float64}
    a10::Vector{Float64}
    a01::Vector{Float64}
    cr_zr::Vector{Float64}
    s_xinvD::Vector{Float64}
    inv_mw::Vector{Float64}
    inv_mw_sum::Matrix{Float64}
    cached_mw::Vector{Float64}
    ipiv::Vector{LinearAlgebra.BlasInt}
end

function MultiTransportWorkspace(X,viscosity,binary,astar,bstar,cstar,rotational_relaxation,
        internal_heat_capacity,cp_R,L,rhs,L00,diffusion,thermal_diffusion,conductivity)
    n = length(X)
    return MultiTransportWorkspace(X,viscosity,binary,astar,bstar,cstar,rotational_relaxation,
        internal_heat_capacity,cp_R,L,rhs,L00,diffusion,thermal_diffusion,conductivity,
        zeros(n,n),zeros(n,n),zeros(n,n),zeros(n,n),zeros(n,n),zeros(n,n),zeros(n,n),zeros(n,n),
        zeros(n),zeros(n),zeros(n),zeros(n),zeros(n),zeros(n),zeros(n),zeros(n),zeros(n),
        zeros(n,n),zeros(n),Vector{LinearAlgebra.BlasInt}(undef,n))
end

function MultiTransportWorkspace(data::MultiTransportData)
    n = length(data.molecular_weights)
    return MultiTransportWorkspace(zeros(n),zeros(n),zeros(n,n),zeros(n,n),zeros(n,n),
        zeros(n,n),zeros(n),zeros(n),zeros(n),zeros(3n,3n),zeros(3n),
        zeros(n,n),zeros(n,n),zeros(n),NaN)
end

@inline function _multi_poly(a, i, j, z)
    p = a[end,i,j]
    @inbounds for k in size(a,1)-1:-1:1
        p = p*z + a[k,i,j]
    end
    return p
end
@inline _multi_frot(tr) = 1 + (0.5*pi*sqrt(pi))*sqrt(tr) +
    (0.25*pi*pi+2)*tr + (pi*sqrt(pi))*sqrt(tr)*tr

function _multi_temperature!(w, data, T, cp_R)
    n = length(w.X)
    logT = log(T)
    sqrtT = sqrt(T)
    @inbounds for i in 1:n
        p = data.viscosity_poly[5,i]
        for k in 4:-1:1
            p = p*logT + data.viscosity_poly[k,i]
        end
        w.viscosity[i] = (sqrt(sqrtT)*p)^2
        w.rotational_relaxation[i] = max(1.,data.rotational_relaxation[i]) *
            _multi_frot(data.epsilon_over_k[i]/298) / _multi_frot(data.epsilon_over_k[i]/T)
        w.internal_heat_capacity[i] = cp_R[i] - 2.5
    end
    @inbounds for j in 1:n, i in 1:j
        z = logT - data.log_epsilon_ij_over_k[i,j]
        w.astar[i,j] = w.astar[j,i] = _multi_poly(data.astar_poly,i,j,z)
        w.bstar[i,j] = w.bstar[j,i] = _multi_poly(data.bstar_poly,i,j,z)
        w.cstar[i,j] = w.cstar[j,i] = _multi_poly(data.cstar_poly,i,j,z)
        w.binary[i,j] = w.binary[j,i] = T*sqrtT*_multi_poly(data.binary_poly,i,j,logT)
    end
    @inbounds for i in 1:n
        w.binary[i,i] = 1.2*data.gas_constant*T*w.viscosity[i]*w.astar[i,i]/data.molecular_weights[i]
    end
end

function _multi_molecular_weights!(w, mw)
    if w.cached_mw != mw
        @inbounds for j in eachindex(mw)
            w.inv_mw[j] = inv(mw[j])
            for i in eachindex(mw)
                w.inv_mw_sum[i,j] = inv(mw[i]+mw[j])
            end
        end
        copyto!(w.cached_mw,mw)
    end
end

function _multi_L00!(w, T, mw)
    n = length(w.X)
    x, inv_D, L00 = w.X, w.inv_D, w.L00
    prefactor = 16*T/25
    @inbounds for j in 1:n
        s = 0.0
        for i in 1:n
            inv_D[i,j] = inv(w.binary[i,j])
            i == j || (s += x[i]*inv_D[i,j])
        end
        w.s_xinvD[j] = s
    end
    # This Dixon–Lewis block is a rank-one shift of the diffusion Laplacian.
    # The positive shift vectors remove its constant nullspace for n >= 2.
    @inbounds for j in 1:n
        c = prefactor*x[j]
        for i in 1:n
            L00[i,j] = c*(mw[j]*(w.s_xinvD[i]*w.inv_mw[i])+x[i]*inv_D[i,j])
        end
        L00[j,j] = 0.0
    end
end

function _multi_factor!(A, ipiv)
    _, _, info = LAPACK.getrf!(A,ipiv)
    iszero(info) || throw(SingularException(info))
    return A
end

function _multi_thermal_blocks!(w, data, T)
    n = length(w.X)
    x, mw, inv_D = w.X, data.molecular_weights, w.inv_D
    A, B, C = w.astar, w.bstar, w.cstar
    cr, ci, zr = data.rotational_heat_capacity,w.internal_heat_capacity,w.rotational_relaxation
    L01, L11, L12 = w.L01, w.L11, w.L12
    @inbounds for j in 1:n
        w.cr_zr[j] = cr[j]/zr[j]
    end
    @inbounds for j in 1:n
        mj = mw[j]
        mj2 = mj^2
        xj = x[j]
        c01 = -1.6*T*xj
        c1 = 16*T/25*xj
        c2 = 13.75*mj2
        c4 = 7.5*mj2
        internal = ci[j] > .001
        c12 = internal ? 32*T/(5*pi)*mj*xj*cr[j]/(ci[j]*zr[j]) : 0.0
        s01 = s11 = s12 = coupled22 = 0.0
        for i in 1:n
            mi = mw[i]
            inv_pair = w.inv_mw_sum[i,j]*inv_D[i,j]
            v01 = c01*x[i]*mi*(1.2*C[i,j]-1)*inv_pair
            L01[i,j] = v01
            s01 -= v01

            xt1 = x[i]*inv_pair*w.inv_mw_sum[i,j]
            t2 = 4*mj*A[i,j]*(1+5/(3*pi)*(w.cr_zr[j]+w.cr_zr[i]))
            L11[i,j] = c1*xt1*mi*w.inv_mw[j]*(c2-3*mj2*B[i,j]-t2*mj)
            s11 += xt1*(c4+mi^2*(6.25-3*B[i,j])+t2*mi)

            v12 = c12*A[i,j]*x[i]*inv_pair
            L12[i,j] = v12
            s12 += v12
            i == j || (coupled22 += x[i]*A[i,j]*w.inv_mw[i]*inv_D[i,j])
        end
        L01[j,j] += s01
        L11[j,j] -= s11*c1
        L12[j,j] += s12
        w.rhs1[j] = xj
        if internal
            c1 = 4*T*xj/ci[j]
            c2 = 12*mj*cr[j]/(5*pi*ci[j]*zr[j])
            s = w.s_xinvD[j]+xj*inv_D[j,j]+c2*coupled22
            d22 = -8/pi*mj*xj^2*cr[j]/(ci[j]^2*data.gas_constant*w.viscosity[j]*zr[j])-c1*s
            w.D22_inv[j] = inv(d22)
            w.rhs2[j] = xj*w.D22_inv[j]
        else
            w.D22_inv[j] = 1.0
            w.rhs2[j] = 0.0
        end
    end
end

function _multi_thermal!(w, data, T; has_L00_inv)
    n = length(w.X)
    _multi_thermal_blocks!(w,data,T)
    if has_L00_inv
        mul!(w.M,w.L00_inv,w.L01)
    else
        copyto!(w.M,w.L01)
        LAPACK.getrs!('N',w.L00,w.ipiv,w.M)
    end
    @inbounds for j in 1:n, i in 1:n
        w.tmp[i,j] = w.L12[i,j]*w.D22_inv[j]
    end

    # Eliminate the first and third block rows. The Schur complement is
    # nonsingular whenever the original system is, since both eliminated
    # diagonal blocks are nonsingular.
    copyto!(w.S,w.L11)
    mul!(w.S,w.tmp,transpose(w.L12),-1.0,1.0)
    mul!(w.S,transpose(w.L01),w.M,-1.0,1.0)
    copyto!(w.a10,w.rhs1)
    mul!(w.a10,w.L12,w.rhs2,-1.0,1.0)
    _multi_factor!(w.S,w.ipiv)
    LAPACK.getrs!('N',w.S,w.ipiv,w.a10)

    mul!(w.a00,w.M,w.a10,-1.0,0.0)
    mul!(w.a01,transpose(w.L12),w.a10)
    conductivity = 0.0
    @inbounds for i in 1:n
        xi = w.X[i]
        w.a01[i] = w.rhs2[i]-w.D22_inv[i]*w.a01[i]
        w.rhs[i] = w.a00[i]
        w.rhs[i+n] = w.a10[i]
        w.rhs[i+2n] = w.a01[i]
        conductivity += xi*w.a10[i]
        if w.internal_heat_capacity[i] > .001
            conductivity += xi*w.a01[i]
        end
        w.thermal_diffusion[i] = 1.6/data.gas_constant*data.molecular_weights[i]*xi*w.a00[i]
    end
    return w.conductivity = -4*conductivity
end

function _multicomponent_state!(w::MultiTransportWorkspace,data::MultiTransportData,P,T,X,cp_R)
    n = length(data.molecular_weights)
    length(X) == length(cp_R) == length(w.X) == n || throw(DimensionMismatch("transport species size mismatch"))
    isfinite(P) && P > 0 && isfinite(T) && T > 0 || throw(ArgumentError("positive finite P and T required"))
    all(isfinite,X) && all(x -> x >= 0,X) && isapprox(sum(X),1;atol=1e-10,rtol=1e-10) ||
        throw(ArgumentError("normalized nonnegative mole fractions required"))
    all(isfinite,cp_R) || throw(ArgumentError("finite species heat capacities required"))
    @inbounds for i in 1:n
        w.X[i] = max(X[i],1e-20)
    end
    _multi_temperature!(w,data,T,cp_R)
    _multi_molecular_weights!(w,data.molecular_weights)
    _multi_L00!(w,T,data.molecular_weights)
    _multi_factor!(w.L00,w.ipiv)
    return n
end

"""
    multicomponent_transport!(workspace, data, P, T, X, cp_R)

Compute the Dixon–Lewis multicomponent matrix [m²/s], thermal diffusion
coefficients [kg/(m s)], and conductivity [W/(m K)]. Return conductivity and
store the other results in `workspace.diffusion` and `workspace.thermal_diffusion`.
`cp_R` contains species reference ideal-gas heat capacities divided by R.
Mole fractions must be normalized and nonnegative; zero entries use the same
1e-20 transport floor as Cantera. This floor is not renormalized.
"""
function multicomponent_transport!(w::MultiTransportWorkspace,data::MultiTransportData,P,T,X,cp_R)
    n = _multicomponent_state!(w,data,P,T,X,cp_R)
    fill!(w.L00_inv,0)
    @inbounds for i in 1:n
        w.L00_inv[i,i] = 1
    end
    LAPACK.getrs!('N',w.L00,w.ipiv,w.L00_inv)
    prefactor = 16*T*dot(X,data.molecular_weights)/(25*P)
    @inbounds for j in 1:n
        c = prefactor*w.inv_mw[j]
        for i in 1:n
            w.diffusion[i,j] = c*w.X[i]*(w.L00_inv[i,j]-w.L00_inv[i,i])
        end
    end
    return _multi_thermal!(w,data,T;has_L00_inv=true)
end

function multicomponent_transport!(w::MultiTransportWorkspace,data::MultiTransportData,
                                   gas::Solution,P,T,X)
    gas.species_names == data.species_names || throw(ArgumentError("transport species order mismatch"))
    cal_cp_R!(w.cp_R,gas,T,P,X)
    return multicomponent_transport!(w,data,P,T,X,w.cp_R)
end

"""
    multicomponent_thermal_conductivity!(workspace, data, gas, P, T, X)
    multicomponent_thermal_conductivity!(workspace, data, P, T, X, cp_R)

Return Dixon–Lewis thermal conductivity [W/(m K)] without computing the
multicomponent diffusion matrix. This updates thermal diffusion coefficients
and the thermal workspace; `workspace.diffusion` retains its previous value.
Input requirements are the same as for `multicomponent_transport!`.
"""
function multicomponent_thermal_conductivity!(w::MultiTransportWorkspace,data::MultiTransportData,P,T,X,cp_R)
    _multicomponent_state!(w,data,P,T,X,cp_R)
    return _multi_thermal!(w,data,T;has_L00_inv=false)
end

function multicomponent_thermal_conductivity!(w::MultiTransportWorkspace,data::MultiTransportData,
                                            gas::Solution,P,T,X)
    gas.species_names == data.species_names || throw(ArgumentError("transport species order mismatch"))
    cal_cp_R!(w.cp_R,gas,T,P,X)
    return multicomponent_thermal_conductivity!(w,data,P,T,X,w.cp_R)
end

"""
    multicomponent_fluxes!(flux, workspace, data, P, T, X, grad_X, grad_T)

Return mass fluxes [kg/(m² s)] relative to the mass-averaged velocity, using
already updated transport coefficients. `grad_X` is in 1/m and `grad_T` in K/m.
The Soret contribution is `-thermal_diffusion * grad_T / T`.
"""
function multicomponent_fluxes!(flux,w::MultiTransportWorkspace,data::MultiTransportData,
                                P,T,X,grad_X,grad_T)
    n = length(w.X)
    length(flux) == length(X) == length(grad_X) == n || throw(DimensionMismatch("flux species size mismatch"))
    isfinite(P) && P > 0 && isfinite(T) && T > 0 && isfinite(grad_T) &&
        all(isfinite,grad_X) || throw(ArgumentError("invalid flux state or gradients"))
    mw = data.molecular_weights
    mean_mw = dot(X,mw)
    rho = P*mean_mw/(data.gas_constant*T)
    @inbounds for i in 1:n
        s = 0.
        for j in 1:n
            s += mw[j]*w.diffusion[i,j]*grad_X[j]
        end
        flux[i] = rho*mw[i]/mean_mw^2*s - w.thermal_diffusion[i]*grad_T/T
    end
    return flux
end

export MultiTransportData, MultiTransportWorkspace, multicomponent_transport!, multicomponent_fluxes!
export multicomponent_thermal_conductivity!

"Reusable storage for the separate mixture-averaged Soret model."
struct MixtureThermalDiffusionWorkspace
    X::Vector{Float64}
    Y::Vector{Float64}
    viscosity::Vector{Float64}
    binary::Matrix{Float64}
    phi::Matrix{Float64}
    a::Vector{Float64}
    diffusion::Vector{Float64}
    thermal_diffusion::Vector{Float64}
end

function MixtureThermalDiffusionWorkspace(data::MultiTransportData)
    n=length(data.molecular_weights)
    return MixtureThermalDiffusionWorkspace(zeros(n),zeros(n),zeros(n),zeros(n,n),
        zeros(n,n),zeros(n),zeros(n),zeros(n))
end

"""
    mixture_thermal_diffusion!(workspace, data, P, T, X)

Compute the mixture-averaged Soret coefficients [kg/(m s)], following
Cantera 4 `MixTransport::getThermalDiffCoeffs`. Return the updated vector
`workspace.thermal_diffusion`. These are distinct from multicomponent Soret
coefficients; their mass-flux contribution is `-DT * grad_T / T` for either
mole- or mass-gradient mixture diffusion. Requires the collision sidecar,
but no species heat capacities or coupled multicomponent matrix solve.
"""
function mixture_thermal_diffusion!(w::MixtureThermalDiffusionWorkspace,
                                    data::MultiTransportData,P,T,X)
    return _mixture_thermal_diffusion!(w,data,P,T,X)
end

function _mixture_thermal_diffusion!(w,data,P,T,X,mu_scale=nothing)
    n=length(data.molecular_weights)
    length(X) == length(w.X) == n || throw(DimensionMismatch("transport species size mismatch"))
    isfinite(P) && P>0 && isfinite(T) && T>0 || throw(ArgumentError("positive finite P and T required"))
    all(isfinite,X) && all(x -> x>=0,X) && isapprox(sum(X),1;atol=1e-10,rtol=1e-10) ||
        throw(ArgumentError("normalized nonnegative mole fractions required"))
    mw=data.molecular_weights
    mmw=dot(X,mw)
    logT=log(T); sqrtT=sqrt(T)
    @inbounds for k in 1:n
        w.X[k]=max(1e-20,X[k])
        w.Y[k]=X[k]*mw[k]/mmw
        p=data.viscosity_poly[5,k]
        for i in 4:-1:1
            p=p*logT+data.viscosity_poly[i,k]
        end
        w.viscosity[k]=(sqrt(sqrtT)*p)^2
        isnothing(mu_scale) || (w.viscosity[k]*=mu_scale[k])
        w.thermal_diffusion[k]=0
    end
    @inbounds for j in 1:n, k in j:n
        vr=w.viscosity[k]/w.viscosity[j]
        wr=mw[j]/mw[k]
        factor=1+sqrt(vr)*sqrt(sqrt(wr))
        w.phi[k,j]=factor^2/(sqrt(8)*sqrt(1+mw[k]/mw[j]))
        w.phi[j,k]=w.phi[k,j]/(vr*wr)
        w.binary[k,j]=w.binary[j,k]=T*sqrtT*_multi_poly(data.binary_poly,k,j,logT)
    end
    @inbounds for k in 1:n
        if w.Y[k]<1e-20
            w.a[k]=0
            continue
        end
        s=0.
        for j in 1:n
            j==k && continue
            s+=w.X[j]*w.phi[k,j]
        end
        w.a[k]=(15/4)*w.viscosity[k]/mw[k]/(1+1.065*s/w.X[k])
    end
    @inbounds for k in 1:n-1, j in k+1:n
        z=logT-data.log_epsilon_ij_over_k[k,j]
        Cstar=_multi_poly(data.cstar_poly,k,j,z)
        dt_T=(1.2*Cstar-1)/(w.binary[k,j]/P)/(mw[k]+mw[j])
        delta=dt_T*(w.Y[k]*w.a[j]-w.Y[j]*w.a[k])
        w.thermal_diffusion[k]+=delta
        w.thermal_diffusion[j]-=delta
    end
    norm=0.
    @inbounds for k in 1:n
        s=0.
        for j in 1:n
            j==k && continue
            s+=w.X[j]/w.binary[j,k]
        end
        w.diffusion[k]=s<=0 ? w.binary[k,k]/P : (mmw-w.X[k]*mw[k])/(P*mmw*s)
        w.thermal_diffusion[k]*=w.diffusion[k]*mw[k]*mmw
        norm+=w.thermal_diffusion[k]
    end
    @inbounds for k in 1:n
        w.thermal_diffusion[k]-=w.Y[k]*norm
    end
    return w.thermal_diffusion
end

export MixtureThermalDiffusionWorkspace, mixture_thermal_diffusion!

# Evaluate H * Diagonal(v) * phi, the only nonlocal contraction in the
# composition derivative of MixTransport Soret. A dense product would cost
# O(n^3). Wilke's phi[i,m] is (1+t[i]/t[m])^2 * sqrt(M[m]/8/(M[i]+M[m])).
# Group columns by the binary exponent of M[m]. Within an octave the Taylor
# expansion of the last inverse square root has |(M[m]-c)/(M[i]+c)| <= 1/3.
# Its 36-term truncation is below Float64 roundoff. The number of octaves and
# number of contractions per octave are bounded independently of species count.
function _soret_wilke_product!(out,H,v,w,mw)
    n=length(mw)
    groups=Dict{Int,Vector{Int}}()
    for m in eachindex(mw)
        push!(get!(Vector{Int},groups,exponent(mw[m])),m)
    end
    t=sqrt.(w.viscosity)./sqrt.(sqrt.(mw))
    terms=zeros(n,3); moments=similar(terms)
    for group in values(groups)
        if length(group)<=108
            for m in group
                @views terms[:,1] .= v .* w.phi[:,m]
                @views mul!(out[:,m],H,terms[:,1])
            end
            continue
        end
        lo,hi=extrema(m->mw[m],group)
        center=(lo+hi)/2
        # Scale the polynomial variable to [-1,1] to keep powers bounded.
        halfwidth=(hi-lo)/2
        ratio=halfwidth./(mw .+ center)
        @views terms[:,1] .= v ./ sqrt.(mw .+ center)
        @views terms[:,2] .= terms[:,1] .* t
        @views terms[:,3] .= terms[:,2] .* t
        for m in group
            fill!(@view(out[:,m]),0.0)
        end
        for l in 0:(hi==lo ? 0 : 35)
            mul!(moments,H,terms)
            for m in group
                scale=sqrt(mw[m]/8)*(iszero(l) ? 1.0 : ((mw[m]-center)/halfwidth)^l)
                @inbounds for k in 1:n
                    out[k,m]+=scale*(moments[k,1]+2moments[k,2]/t[m]+moments[k,3]/t[m]^2)
                end
            end
            @. terms *= (-(2l+1)/(2l+2))*ratio
        end
    end
    return out
end

# Differentiate the same pair kernel as mixture_thermal_diffusion!. With
# symmetric pair weights H and zero diagonal the unscaled Soret numerator is
# Y .* (H*a) - a .* (H*Y). Keep all dense scratch local to a single face.
function _mixture_soret_derivatives!(out,H,product,w,data,P,T,X,mu_scale=nothing)
    _mixture_thermal_diffusion!(w,data,P,T,X,mu_scale)
    mw=data.molecular_weights; n=length(mw); mass=dot(mw,X)
    logT=log(T)
    @inbounds for k in 1:n
        H[k,k]=0.0
        for j in k+1:n
            cstar=_multi_poly(data.cstar_poly,k,j,logT-data.log_epsilon_ij_over_k[k,j])
            H[k,j]=H[j,k]=(1.2cstar-1)*P/(w.binary[k,j]*(mw[k]+mw[j]))
        end
    end
    # da[k]/dX[m] = own[k] * delta[k,m] - v[k] * phi[k,m].
    own=zeros(n); v=zeros(n); inverse_diff=zeros(n)
    @inbounds for k in 1:n
        s=0.0
        for j in 1:n
            j==k && continue
            s+=w.X[j]*w.phi[k,j]
            inverse_diff[k]+=w.X[j]/w.binary[j,k]
        end
        denom=w.X[k]+1.065s
        v[k]=1.065w.a[k]/denom
        if w.Y[k]>=1e-20 || iszero(X[k])
            own[k]=((15/4)*w.viscosity[k]/mw[k]-w.a[k])/denom+v[k]*w.phi[k,k]
        end
    end
    _soret_wilke_product!(product,H,v,w,mw)
    Ha=H*w.a; HY=H*w.Y
    b=w.Y.*Ha.-w.a.*HY
    total=sum(k->b[k]*w.diffusion[k]*mw[k]*mass,1:n)
    @inbounds for m in 1:n
        column_sum=0.0
        active=X[m]>=1e-20 || iszero(X[m])
        for k in 1:n
            same=k==m
            dY=mw[m]/mass*(same-w.Y[k])
            da=active ? (same ? own[k] : 0.0)-v[k]*w.phi[k,m] : 0.0
            Hda=active ? H[k,m]*own[m]-product[k,m] : 0.0
            db=dY*Ha[k]+w.Y[k]*Hda-
                da*HY[k]-w.a[k]*mw[m]/mass*(H[k,m]-HY[k])
            s=inverse_diff[k]; D=w.diffusion[k]
            dD=((w.X[k]*mw[k]*mw[m]/mass^2-(same && active ? mw[k]/mass : 0.0))/P-
                (!same && active ? D/w.binary[m,k] : 0.0))/s
            raw=mw[k]*(mass*(D*db+b[k]*dD)+b[k]*D*mw[m])
            column_sum+=raw
            out[k,m]=raw-dY*total
        end
        for k in 1:n
            out[k,m]-=w.Y[k]*column_sum
        end
    end
    return out
end

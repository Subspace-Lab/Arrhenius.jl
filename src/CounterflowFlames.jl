# Governing equations and boundary discretization:
# https://cantera.org/dev/reference/onedim/governing-equations.html
# Flow1D.cpp, Boundary1D.cpp and CounterflowDiffusionFlame.set_initial_guess
# at Cantera commit 726522be4e2a13454d8415b7ef799d621f665cf3.
"Axisymmetric opposed fuel/oxidizer jets with optional optically thin gas radiation."
mutable struct CounterflowDiffusionFlame{G<:Solution}
    gas::G
    grid::Vector{Float64}
    pressure::Float64
    fuel_temperature::Float64
    oxidizer_temperature::Float64
    fuel_Y::Vector{Float64}
    oxidizer_Y::Vector{Float64}
    fuel_mass_flux::Float64
    oxidizer_mass_flux::Float64
    state::Matrix{Float64}
    anchor::Int
    dependent_species::Int
    converged::Bool
    transport_model::Symbol
    soret_enabled::Bool
    multicomponent_data::Union{Nothing,MultiTransportData}
    flux_gradient_basis::Symbol
    fixed_temperature::Vector{Float64}
    radiation_enabled::Bool
    boundary_emissivities::Tuple{Float64,Float64}
    # (left_z, left_T, right_z, right_T) when two-point control is enabled.
    control_points::Union{Nothing,NTuple{4,Float64}}
    # (z, T, mode, ratio, side) when one-point control is enabled.
    one_point_control::Union{Nothing,NamedTuple{(:z,:T,:mode,:ratio,:side),Tuple{Float64,Float64,Symbol,Float64,Symbol}}}
    transport_scales::Union{Nothing,NamedTuple{(:D,:lambda,:mu),NTuple{3,Vector{Float64}}}}
end

CounterflowDiffusionFlame(args::Vararg{Any,22}) = CounterflowDiffusionFlame(args...,nothing)
_flame_transport_scales(f::CounterflowDiffusionFlame) = f.transport_scales

_has_two_point_control(f) = !isnothing(f.control_points)
_has_one_point_control(f) = false
_has_one_point_control(f::CounterflowDiffusionFlame) = !isnothing(f.one_point_control)
_has_control(f) = _has_two_point_control(f) || _has_one_point_control(f)
const _coupled_flux_modes = (:equal_velocity, :equal_momentum, :fixed_ratio)
_has_aux_flux_row(f) = _has_two_point_control(f) ||
    (_has_one_point_control(f) && f.one_point_control.mode in _coupled_flux_modes)

# Scales only condition the algebraic system; physical values are returned below.
const _counterflow_Vscale = 100.0
const _counterflow_Lscale = 10000.0
const _COUNTERFLOW_INITIAL_TIME_STEP = 1.0e-5
const _COUNTERFLOW_TIME_STEPS_BETWEEN_STEADY = 10
const _COUNTERFLOW_FD_INITIAL_TIME_STEP = 1.0e-6
const _COUNTERFLOW_FD_NEWTON_MAXITERS = 45
const _COUNTERFLOW_FD_TRANSIENT_NEWTON_MAXITERS = 100
_flame_refine_threshold(f::CounterflowDiffusionFlame,k) =
    k == 1 ? sqrt(eps(Float64))/1000 :
    k == size(f.state,1)-2 ? sqrt(eps(Float64))/_counterflow_Vscale : sqrt(eps(Float64))
_flame_refine_active(f::CounterflowDiffusionFlame,k) =
    k != size(f.state,1)-1 && (!_has_aux_flux_row(f) || k != f.gas.n_species+2)
function _flame_refine_protect!(keep,f::CounterflowDiffusionFlame)
    _has_control(f) || return nothing
    coordinates = _has_one_point_control(f) ? (f.one_point_control.z,) :
        (f.control_points[1], f.control_points[3])
    for z in coordinates
        j=findfirst(==(z),f.grid)
        isnothing(j) && throw(ArgumentError("control coordinate must remain on the grid"))
        keep[j]=1
    end
    nothing
end
const _counterflow_stefan_boltzmann = 2*pi^5*(1.380649e-23)^4 /
    (15*(6.62607015e-34)^3*(299792458.)^2)
_counterflow_erf(x) = ccall((:erf,Base.Math.libm),Float64,(Float64,),x)

"""
    CounterflowDiffusionFlame(gas; fuel, oxidizer, mdot_fuel, mdot_oxidizer,
                             T_fuel=300, T_oxidizer=300, P=one_atm, width=.02)

Construct a native axisymmetric counterflow diffusion flame. Both inlet mass
fluxes are positive magnitudes [kg/(m² s)], directed into the domain. The axial
velocity is positive at the fuel inlet and negative at the oxidizer inlet.
Initialization uses a native stoichiometric HP equilibrium and an error-function
mixing layer. Supports mixture-averaged and multicomponent neutral ideal-gas
transport (with optional Soret diffusion via `set_transport!`), and optional gray
optically thin H2O/CO2 radiation (`radiation=true`).
"""
function CounterflowDiffusionFlame(gas::Solution; fuel,oxidizer,mdot_fuel,mdot_oxidizer,
        T_fuel=300.,T_oxidizer=300.,P=one_atm,width=.02,grid=nothing,
        radiation=false,boundary_emissivities=(0.,0.))
    all(x->isfinite(x)&&x>0,(P,mdot_fuel,mdot_oxidizer,width)) ||
        throw(ArgumentError("positive finite pressure, width and inlet mass fluxes required"))
    all(x->isfinite(x)&&200<=x<=6000,(T_fuel,T_oxidizer)) ||
        throw(ArgumentError("inlet temperatures must lie in 200–6000 K"))
    gas.trans.poly_order == 5 || throw(ArgumentError("native transport sidecar required"))
    gas.thermo isa IdealGasThermo || throw(ArgumentError("counterflow requires ideal-gas thermodynamics"))
    z=isnothing(grid) ? width.*[0,.2,.4,.6,.8,1] : Float64.(grid)
    length(z)>=5 && all(isfinite,z) && all(>(0),diff(z)) ||
        throw(ArgumentError("at least five increasing grid points required"))
    xf=mole_fractions(gas,fuel); xo=mole_fractions(gas,oxidizer)
    yf=xf.*gas.MW./dot(xf,gas.MW); yo=xo.*gas.MW./dot(xo,gas.MW)
    demand=_oxygen_demand(gas)
    df=dot(demand,yf./gas.MW); dox=dot(demand,yo./gas.MW)
    df>0 && dox<0 || throw(ArgumentError("reactive fuel and oxygen-bearing oxidizer required"))
    zst=-dox/(df-dox)
    yst=zst.*yf.+(1-zst).*yo
    xst=mole_fractions(gas,yst;basis=:mass)
    eq=equilibrate(gas;T=.5*(T_fuel+T_oxidizer),P,X=xst,mode=:HP)
    rhof=P*dot(xf,gas.MW)/(R*T_fuel); rhoo=P*dot(xo,gas.MW)/(R*T_oxidizer)
    uf=mdot_fuel/rhof; uo=mdot_oxidizer/rhoo
    width=z[end]-z[1]
    strain=(uf+uo)/width
    curvature=-.5*(rhof+rhoo)*strain^2
    stagnation=sqrt(mdot_fuel*uf)*width/(sqrt(mdot_fuel*uf)+sqrt(mdot_oxidizer*uo))
    transport=TransportWorkspace(gas)
    mixture_transport!(transport,gas,P,eq.T,eq.X)
    ioxygen=findfirst(s->lowercase(s)=="o2",gas.species_names)
    isnothing(ioxygen) && throw(ArgumentError("O2 species required for mixing-layer initialization"))
    mixing_scale=sqrt(strain/(2*transport.diffusion[ioxygen]))
    n=gas.n_species
    state=zeros(n+4,length(z))
    for j in eachindex(z)
        x=z[j]-z[1]; fraction=x/width
        Z=.5*(1-_counterflow_erf(mixing_scale*(x-stagnation)))
        if Z>zst
            blend=(Z-zst)/(1-zst)
            Y=eq.Y.+blend.*(yf.-eq.Y)
            T=eq.T+blend*(T_fuel-eq.T)
        else
            blend=Z/zst
            Y=yo.+blend.*(eq.Y.-yo)
            T=T_oxidizer+blend*(eq.T-T_oxidizer)
        end
        state[1,j]=T/1000
        state[2:n+1,j]=Y
        spread=x<stagnation ? strain*x/stagnation : strain*(width-x)/(width-stagnation)
        state[n+2,j]=spread/_counterflow_Vscale
        state[n+3,j]=curvature/_counterflow_Lscale
        rho=P/(R*T*sum(Y./gas.MW))
        state[end,j]=rho*((1-fraction)*uf-fraction*uo)
    end
    state[1,1]=T_fuel/1000; state[1,end]=T_oxidizer/1000
    # Cantera's guess endpoints hold the inlet velocities (linear velocity
    # profile); in the stored mass-flux unknown that is rho*u with the local
    # blended-state density, not the exact inlet mass flux.
    state[end,1]=uf*P/(R*T_fuel*sum(state[2:n+1,1]./gas.MW))
    state[end,end]=-uo*P/(R*T_oxidizer*sum(state[2:n+1,end]./gas.MW))
    flame=CounterflowDiffusionFlame(gas,z,Float64(P),Float64(T_fuel),Float64(T_oxidizer),
        yf,yo,Float64(mdot_fuel),Float64(mdot_oxidizer),state,1,argmax(yst),false,
        :mixture_averaged,false,nothing,:mole,Float64[],false,(0.,0.),nothing,nothing)
    return set_radiation!(flame,radiation;boundary_emissivities)
end

"""
    set_radiation!(flame, enabled=true; boundary_emissivities=(0,0))

Enable or disable the gray optically thin H2O/CO2 radiation model. Emissivities
of the fuel and oxidizer boundaries must lie in [0,1]. The current solution is
retained for continuation; call `solve!(flame; refine_grid=false)` to repeat the
official nonradiating-to-radiating calculation on the same grid.
"""
function set_radiation!(f::CounterflowDiffusionFlame,enabled::Bool=true;
        boundary_emissivities=f.boundary_emissivities)
    length(boundary_emissivities)==2 && all(e->isfinite(e)&&0<=e<=1,boundary_emissivities) ||
        throw(ArgumentError("two boundary emissivities in [0,1] required"))
    f.radiation_enabled=enabled
    f.boundary_emissivities=(Float64(boundary_emissivities[1]),Float64(boundary_emissivities[2]))
    f.converged=false
    return f
end

function _validate_counterflow_transport(gas::Solution,model,data,soret,flux_gradient_basis)
    model_sym=Symbol(replace(String(model),"-"=>"_"))
    model_sym in (:mixture_averaged,:multicomponent) ||
        throw(ArgumentError("unknown flame transport model"))
    basis_sym=Symbol(flux_gradient_basis)
    basis_sym in (:mole,:mass) ||
        throw(ArgumentError("flux gradient basis must be :mole or :mass"))
    soret isa Bool || throw(ArgumentError("soret must be true or false"))
    data===nothing || data isa MultiTransportData ||
        throw(ArgumentError("transport data must be MultiTransportData or nothing"))
    if model_sym==:multicomponent || soret
        data isa MultiTransportData ||
            throw(ArgumentError("multicomponent transport requires MultiTransportData"))
        data.species_names==gas.species_names && data.molecular_weights≈gas.MW ||
            throw(ArgumentError("multicomponent data must match the flame mechanism"))
    end
    return model_sym,basis_sym
end

function _validate_counterflow_transport_scales(gas,model,s)
    isnothing(s) && return nothing
    model === :mixture_averaged ||
        throw(ArgumentError("transport_scales requires mixture-averaged transport"))
    s isa NamedTuple && length(s)==3 && all(k->haskey(s,k),(:D,:lambda,:mu)) ||
        throw(ArgumentError("transport_scales must have exactly the fields D, lambda and mu"))
    function validated(v)
        v isa AbstractVector{<:Real} && length(v)==gas.n_species && !any(x->x isa Bool,v) ||
            throw(ArgumentError("each transport scale must be a real vector in species order"))
        values=Float64.(collect(v))
        all(x->isfinite(x) && x>0,values) ||
            throw(ArgumentError("transport scales must be finite and positive"))
        return values
    end
    return (D=validated(s.D),lambda=validated(s.lambda),mu=validated(s.mu))
end

"""
    set_transport!(flame::CounterflowDiffusionFlame, model;
                   data=flame.multicomponent_data, soret=false,
                   flux_gradient_basis=flame.flux_gradient_basis,
                   transport_scales=flame.transport_scales)

Select `:mixture_averaged` or `:multicomponent` transport, optional Soret
thermal diffusion (`soret=true`), and `:mole` or `:mass` diffusion-flux
gradients on a counterflow diffusion flame (and, via forwarding, on
`CounterflowPremixedFlame`, `CounterflowTwinPremixedFlame`, and `ImpingingJet`;
`CatalyticImpingingJet` currently accepts only mixture-averaged, non-Soret,
mole-basis transport). Multicomponent transport or Soret diffusion requires
matching `MultiTransportData`. Invalid arguments leave `flame` unchanged. On
success, invalidates cached Jacobians and retains the current solution for
continuation.

For mixture-averaged counterflow, pass `transport_scales=(D=d, lambda=l, mu=m)`
with positive finite vectors in mechanism species order. The flame copies the
vectors. `D` multiplies ordinary diffusivities before mass-flux correction and
leaves Soret diffusion unchanged. `lambda` and `mu` multiply species conductivity
and viscosity before mixing, including viscosity in the Soret model. Scales
persist across basis and Soret changes. Pass `transport_scales=nothing` to
clear them, including when switching to multicomponent transport. Catalytic
jets do not support scaling.
"""
function set_transport!(f::CounterflowDiffusionFlame,model;
        data=f.multicomponent_data,soret=false,
        flux_gradient_basis=f.flux_gradient_basis,transport_scales=f.transport_scales)
    model_sym,basis_sym=_validate_counterflow_transport(f.gas,model,data,soret,flux_gradient_basis)
    scales=_validate_counterflow_transport_scales(f.gas,model_sym,transport_scales)
    f.transport_scales=scales
    f.transport_model,f.soret_enabled,f.multicomponent_data=model_sym,soret,data
    f.flux_gradient_basis=basis_sym
    _invalidate_counterflow_jacobian!(f)
    f.converged=false
    return f
end

# Nearest grid point to the first (fromleft=true) or last crossing of target.
function _counterflow_crossing(T,z,target,fromleft;exact=false)
    N=length(z)
    for j in (fromleft ? (1:N-1) : (N-1:-1:1))
        a=T[j]-target; b=T[j+1]-target
        if a*b<0 || (exact && (a==0 || b==0))  # Cantera Sim1D uses strict crossings
            return fromleft ? (abs(a)<abs(b) ? j : j+1) : (abs(b)<abs(a) ? j+1 : j)
        end
    end
    return nothing
end

"""
    set_two_point_control!(flame; temperature, decrement=0)

Enable two-point temperature control: fixes the temperature [K] at the interior
grid points nearest the first (fuel side) and last (oxidizer side) crossing of
`temperature`, recording the actual selected grid temperatures minus `decrement`
[K]. A positive oxidizer mass-flux auxiliary row [kg/(m² s)] is inserted before
the spread-rate row on first enable; the inlet mass fluxes become unknowns.
`temperature` must lie in 200–6000 K and exceed both inlet temperatures.
"""
function set_two_point_control!(f::CounterflowDiffusionFlame;temperature,decrement=0.)
    _has_one_point_control(f) && throw(ArgumentError("disable one-point control before enabling two-point control"))
    isempty(f.fixed_temperature) || throw(ArgumentError("two-point control conflicts with fixed_temperature"))
    isfinite(temperature) && 200<=temperature<=6000 ||
        throw(ArgumentError("control temperature must lie in 200–6000 K"))
    isfinite(decrement) && decrement>=0 ||
        throw(ArgumentError("nonnegative finite decrement required"))
    temperature>f.fuel_temperature && temperature>f.oxidizer_temperature ||
        throw(ArgumentError("control temperature must exceed both inlet temperatures"))
    T=1000 .* vec(f.state[1,:]); z=f.grid; N=length(z)
    jl=_counterflow_crossing(T,z,temperature,true)
    jr=_counterflow_crossing(T,z,temperature,false)
    (!isnothing(jl) && !isnothing(jr) && 2<=jl && jl<jr && jr<=N-1) ||
        throw(ArgumentError("two distinct interior control crossings required"))
    left_T,right_T=T[jl]-decrement,T[jr]-decrement
    200<=left_T<=6000 && 200<=right_T<=6000 &&
        left_T>f.fuel_temperature && right_T>f.oxidizer_temperature ||
        throw(ArgumentError("decrement must leave control temperatures above their inlets and within 200–6000 K"))
    n=f.gas.n_species
    if isnothing(f.control_points)
        f.state=vcat(f.state[1:n+1,:],fill(f.oxidizer_mass_flux,1,N),f.state[n+2:end,:])
    end
    f.control_points=(z[jl],left_T,z[jr],right_T)
    f.converged=false
    return f
end

"""
    disable_two_point_control!(flame)

Remove the auxiliary mass-flux row, store the current axial mass-flux endpoints
[kg/(m² s)] as the inlet fluxes and restore inlet-flux boundary conditions.
Enable/disable without solving reproduces the initial state bit-exactly.
"""
function disable_two_point_control!(f::CounterflowDiffusionFlame)
    isnothing(f.control_points) && return f
    n=f.gas.n_species
    f.fuel_mass_flux=f.state[end,1]
    f.oxidizer_mass_flux=-f.state[end,end]
    f.state=f.state[[1:n+1;n+3:n+5],:]
    f.control_points=nothing
    f.converged=false
    return f
end

"""
    set_one_point_control!(f; temperature, side, mode, decrement=0, flux_ratio=nothing)

Pin the temperature at the interior grid node nearest a crossing from the
selected inlet. The target is the node temperature minus the signed decrement
in kelvin. Use :fixed_fuel or :fixed_oxidizer to hold one inlet mass flux fixed.
The coupled modes are :equal_velocity, :equal_momentum (the default for opposed
inlets), and :fixed_ratio. Only :fixed_ratio accepts flux_ratio, the ratio of
oxidizer to fuel mass flux, which defaults to their current ratio. The solve!
keyword ratio controls grid refinement.

The default side is :oxidizer with :fixed_fuel and :fuel otherwise. A twin
flame requires :fixed_oxidizer and accepts :fuel or :symmetry. For :symmetry,
omitting temperature uses the current endpoint temperature before subtracting
decrement. A zero decrement in that case pins the existing endpoint value.
"""
set_one_point_control!(f::CounterflowDiffusionFlame;kwargs...) = _set_one_point_control!(f;kwargs...)

function _one_point_reservoir_ratio(f, mode)
    rho_f = _flame_density(f, f.fuel_temperature, f.fuel_Y).density
    rho_o = _flame_density(f, f.oxidizer_temperature, f.oxidizer_Y).density
    return mode === :equal_velocity ? rho_o/rho_f : sqrt(rho_o/rho_f)
end

function _set_one_point_control!(f; temperature=nothing, side=nothing, mode=nothing,
        decrement=0., flux_ratio=nothing)
    _has_two_point_control(f) && throw(ArgumentError("disable two-point control before enabling one-point control"))
    isempty(f.fixed_temperature) || throw(ArgumentError("one-point control conflicts with fixed_temperature"))
    twin = f isa CounterflowTwinPremixedFlame
    isnothing(mode) && (mode = twin ? :fixed_oxidizer : :equal_momentum)
    mode in (:fixed_fuel, :fixed_oxidizer, _coupled_flux_modes...) ||
        throw(ArgumentError("unknown one-point control mode $mode"))
    twin && mode !== :fixed_oxidizer && throw(ArgumentError("twin flames require :fixed_oxidizer control"))
    isnothing(side) && (side = mode === :fixed_fuel ? :oxidizer : :fuel)
    side in (twin ? (:fuel, :symmetry) : (:fuel, :oxidizer)) ||
        throw(ArgumentError("invalid one-point control side $side for $(typeof(f))"))
    decrement isa Real && isfinite(decrement) || throw(ArgumentError("finite temperature decrement required"))
    inlet_T = side === :oxidizer ? f.oxidizer_temperature : f.fuel_temperature
    T = 1000 .* @view(f.state[1,:])
    if side === :symmetry
        jc = length(f.grid)
        temperature === nothing || (temperature isa Real && isfinite(temperature)) ||
            throw(ArgumentError("finite symmetry temperature required"))
        target_T = Float64((isnothing(temperature) ? T[end] : temperature) - decrement)
    else
        temperature isa Real && 200 <= temperature <= 6000 && temperature > inlet_T ||
            throw(ArgumentError("crossing temperature must exceed the selected inlet temperature and lie in 200–6000 K"))
        jc = _counterflow_crossing(T, f.grid, temperature, side === :fuel; exact=true)
        !isnothing(jc) && 1 < jc < length(f.grid) ||
            throw(ArgumentError("an interior control crossing is required"))
        target_T = Float64(T[jc] - decrement)
    end
    200 <= target_T <= 6000 && target_T > inlet_T ||
        throw(ArgumentError("target must exceed the selected inlet temperature and lie in 200–6000 K"))
    isnothing(flux_ratio) || mode === :fixed_ratio ||
        throw(ArgumentError("flux_ratio is only used with :fixed_ratio"))
    ratio = if mode === :fixed_ratio
        value = isnothing(flux_ratio) ? f.oxidizer_mass_flux/f.fuel_mass_flux : flux_ratio
        value isa Real && isfinite(Float64(value)) && Float64(value) > 0 ||
            throw(ArgumentError("positive finite flux_ratio required"))
        Float64(value)
    elseif mode in (:equal_velocity, :equal_momentum)
        _one_point_reservoir_ratio(f, mode)
    else
        0.
    end
    n = f.gas.n_species
    coupled = mode in _coupled_flux_modes
    if coupled && !_has_aux_flux_row(f)
        f.state = vcat(f.state[1:n+1,:], fill(f.oxidizer_mass_flux, 1, length(f.grid)), f.state[n+2:end,:])
    elseif !coupled && _has_aux_flux_row(f)
        f.state = f.state[[1:n+1;n+3:n+5],:]
    end
    f.one_point_control = (z=f.grid[jc], T=target_T, mode=mode, ratio=ratio, side=side)
    # The steady-solve fingerprint covers the layout and control coefficients.
    # Changing only the temperature target can reuse the existing factors.
    f.converged = false
    return f
end

_one_point_storage(f::CounterflowDiffusionFlame) = f

function _store_one_point_fluxes!(f)
    mode = f.one_point_control.mode
    mode === :fixed_fuel || (f.fuel_mass_flux = f.state[end,1])
    if _has_aux_flux_row(f)
        f.oxidizer_mass_flux = f.state[f.gas.n_species+2,end]
    elseif mode !== :fixed_oxidizer
        f.oxidizer_mass_flux = -f.state[end,end]
    end
    return f
end

"Restore the inlet-flux boundary conditions using the current one-point solution."
disable_one_point_control!(f::CounterflowDiffusionFlame) = _disable_one_point_control!(f)
function _disable_one_point_control!(f)
    _has_one_point_control(f) || return f
    f.converged && _store_one_point_fluxes!(f)
    if _has_aux_flux_row(f)
        n = f.gas.n_species
        f.state = f.state[[1:n+1;n+3:n+5],:]
    end
    f.one_point_control = nothing
    _invalidate_counterflow_jacobian!(_one_point_storage(f))
    f.converged = false
    return f
end

function _one_point_grid_index(f)
    one = f.one_point_control
    jc = findfirst(==(one.z), f.grid)
    valid = !isnothing(jc) && (one.side === :symmetry ? jc == length(f.grid) : 1 < jc < length(f.grid))
    valid || throw(ArgumentError("one-point control coordinate must remain on the grid on the selected side"))
    return jc
end

function _validate_one_point_grid(f)
    isempty(f.fixed_temperature) || throw(ArgumentError("one-point control conflicts with fixed_temperature"))
    one = f.one_point_control
    one.side === :symmetry && !(f isa CounterflowTwinPremixedFlame) &&
        throw(ArgumentError("symmetry-plane control requires a twin premixed flame"))
    if one.mode in (:equal_velocity, :equal_momentum)
        _one_point_reservoir_ratio(f, one.mode) == one.ratio ||
            throw(ArgumentError("inlet density ratio changed; set one-point control again"))
    end
    return _one_point_grid_index(f)
end

# A small absolute boundary residual need not give the requested ratio at low flux.
function _one_point_coupling_converged(f, u)
    _has_one_point_control(f) || return true
    one = f.one_point_control
    one.mode in _coupled_flux_modes || return true
    m1, qN = u[end,1], u[f.gas.n_species+2,end]
    actual = qN/m1
    isfinite(m1) && m1 > 0 && isfinite(qN) && qN > 0 && isfinite(actual) && actual > 0 || return false
    if one.mode === :equal_momentum
        return abs(actual^2 - one.ratio^2) <= 1e-12 * max(1., one.ratio^2)
    end
    return abs(actual - one.ratio) <= 1e-12 * max(1., abs(one.ratio))
end

@inline function _counterflow_planck_polynomial(T,coefficients)
    t=1000/T
    value=0.
    @inbounds for n in 0:5
        value+=coefficients[n+1]*t^n
    end
    return value/one_atm
end

# Liu–Rogg gray optically thin approximation, with RADCAL/TNF Planck fits.
# Same coefficients and sign convention as Cantera Flow1D::computeRadiation.
function _counterflow_radiation!(loss,absorption,f,u,X;nodes=axes(u,2))
    if nodes === axes(u,2)
        fill!(loss,0); fill!(absorption,0)
    end
    f.radiation_enabled || return
    ico2=findfirst(==("CO2"),f.gas.species_names)
    ih2o=findfirst(==("H2O"),f.gas.species_names)
    cco2=(18.741,-121.310,273.500,-194.050,56.310,-5.8169)
    ch2o=(-.23093,-1.12390,9.41530,-2.99880,.51382,-1.86840e-5)
    sigma=_counterflow_stefan_boltzmann
    # Inlet temperatures are prescribed Dirichlet data, avoiding artificial
    # nonlocal Jacobian couplings from perturbing their constrained unknowns.
    boundary=sigma*(f.boundary_emissivities[1]*f.fuel_temperature^4+
        f.boundary_emissivities[2]*f.oxidizer_temperature^4)
    for j in nodes
        T=1000*u[1,j]
        kp=0.
        isnothing(ih2o) || (kp+=f.pressure*X[ih2o,j]*_counterflow_planck_polynomial(T,ch2o))
        isnothing(ico2) || (kp+=f.pressure*X[ico2,j]*_counterflow_planck_polynomial(T,cco2))
        absorption[j]=kp
        # Cantera leaves the last inlet entry zero; no energy equation uses it.
        loss[j]=j<size(u,2) ? 2*kp*(2*sigma*T^4-boundary) : 0.0
    end
end

"""
Return `(heat_loss, planck_absorption)` at all grid points, in W/m³ and 1/m.
Positive heat loss cools the gas. Values are zero when radiation is disabled;
the last inlet heat-loss entry is zero, matching Cantera's diagnostic convention.
"""
function radiation_source(f::CounterflowDiffusionFlame)
    n,N=f.gas.n_species,length(f.grid)
    X=zeros(n,N)
    for j in 1:N
        denominator=sum(max(f.state[k+1,j],0)/f.gas.MW[k] for k in 1:n)
        for k in 1:n
            X[k,j]=max(f.state[k+1,j],0)/f.gas.MW[k]/denominator
        end
    end
    loss=zeros(N); absorption=zeros(N)
    _counterflow_radiation!(loss,absorption,f,f.state,X)
    return (heat_loss=loss,planck_absorption=absorption)
end
radiative_heat_loss(f::CounterflowDiffusionFlame)=radiation_source(f).heat_loss

temperature(f::CounterflowDiffusionFlame)=1000 .* vec(f.state[1,:])
mass_fractions(f::CounterflowDiffusionFlame)=copy(f.state[2:f.gas.n_species+1,:])
spread_rate(f::CounterflowDiffusionFlame)=_counterflow_Vscale .* vec(f.state[end-2,:])
pressure_curvature(f::CounterflowDiffusionFlame)=_counterflow_Lscale .* vec(f.state[end-1,:])
"Whether the computed temperature rise is less than 10 K."
extinct(f::CounterflowDiffusionFlame)=maximum(temperature(f))-max(f.fuel_temperature,f.oxidizer_temperature)<10
function velocity(f::CounterflowDiffusionFlame)
    return [f.state[end,j]*R*(1000*f.state[1,j])*
        sum(f.state[k+1,j]/f.gas.MW[k] for k in 1:f.gas.n_species)/f.pressure
        for j in eachindex(f.grid)]
end

# Allocate the existing shared property storage without initializing a premixed flame.
struct _CounterflowPropertyAdapter{G} <: AbstractPremixedFlame
    gas::G
    grid::Vector{Float64}
    transport_model::Symbol
    multicomponent_data::Union{Nothing,MultiTransportData}
    soret_enabled::Bool
    flux_gradient_basis::Symbol
end
struct _CounterflowScratch
    r::Matrix{Float64}
    trial::Matrix{Float64}
    rt::Matrix{Float64}
    correction::Vector{Float64}
    trial_correction::Vector{Float64}
    residual_scales::Vector{Float64}
    growth_residual::Matrix{Float64}
    checkpoint::Matrix{Float64}
    previous::Matrix{Float64}
end
_CounterflowScratch(u) = _CounterflowScratch(similar(u),similar(u),similar(u),
    Vector{Float64}(undef,length(u)),Vector{Float64}(undef,length(u)),
    Vector{Float64}(undef,length(u)),similar(u),similar(u),similar(u))

# Unmodified stencil blocks are also the operator for residual certification.
# Only the diagonal Schur complements need a second copy for the factorization.
struct _CounterflowBlocks
    L::Vector{Matrix{Float64}}
    D::Vector{Matrix{Float64}}
    U::Vector{Matrix{Float64}}
    factors::Vector{Matrix{Float64}}
    pivots::Vector{Vector{LinearAlgebra.BlasInt}}
    scratch::Matrix{Float64}
end

function _resize_blocks!(a::_CounterflowBlocks, N)
    B = size(a.scratch,1)
    for (blocks,len) in ((a.L,N-1), (a.D,N), (a.U,N-1), (a.factors,N))
        old = length(blocks)
        resize!(blocks,len)
        for j in old+1:len
            blocks[j] = zeros(B,B)
        end
    end
    resize!(a.pivots,N)
    return a
end

function _CounterflowBlocks(B,N)
    a = _CounterflowBlocks(Matrix{Float64}[], Matrix{Float64}[], Matrix{Float64}[],
        Matrix{Float64}[], Vector{LinearAlgebra.BlasInt}[], zeros(B,B))
    return _resize_blocks!(a,N)
end

function Base.fill!(a::_CounterflowBlocks, value)
    for blocks in (a.L,a.D,a.U), block in blocks
        fill!(block,value)
    end
    return a
end

# The colored assembly uses LAPACK band slots. Map those directly to the three
# node blocks; entries outside the stencil are implicit zeros in row scaling.
@inline function _counterflow_block_slot(a, slot, col)
    B = size(a.scratch,1)
    row = col + slot - (4B-1)
    j, l = fldmod1(col,B)
    i, k = fldmod1(row,B)
    block = i == j ? a.D[j] : i == j+1 ? a.L[j] : i == j-1 ? a.U[i] : nothing
    return block,k,l
end

@inline function Base.setindex!(a::_CounterflowBlocks, value, slot::Int, col::Int)
    block,k,l = _counterflow_block_slot(a,slot,col)
    block[k,l] = value
end

@inline function Base.getindex(a::_CounterflowBlocks, slot::Int, col::Int)
    block,k,l = _counterflow_block_slot(a,slot,col)
    return isnothing(block) ? 0.0 : block[k,l]
end

@inline function _flame_band_add!(a::_CounterflowBlocks,B,j,k,jj,kk,value)
    block = j == jj ? a.D[j] : j == jj+1 ? a.L[jj] : a.U[j]
    @inbounds block[k,kk] += value
end

function _factor_blocks!(a, shift=0.)
    # Eliminate from the oxidizer end. At the fuel inlet both flux conditions
    # constrain mass flow and the local pressure-curvature column is zero.
    N = length(a.D)
    for j in N:-1:1
        S = copyto!(a.factors[j],a.D[j])
        if !iszero(shift)
            for k in axes(S,1)
                S[k,k] += shift
            end
        end
        if j < N
            copyto!(a.scratch,a.L[j])
            LAPACK.getrs!('N',a.factors[j+1],a.pivots[j+1],a.scratch)
            mul!(S,a.U[j],a.scratch,-1.,1.)
        end
        _, piv, info = LAPACK.getrf!(S)
        iszero(info) || throw(SingularException(info))
        a.pivots[j] = piv
    end
    return a
end

function _solve_blocks!(a,trans,v)
    trans in ('N','T') || throw(ArgumentError("expected 'N' or 'T'"))
    B,N = size(a.scratch,1),length(a.D)
    x = reshape(v,B,N)
    tmp = view(a.scratch,:,1)
    @views for j in N-1:-1:1
        upper = trans == 'N' ? a.U[j] : transpose(a.L[j])
        copyto!(tmp,x[:,j+1])
        LAPACK.getrs!(trans,a.factors[j+1],a.pivots[j+1],tmp)
        mul!(x[:,j],upper,tmp,-1.,1.)
    end
    @views for j in 1:N
        if j > 1
            lower = trans == 'N' ? a.L[j-1] : transpose(a.U[j-1])
            mul!(x[:,j],lower,x[:,j-1],-1.,1.)
        end
        LAPACK.getrs!(trans,a.factors[j],a.pivots[j],x[:,j])
    end
    return v
end

# Accumulate b - A*x using an error-free product and compensated addition.
# An ordinary Float64 matvec loses the rounding error that refinement needs
# to resolve in the strongly scaled counterflow equations.
function _subtract_block_product!(hi,lo,block,x)
    @inbounds for col in eachindex(x)
        xc = x[col]
        iszero(xc) && continue
        for row in eachindex(hi)
            a = -block[row,col]
            p = a*xc
            old = hi[row]
            s = old+p
            add_error = abs(old)>=abs(p) ? (old-s)+p : (p-s)+old
            lo[row] += fma(a,xc,-p) + add_error
            hi[row] = s
        end
    end
end

function _product_blocks!(y,a,trans,x)
    trans in ('N','T') || throw(ArgumentError("expected 'N' or 'T'"))
    B,N = size(a.scratch,1),length(a.D)
    X,Y = reshape(x,B,N),reshape(y,B,N)
    @views for j in 1:N
        diag = trans == 'N' ? a.D[j] : transpose(a.D[j])
        mul!(Y[:,j],diag,X[:,j])
        if j > 1
            lower = trans == 'N' ? a.L[j-1] : transpose(a.U[j-1])
            mul!(Y[:,j],lower,X[:,j-1],1.,1.)
        end
        if j < N
            upper = trans == 'N' ? a.U[j] : transpose(a.L[j])
            mul!(Y[:,j],upper,X[:,j+1],1.,1.)
        end
    end
    return y
end

mutable struct CounterflowWorkspace{F,S}
    properties::F
    viscosity::Vector{Float64}
    band::Matrix{Float64}
    blocks::S
    perturbed::Matrix{Float64}
    residual_perturbed::Matrix{Float64}
    steps::Vector{Float64}
    radiative_heat_loss::Vector{Float64}
    planck_absorption::Vector{Float64}
    base_radiative_heat_loss::Vector{Float64}
    base_planck_absorption::Vector{Float64}
    derivatives::_ConservativeFlameDerivatives
    source_gradient::Matrix{Float64}
    # Raw band Jacobian cache reused across a grid's Newton solves, as Cantera
    # keeps one SystemJacobian per grid (SteadyStateSystem::resize).
    jacobian::Matrix{Float64}
    pivots::Vector{LinearAlgebra.BlasInt}
    jac_age::Int
    jac_dt::Float64
    jac_valid::Bool
    jac_evals::Int
    excess_left::Int
    excess_right::Int
    scratch::_CounterflowScratch
    jac_fingerprint::Union{Nothing,UInt}
end
const _BlockCounterflowWorkspace = CounterflowWorkspace{F,_CounterflowBlocks} where F
_counterflow_property_adapter(f) = _CounterflowPropertyAdapter(f.gas,f.grid,f.transport_model,
    f.multicomponent_data,f.soret_enabled,f.flux_gradient_basis)
function _check_counterflow_linear_solver(linear_solver)
    linear_solver in (:banded,:block_tridiagonal) ||
        throw(ArgumentError("linear_solver must be :banded or :block_tridiagonal"))
end

function CounterflowWorkspace(f::CounterflowDiffusionFlame; linear_solver::Symbol=:banded)
    _check_counterflow_linear_solver(linear_solver)
    blocks = linear_solver === :block_tridiagonal ? _CounterflowBlocks(size(f.state)...) : nothing
    return _counterflow_workspace_with_blocks(f,blocks)
end

function _counterflow_workspace_with_blocks(f,blocks)
    adapter=_counterflow_property_adapter(f)
    B,N=size(f.state)
    n=f.gas.n_species
    bandsize = isnothing(blocks) ? (6B-2,B*N) : (0,0)
    return CounterflowWorkspace(FlameWorkspace(adapter),zeros(N-1),zeros(bandsize),blocks,
        zeros(B,N),zeros(B,N),zeros(N),zeros(N),zeros(N),zeros(N),zeros(N),
        _ConservativeFlameDerivatives(f.gas,N),zeros(n,n+1),
        zeros(bandsize),LinearAlgebra.BlasInt[],0,Inf,false,0,
        argmax(@view f.state[2:n+1,1]),argmax(@view f.state[2:n+1,N]),
        _CounterflowScratch(f.state),nothing)
end

_counterflow_assembly(w) = w.band
_counterflow_assembly(w::_BlockCounterflowWorkspace) = w.blocks
_counterflow_raw(w) = w.jacobian
_counterflow_raw(w::_BlockCounterflowWorkspace) = w.blocks

_save_counterflow_matrix!(w) = copyto!(w.jacobian,w.band)
_restore_counterflow_matrix!(w) = copyto!(w.band,w.jacobian)
_save_counterflow_matrix!(w::_BlockCounterflowWorkspace) = w.blocks
_restore_counterflow_matrix!(w::_BlockCounterflowWorkspace) = w.blocks

function _factor_counterflow_matrix!(w,bw,n)
    _,w.pivots = LAPACK.gbtrf!(bw,bw,n,w.band)
end
_factor_counterflow_matrix!(w::_BlockCounterflowWorkspace,bw,n) = _factor_blocks!(w.blocks)

function _counterflow_backsolve!(w,piv,trans,v)
    bw = (size(w.band,1)-1) ÷ 3
    return LAPACK.gbtrs!(trans,bw,bw,length(v),w.band,piv,v)
end
_counterflow_backsolve!(w::_BlockCounterflowWorkspace,piv,trans,v) =
    _solve_blocks!(w.blocks,trans,v)

_counterflow_newton_backsolve!(w,v) = _counterflow_backsolve!(w,w.pivots,'N',v)

function _counterflow_newton_backsolve!(w::_BlockCounterflowWorkspace,v)
    # One refinement step for the Newton correction. The probing buffers are
    # free after assembly and the next assembly initializes them again.
    hi,lo = w.perturbed,w.residual_perturbed
    copyto!(vec(hi),v)
    fill!(lo,0.)
    a = w.blocks
    _solve_blocks!(a,'N',v)
    X = reshape(v,size(hi))
    @views for j in axes(X,2)
        j>1 && _subtract_block_product!(hi[:,j],lo[:,j],a.L[j-1],X[:,j-1])
        _subtract_block_product!(hi[:,j],lo[:,j],a.D[j],X[:,j])
        j<size(X,2) && _subtract_block_product!(hi[:,j],lo[:,j],a.U[j],X[:,j+1])
    end
    hi .+= lo
    correction = _solve_blocks!(a,'N',vec(hi))
    v .+= correction
    return v
end

function _counterflow_product!(y,w,trans,x)
    bw = (size(w.jacobian,1)-1) ÷ 3
    trans == 'N' && return _banded_matvec!(y,w.jacobian,bw,bw,x)
    trans == 'T' || throw(ArgumentError("expected 'N' or 'T'"))
    fill!(y,0)
    for j in eachindex(y), i in max(1,j-bw):min(length(x),j+bw)
        y[j] += w.jacobian[2bw+1+i-j,j]*x[i]
    end
    return y
end
_counterflow_product!(y,w::_BlockCounterflowWorkspace,trans,x) =
    _product_blocks!(y,w.blocks,trans,x)

# The lock protects lookup, recency and eviction. Each flame has one active solve
# at a time. Neither its workspace nor the recency list holds the flame alive.
const _COUNTERFLOW_WORKSPACE_CACHE_LIMIT=8
const _COUNTERFLOW_WORKSPACE_RECENCY=WeakRef[]
const _COUNTERFLOW_WORKSPACES=WeakKeyDict{CounterflowDiffusionFlame,CounterflowWorkspace}()
const _COUNTERFLOW_WORKSPACES_LOCK=ReentrantLock()

# Switching a baseline solve to compact storage retires this flame's old
# banded cache before allocating blocks. Private workspace constructors never
# consult or modify the cache (in particular for a sensitivity evaluation).
function _release_counterflow_workspace!(f)
    released = lock(_COUNTERFLOW_WORKSPACES_LOCK) do
        haskey(_COUNTERFLOW_WORKSPACES,f) || return false
        delete!(_COUNTERFLOW_WORKSPACES,f)
        filter!(ref->ref.value !== f,_COUNTERFLOW_WORKSPACE_RECENCY)
        return true
    end
    released && GC.gc()
    return nothing
end

function _counterflow_workspace(f::CounterflowDiffusionFlame)
    lock(_COUNTERFLOW_WORKSPACES_LOCK) do
        w=get(_COUNTERFLOW_WORKSPACES,f,nothing)
        # scale_counterflow_flame! mutates grid coordinates in place. Properties
        # read f.grid live, so only the Jacobian, not the buffers, needs rebuilding.
        if isnothing(w) || size(w.residual_perturbed)!=size(f.state) ||
                !_flame_workspace_matches(w.properties,_counterflow_property_adapter(f))
            w=CounterflowWorkspace(f)
            _COUNTERFLOW_WORKSPACES[f]=w
        end
        recent=_COUNTERFLOW_WORKSPACE_RECENCY
        if isempty(recent) || last(recent).value !== f
            index=findfirst(ref->ref.value === f,recent)
            if isnothing(index)
                filter!(ref->!isnothing(ref.value),recent)
                if length(recent)==_COUNTERFLOW_WORKSPACE_CACHE_LIMIT
                    oldest=popfirst!(recent).value
                    isnothing(oldest) || delete!(_COUNTERFLOW_WORKSPACES,oldest)
                end
                push!(recent,WeakRef(f))
            else
                ref=recent[index]
                deleteat!(recent,index)
                push!(recent,ref)
            end
        end
        return w
    end
end

# Target temperatures only change the right-hand side. Moving a control node
# changes which equation occupies that row. Hash every grid/profile entry so
# in-place changes are visible even on long grids.
_counterflow_values_hash(xs)=foldl((h,x)->hash(x,h),xs;init=UInt(0))
function _counterflow_jacobian_fingerprint(f,analytic)
    ctrl=f.control_points
    coords=isnothing(ctrl) ? nothing : (ctrl[1],ctrl[3])
    one=f.one_point_control
    one_key=isnothing(one) ? nothing : (one.z, one.mode, one.ratio)
    scales=_flame_transport_scales(f)
    scales_key=isnothing(scales) ? nothing : (_counterflow_values_hash(scales.D),
        _counterflow_values_hash(scales.lambda),_counterflow_values_hash(scales.mu))
    # Radiative loss depends on both inlet temperatures at emitting boundaries.
    # Inlet mass fluxes enter the boundary residual only as right-hand sides.
    return hash((size(f.state),length(f.grid),_counterflow_values_hash(f.grid),
        f.pressure,f.fuel_temperature,f.oxidizer_temperature,
        f.transport_model,f.soret_enabled,f.flux_gradient_basis,
        objectid(f.multicomponent_data),scales_key,f.dependent_species,f.anchor,
        f.radiation_enabled,f.boundary_emissivities,isempty(f.fixed_temperature),
        _counterflow_values_hash(f.fixed_temperature),coords,one_key,analytic,objectid(f.gas),
        _counterflow_values_hash(f.fuel_Y),_counterflow_values_hash(f.oxidizer_Y)))
end

function _invalidate_counterflow_jacobian!(f::CounterflowDiffusionFlame)
    lock(_COUNTERFLOW_WORKSPACES_LOCK) do
        w=get(_COUNTERFLOW_WORKSPACES,f,nothing)
        isnothing(w) || (w.jac_valid=false)
    end
    return nothing
end

# Solve diagnostics: resettable counters comparing solver work against
# Cantera's Sim1D solve stats (jacobian/eval/time-step counts per grid).
mutable struct CounterflowStats
    newton_calls::Int
    newton_iterations::Int
    jacobians::Int
    fd_jacobians::Int
    chem_jac_failures::Int
    residual_evals::Int
    time_steps::Int
    time_step_failures::Int
    steady_failures::Int
    regrids::Int
    recoveries::Int
    grids::Vector{Int}
    # Per _counterflow_steady! call: (grid, dt_in, newton_iterations, jacobians,
    # time_steps, time_step_failures, wall_seconds, converged).
    calls::Vector{NTuple{8,Float64}}
    # (successful_steps, attempts) at each steady-retry decision, counted since
    # the previous retry of the same transient loop: Cantera retries when
    # m_steps={10} successes accumulate (SteadyStateSystem::timeStep), so the
    # successes-cadence wiring records (10, >=10) at every retry.
    steady_retries::Vector{NTuple{2,Int}}
    last_solve_options::Any
end
CounterflowStats()=CounterflowStats(0,0,0,0,0,0,0,0,0,0,0,Int[],NTuple{8,Float64}[],
    NTuple{2,Int}[],nothing)
const COUNTERFLOW_STATS=CounterflowStats()
# Per-flame view (FLAME_STATS in Flames.jl); the global keeps the accumulated
# family total for main's existing consumers.
"""
    solver_stats(f::CounterflowDiffusionFlame) -> CounterflowStats

Per-flame solve counters; see `Arrhenius.solver_stats` for the exact reset,
accumulation and failure semantics. Beyond the shared counters the counterflow
kinds also count `fd_jacobians` (chemistry-Jacobian fallbacks to finite
differences), `chem_jac_failures` and `recoveries`, and append one `calls`
tuple per `_counterflow_steady!` attempt —
`(grid, dt, newton_iterations, jacobians, time_steps, time_step_failures,
wall_seconds, converged)` — when that attempt returns; attempts that throw
get their `grids` entry only (catalytic jets record `grids` but never
`calls`). All counterflow kinds count `residual_evals` once per
`counterflow_residual!` call, including the wrapper and catalytic methods,
which delegate here.
"""
solver_stats(f::CounterflowDiffusionFlame)=_counterflow_stats(f)
solver_options(f::CounterflowDiffusionFlame)=_counterflow_stats(f).last_solve_options
# Premixed-counterflow kinds (and the catalytic jet) are immutable wrappers
# around their mutable flow, so their counters are keyed on - and shared
# with - that flow.
function _counterflow_stats(f)
    key=(isdefined(@__MODULE__,:AbstractPremixedCounterflow) &&
        f isa AbstractPremixedCounterflow) ? f.flow : f
    # WeakKeyDict keys must be mutable; immutable shim objects driving the
    # helpers directly (test fixtures, property adapters) share the global.
    Base.ismutable(key) || return COUNTERFLOW_STATS
    return get!(() -> CounterflowStats(), FLAME_STATS, key)
end
function reset!(s::CounterflowStats)
    for name in fieldnames(CounterflowStats)
        v=getfield(s,name)
        v isa Vector ? empty!(v) : setfield!(s,name,name===:last_solve_options ? nothing : 0)
    end
    return s
end

"""
Evaluate continuity, radial momentum, pressure curvature, species and energy.
With `update_properties=false`, use the workspace's existing thermochemistry,
transport and radiative heat loss. These must match the supplied temperature and
composition. Residual counting and the `update_excess` option still apply.
"""
function counterflow_residual!(residual,f::CounterflowDiffusionFlame,u=f.state,
        w=CounterflowWorkspace(f);previous=nothing,dt=Inf,update_transport=true,
        nodes=eachindex(f.grid),freeze_source=false,update_excess=nodes==eachindex(f.grid),
        update_properties=true,faces=1:length(f.grid)-1,probe=false,reuse_thermo=false,
        stats=_counterflow_stats(f),residual_nodes=eachindex(f.grid),frozen_faces=1:0)
    stats.residual_evals+=1; COUNTERFLOW_STATS.residual_evals+=1
    p=w.properties
    # Mixture-averaged face viscosities come from the same transport evaluation.
    shared_viscosity=f.transport_model==:mixture_averaged
    if update_properties
        if shared_viscosity
            _flame_properties!(p,f,u;update_transport,nodes,freeze_source,faces,probe,reuse_thermo,
                viscosity=w.viscosity)
        else
            _flame_properties!(p,f,u;update_transport,nodes,freeze_source,faces,probe,reuse_thermo)
            if !isempty(frozen_faces)
                # These faces clip the probed species. Their coefficients are
                # constant on this branch, but the signed node X gradient moves.
                _flame_properties!(p,f,u;update_transport=false,nodes=1:0,faces=frozen_faces)
            end
        end
        if probe
            _counterflow_radiation!(w.radiative_heat_loss,w.planck_absorption,f,u,p.X;nodes)
        else
            _counterflow_radiation!(w.radiative_heat_loss,w.planck_absorption,f,u,p.X)
        end
    end
    n,N=f.gas.n_species,length(f.grid)
    if update_excess
        w.excess_left=argmax(@view u[2:n+1,1])
        w.excess_right=argmax(@view u[2:n+1,N])
    end
    z,MW=f.grid,f.gas.MW
    ctrl=f.control_points
    one=f.one_point_control
    has_aux=_has_aux_flux_row(f)
    iq=has_aux ? n+2 : 0
    iv,il,im=size(u,1)-2,size(u,1)-1,size(u,1)
    jl=jr=0
    if !isnothing(ctrl)
        jl=findfirst(==(ctrl[1]),z); jr=findfirst(==(ctrl[3]),z)
        (isnothing(jl) || isnothing(jr)) &&
            error("two-point control coordinates are not on the current grid")
    elseif !isnothing(one)
        jl=_one_point_grid_index(f)
    end
    fixed_fuel=!isnothing(one) && one.mode === :fixed_fuel
    has_ctrl=!isnothing(ctrl) || !isnothing(one)
    if update_properties && update_transport && !shared_viscosity
        # The multicomponent branch uses p.multi_transport for diffusion and
        # conductivity, so p.transport.binary, .diffusion and .conductivity
        # are intentionally left unpopulated here.
        for j in faces
            Tmid=500*(u[1,j]+u[1,j+1])
            for k in 1:n
                y=max(0.,.5*(u[k+1,j]+u[k+1,j+1]))
                p.ymid[k]=y
                p.xmid[k]=y/MW[k]
            end
            denominator=sum(p.xmid)
            for k in 1:n
                p.xmid[k]/=denominator
            end
            w.viscosity[j]=_mixture_viscosity!(p.transport,f.gas,Tmid,p.xmid)
        end
    end
    @inbounds for j in residual_nodes
        if fixed_fuel
            residual[im,j]=j==1 ? u[im,1]-f.fuel_mass_flux :
                u[im,j]-u[im,j-1]+(z[j]-z[j-1])*
                _counterflow_Vscale*(p.rho[j-1]*u[iv,j-1]+p.rho[j]*u[iv,j])
        elseif j<N
            residual[im,j]=u[im,j+1]-u[im,j]+(z[j+1]-z[j])*
                _counterflow_Vscale*(p.rho[j+1]*u[iv,j+1]+p.rho[j]*u[iv,j])
        else
            residual[im,j]=has_aux ? u[im,N]+u[iq,N] : u[im,N]+f.oxidizer_mass_flux
        end
        if !isnothing(one)
            residual[il,j]=j<jl ? u[il,j+1]-u[il,j] :
                j==jl ? u[1,j]-one.T/1000 : u[il,j]-u[il,j-1]
        elseif isnothing(ctrl)
            residual[il,j]=j==1 ? u[im,j]-f.fuel_mass_flux : u[il,j]-u[il,j-1]
        elseif j==1
            residual[il,j]=u[il,2]-u[il,1]
        elseif j==jl
            residual[il,j]=u[1,j]-ctrl[2]/1000
        elseif j<jl
            residual[il,j]=u[il,j+1]-u[il,j]
        else
            residual[il,j]=u[il,j]-u[il,j-1]
        end
        if !isnothing(ctrl)
            if j==jr
                residual[iq,j]=u[1,j]-ctrl[4]/1000
            elseif j<jr
                residual[iq,j]=u[iq,j+1]-u[iq,j]
            else
                residual[iq,j]=u[iq,j]-u[iq,j-1]
            end
        elseif has_aux
            residual[iq,j]=j==1 ? u[iq,1]-one.ratio*u[im,1] : u[iq,j]-u[iq,j-1]
        end
        if j==1 || j==N
            residual[iv,j]=u[iv,j]
            residual[1,j]=u[1,j]-(j==1 ? f.fuel_temperature : f.oxidizer_temperature)/1000
            fuel_flux=(!has_ctrl || fixed_fuel) ? f.fuel_mass_flux : u[im,1]
            oxidizer_flux=has_aux ? u[iq,N] : (fixed_fuel ? -u[im,N] : f.oxidizer_mass_flux)
            for k in 1:n
                residual[k+1,j]=j==1 ? fuel_flux*f.fuel_Y[k]-u[im,j]*u[k+1,j]-p.flux[k,1] :
                    p.flux[k,N-1]+u[im,j]*u[k+1,j]+oxidizer_flux*f.oxidizer_Y[k]
            end
        else
            left=z[j]-z[j-1]; right=z[j+1]-z[j]; cell=.5*(left+right)
            jm,jp=u[im,j]>0 ? (j-1,j) : (j,j+1)
            dz=z[jp]-z[jm]
            V=_counterflow_Vscale*u[iv,j]
            dV=_counterflow_Vscale*(u[iv,jp]-u[iv,jm])/dz
            shear=_counterflow_Vscale*(w.viscosity[j]*(u[iv,j+1]-u[iv,j])/right-
                w.viscosity[j-1]*(u[iv,j]-u[iv,j-1])/left)/cell
            residual[iv,j]=_flame_timescale/(p.rho[j]*_counterflow_Vscale)*
                (shear-_counterflow_Lscale*u[il,j]-u[im,j]*dV-p.rho[j]*V^2)
            dT=1000*(u[1,jp]-u[1,jm])/dz
            cpmean=0.; chemical=0.; enthalpyflux=0.
            for k in 1:n
                cpmean+=u[k+1,j]*p.cp[k,j]/MW[k]
                chemical+=p.h[k,j]*p.source[k,j]
                enthalpyflux+=.5*(p.flux[k,j-1]+p.flux[k,j])*(p.h[k,jp]-p.h[k,jm])/(dz*MW[k])
                residual[k+1,j]=_flame_timescale/p.rho[j]*(MW[k]*p.source[k,j]-
                    (p.flux[k,j]-p.flux[k,j-1])/cell-u[im,j]*(u[k+1,jp]-u[k+1,jm])/dz)
            end
            conduction=1000*(p.conductivity[j]*(u[1,j+1]-u[1,j])/right-
                p.conductivity[j-1]*(u[1,j]-u[1,j-1])/left)/cell
            residual[1,j]=_flame_timescale/(1000*p.rho[j]*cpmean)*
                (conduction-chemical-enthalpyflux-u[im,j]*cpmean*dT-w.radiative_heat_loss[j])
            if previous !== nothing
                # With an auxiliary flux the radial momentum and flux
                # mass-flux equations are algebraic; T and species retain time terms.
                for k in 1:(has_aux ? n+1 : n+2)
                    residual[k,j]-=_flame_timescale/dt*(u[k,j]-previous[k,j])
                end
            end
        end
        if !isempty(f.fixed_temperature)
            residual[1,j]=u[1,j]-f.fixed_temperature[j]/1000
        end
        if j==1 || j==N
            excess=j==1 ? w.excess_left : w.excess_right
            residual[excess+1,j]=sum(@view(u[2:n+1,j]))-1
        end
    end
    return residual
end

# Chemistry couples only variables at one node. Finite-difference columns keep
# the base source and the analytic local chemistry block is added afterwards.
# Premixed counterflow variants replace only last-node rows, never interior chemistry.
# Catalytic walls add surface kinetics and keep the full finite-difference Jacobian.
_counterflow_hybrid_chemistry(f)=(f isa CounterflowDiffusionFlame || f isa AbstractPremixedCounterflow) &&
    !(f isa CatalyticImpingingJet)

# Add only d(transport coefficient)/dY. Colored probes with frozen face
# coefficients already differentiate gradients, upwinding, density and cp.
# Both endpoints contribute half of the same midpoint composition derivative.
function _counterflow_mixture_face_jacobian!(A,f,u,w)
    scales=_flame_transport_scales(f)
    p=w.properties; gas=f.gas; MW=gas.MW; n=length(MW); B,N=size(u)
    dflux=zeros(n,n); dmu=zeros(n); dlambda=zeros(n)
    thermal=f.soret_enabled ? (J=zeros(n,n),H=zeros(n,n),product=zeros(n,n)) : nothing
    projected=zeros(n); projected_thermal=zeros(n); gradient=zeros(n)
    for face in 1:N-1
        dz=f.grid[face+1]-f.grid[face]
        T=500*(u[1,face]+u[1,face+1])
        meanMW=_flame_midpoint_composition!(p.ymid,p.xmid,@view(u[2:n+1,face]),
            @view(u[2:n+1,face+1]),MW,f.soret_enabled)
        _mixture_composition_derivatives!(dmu,dlambda,dflux,p.transport,gas,
            f.pressure,T,p.xmid,meanMW,f.flux_gradient_basis,scales)
        # X_i = (Y_i/M_i)/sum(Y/M). The normalization derivative subtracts
        # J*X from every column. Signed midpoint Y is used for ordinary
        # transport, while the Soret model clips negative midpoint species.
        mu_projection=dot(dmu,p.xmid); lambda_projection=dot(dlambda,p.xmid)
        mul!(projected,dflux,p.xmid)
        if thermal!==nothing
            _mixture_soret_derivatives!(thermal.J,thermal.H,thermal.product,
                p.mixture_thermal,f.multicomponent_data,f.pressure,T,p.xmid,
                isnothing(scales) ? nothing : scales.mu)
            mul!(projected_thermal,thermal.J,p.xmid)
        end
        inverseMW=0.0
        @inbounds for k in 1:n
            y=.5*(u[k+1,face]+u[k+1,face+1])
            inverseMW+=(f.soret_enabled ? max(y,0.0) : y)/MW[k]
            gradient[k]=f.flux_gradient_basis===:mass ?
                (u[k+1,face+1]-u[k+1,face])/dz : (p.X[k,face+1]-p.X[k,face])/dz
        end
        dlogT=1000*(u[1,face+1]-u[1,face])/(dz*T)
        @inbounds for m in 1:n
            clipped=f.soret_enabled && u[m+1,face]+u[m+1,face+1]<0
            dx=clipped ? 0.0 : .5/(inverseMW*MW[m])
            dmu[m]=(dmu[m]-mu_projection)*dx
            dlambda[m]=(dlambda[m]-lambda_projection)*dx
            dmean=f.soret_enabled ? MW[m]-meanMW : -meanMW
            mass_correction=f.flux_gradient_basis===:mass ? f.pressure/(R*T)*dmean : 0.0
            flux_sum=0.0
            for k in 1:n
                dprefactor=dflux[k,m]-projected[k]+mass_correction*p.transport.diffusion[k]
                isnothing(scales) || (dprefactor*=scales.D[k])
                dflux[k,m]=-dx*gradient[k]*dprefactor
                flux_sum+=dflux[k,m]
            end
            for k in 1:n
                dflux[k,m]-=u[k+1,face]*flux_sum
                if thermal!==nothing
                    dflux[k,m]-=dx*(thermal.J[k,m]-projected_thermal[k])*dlogT
                end
            end
        end
        for j in face:face+1
            sign=j==face ? -1.0 : 1.0
            if j==1 || j==N
                excess=j==1 ? w.excess_left : w.excess_right
                for m in 1:n,k in 1:n
                    k==excess && continue
                    for node in face:face+1
                        _flame_band_add!(A,B,j,k+1,node,m+1,sign*dflux[k,m])
                    end
                end
                continue
            end
            jm,jp=u[B,j]>0 ? (j-1,j) : (j,j+1)
            cell=(f.grid[j+1]-f.grid[j-1])/2
            scale=_flame_timescale/p.rho[j]
            cpmean=0.0
            for k in 1:n
                cpmean+=u[k+1,j]*p.cp[k,j]/MW[k]
                gradient[k]=.5*(p.h[k,jp]-p.h[k,jm])/((f.grid[jp]-f.grid[jm])*MW[k])
            end
            @inbounds for m in 1:n
                heatflux=dot(@view(dflux[:,m]),gradient)
                energy=scale/cpmean*(-sign*dlambda[m]*(u[1,face+1]-u[1,face])/(dz*cell)-heatflux/1000)
                shear=-sign*scale*dmu[m]*(u[B-2,face+1]-u[B-2,face])/(dz*cell)
                for node in face:face+1
                    _flame_band_add!(A,B,j,B-2,node,m+1,shear)
                    _counterflow_energy_active(f) && _flame_band_add!(A,B,j,1,node,m+1,energy)
                    for k in 1:n
                        _flame_band_add!(A,B,j,k+1,node,m+1,sign*scale/cell*dflux[k,m])
                    end
                end
            end
        end
    end
    return A
end

function _counterflow_probe_columns!(f,u,w,r,components;previous,dt,hybrid,update_properties,
        restore,local_probe_faces=false,update_transport=false,accurate_probe=false,stats)
    B,N=size(u); kl=ku=2B-1
    p=w.properties
    A=_counterflow_assembly(w)
    restore_radiation=local_probe_faces && f.radiation_enabled
    base=update_transport ? (conductivity=copy(p.conductivity),viscosity=copy(w.viscosity),
        diffusion=copy(p.diffusion_prefactor),thermal=copy(p.thermal_diffusion)) : nothing
    # A multicomponent face contains an entire species-by-species matrix.
    # Probe one node at a time so only its two incident matrices need saving.
    multi=update_transport && f.transport_model===:multicomponent
    saved_multi=multi ? similar(p.multi_prefactor,size(p.multi_prefactor,1),
        size(p.multi_prefactor,2),2) : nothing
    updated=multi ? _FlamePropertyNodes(Vector{Int}(undef,2),0) : nothing
    frozen_faces=multi ? _FlamePropertyNodes(Vector{Int}(undef,2),0) : (1:0)
    second=accurate_probe ? similar(r) : nothing
    for k in components, color in 1:3, nodes in (multi ? (j:j for j in color:3:N) : (color:3:N,))
        face_count=0
        for j in nodes
            # The adjoint differentiates the physical residual. A second-order
            # forward stencil allows a larger perturbation without crossing
            # a clipped zero species in the negative direction.
            w.steps[j]=accurate_probe ? cbrt(eps())*max(abs(u[k,j]),.1) :
                1e-7*max(abs(u[k,j]),k==1 ? .1 : k<=f.gas.n_species+1 ? 1e-5 : .01)
            # Preserve the active upwind branch near a stagnation point.
            accurate_probe && k==B && u[k,j]<=0 && (w.steps[j]=-w.steps[j])
            w.perturbed[k,j]=u[k,j]+w.steps[j]
            if local_probe_faces
                # Same-color nodes are three apart and share no faces.
                for face in max(1,j-1):min(N-1,j)
                    face_count+=1
                    p.probe_faces.indices[face_count]=face
                end
            end
        end
        local_probe_faces && (p.probe_faces.count=face_count)
        faces=local_probe_faces ? p.probe_faces : (1:N-1)
        if multi
            updated.count=0; frozen_faces.count=0
            for (index,face) in enumerate(p.probe_faces)
                @views copyto!(saved_multi[:,:,index],p.multi_prefactor[:,:,face])
                target=k!=1 && u[k,face]+u[k,face+1]<0 ? frozen_faces : updated
                target.count+=1
                target.indices[target.count]=face
            end
            faces=updated
        end
        residual_nodes=multi ? (max(1,first(nodes)-1):min(N,last(nodes)+1)) : (1:N)
        counterflow_residual!(w.residual_perturbed,f,w.perturbed,w;previous,dt,
            update_transport,nodes,freeze_source=hybrid,update_excess=false,
            update_properties,faces,frozen_faces,
            probe=local_probe_faces,reuse_thermo=local_probe_faces && k!=1,stats,residual_nodes)
        if accurate_probe
            for j in nodes
                w.perturbed[k,j]=u[k,j]+2w.steps[j]
            end
            counterflow_residual!(second,f,w.perturbed,w;previous,dt,
                update_transport,nodes,freeze_source=hybrid,update_excess=false,
                update_properties,faces,frozen_faces,
                probe=local_probe_faces,reuse_thermo=local_probe_faces && k!=1,stats,residual_nodes)
        end
        for j in nodes
            column=(j-1)*B+k
            for jj in max(1,j-1):min(N,j+1),kk in 1:B
                row=(jj-1)*B+kk
                change=w.residual_perturbed[kk,jj]-r[kk,jj]
                if accurate_probe
                    change=2change-.5*(second[kk,jj]-r[kk,jj])
                end
                A[kl+ku+1+row-column,column]=change/w.steps[j]
            end
            w.perturbed[k,j]=u[k,j]
            if restore
                p.rho[j]=p.base_rho[j]
                @views begin
                    copyto!(p.X[:,j],p.base_X[:,j])
                    if k==1 || !local_probe_faces
                        copyto!(p.cp[:,j],p.base_cp[:,j])
                        copyto!(p.h[:,j],p.base_h[:,j])
                    end
                    hybrid || copyto!(p.source[:,j],p.base_source[:,j])
                end
            end
            if restore_radiation
                # In the extracted stencil, j±1 belong to other colors and
                # retain their base radiation. Restore j before the next probe.
                w.radiative_heat_loss[j]=w.base_radiative_heat_loss[j]
                w.planck_absorption[j]=w.base_planck_absorption[j]
            end
        end
        if local_probe_faces
            @inbounds for (index,face) in enumerate(p.probe_faces)
                copyto!(@view(p.flux[:,face]),@view(p.base_flux[:,face]))
                if update_transport
                    p.conductivity[face]=base.conductivity[face]
                    w.viscosity[face]=base.viscosity[face]
                    @views copyto!(p.diffusion_prefactor[:,face],base.diffusion[:,face])
                    @views copyto!(p.thermal_diffusion[:,face],base.thermal[:,face])
                    multi && (@views copyto!(p.multi_prefactor[:,:,face],saved_multi[:,:,index]))
                end
            end
        end
    end
end

# On entry r, w.properties (including flux and transport), w.viscosity and
# w.radiative_heat_loss must come from a residual evaluation at unperturbed u.
# An accepted Newton trial supplies that evaluation when its residual is reused.
function _counterflow_jacobian!(f,u,w,r;previous=nothing,dt=Inf,analytic=true,
        update_transport=false,stats=solver_stats(f)::CounterflowStats)
    B=size(u,1); n=f.gas.n_species
    A=_counterflow_assembly(w)
    fill!(A,0)
    copyto!(w.perturbed,u)
    p=w.properties
    # CatalyticImpingingJet rewrites the final face flux in its residual.
    local_probe_faces=_counterflow_hybrid_chemistry(f)
    hybrid=analytic && local_probe_faces
    update_transport && !(f isa CounterflowDiffusionFlame) &&
        throw(ArgumentError("transport Jacobian requires a counterflow diffusion flame"))
    skip_properties=f isa CounterflowDiffusionFlame
    _counterflow_probe_columns!(f,u,w,r,n+2:B;previous,dt,hybrid,
        update_properties=!skip_properties,restore=false,accurate_probe=update_transport,stats)

    copyto!(p.base_X,p.X); copyto!(p.base_rho,p.rho)
    copyto!(p.base_cp,p.cp); copyto!(p.base_h,p.h); copyto!(p.base_source,p.source)
    if local_probe_faces
        copyto!(p.base_flux,p.flux)
        if f.radiation_enabled
            copyto!(w.base_radiative_heat_loss,w.radiative_heat_loss)
            copyto!(w.base_planck_absorption,w.planck_absorption)
        end
    end
    if update_transport && f.transport_model===:mixture_averaged
        _counterflow_probe_columns!(f,u,w,r,1:1;previous,dt,hybrid,update_transport,
            update_properties=true,restore=true,local_probe_faces,accurate_probe=true,stats)
        _counterflow_probe_columns!(f,u,w,r,2:n+1;previous,dt,hybrid,
            update_properties=true,restore=true,local_probe_faces,accurate_probe=true,stats)
        _counterflow_mixture_face_jacobian!(A,f,u,w)
    else
        _counterflow_probe_columns!(f,u,w,r,1:n+1;previous,dt,hybrid,update_transport,
            update_properties=true,restore=true,local_probe_faces,accurate_probe=update_transport,stats)
    end
    if skip_properties && !local_probe_faces
        # The final species color rewrites every face. Restore the base face
        # flux and radiation once for consecutive builds and recursive FD fallback.
        _flame_properties!(p,f,u;update_transport=false,nodes=1:0)
        _counterflow_radiation!(w.radiative_heat_loss,w.planck_absorption,f,u,p.X)
    end
    hybrid && (_counterflow_chemistry_jacobian!(f,u,w;stats) ||
        (stats.fd_jacobians+=1; COUNTERFLOW_STATS.fd_jacobians+=1;
         return _counterflow_jacobian!(f,u,w,r;previous,dt,analytic=false,update_transport,stats)))
    return A
end

function _counterflow_chemistry_jacobian!(f,u,w;stats=solver_stats(f))
    p=w.properties;n=f.gas.n_species;B,N=size(u);G=w.source_gradient;MW=f.gas.MW
    A=_counterflow_assembly(w)
    @inbounds for j in 2:N-1
        if !_flame_source_jacobian!(G,w.derivatives,f.gas,f.pressure,1000u[1,j],
                @view(u[2:n+1,j]),@view(p.X[:,j]),@view(p.h[:,j]),p.rate_caches[j])
            # Signed trace species make fractional-order rate derivatives
            # non-finite; differentiate this node at a positive floor instead
            # of falling back to a finite-difference Jacobian for every node.
            _flame_source_jacobian!(G,w.derivatives,f.gas,f.pressure,1000u[1,j],
                max.(@view(u[2:n+1,j]),1e-30),max.(@view(p.X[:,j]),1e-30),
                @view(p.h[:,j]),p.rate_caches[j]) ||
                (stats.chem_jac_failures+=1;
                COUNTERFLOW_STATS.chem_jac_failures+=1; return false)
        end
        species=_flame_timescale/p.rho[j]
        cpmean=0.0
        for k in 1:n
            cpmean+=u[k+1,j]*p.cp[k,j]/MW[k]
        end
        energy=-_flame_timescale/(1000*p.rho[j]*cpmean)
        for l in 1:n+1
            if _counterflow_energy_active(f)
                heat=0.0
                for k in 1:n
                    heat+=p.h[k,j]*G[k,l]
                end
                _flame_band_add!(A,B,j,1,j,l,energy*heat)
            end
            for k in 1:n
                _flame_band_add!(A,B,j,k+1,j,l,species*MW[k]*G[k,l])
            end
        end
    end
    return true
end
_counterflow_energy_active(f)=isempty(f.fixed_temperature)

function _counterflow_residual_scales!(scales,J,u,bw)
    fill!(scales,0.)
    n=length(u)
    for j in 1:n, i in max(1,j-bw):min(n,j+bw)
        scales[i]+=abs(J[2bw+1+i-j,j])*abs(u[j])
    end
    for i in eachindex(scales)
        scales[i]=max(1.,scales[i])
    end
    scales
end

function _counterflow_residual_scales!(scales,a::_CounterflowBlocks,u,bw)
    B,N = size(u)
    fill!(scales,0.)
    for j in 1:N, k in 1:B
        uk = abs(u[k,j])
        for i in max(1,j-1):min(N,j+1)
            block = i == j ? a.D[j] : i < j ? a.U[i] : a.L[j]
            offset = (i-1)*B
            @inbounds for l in 1:B
                scales[offset+l] += abs(block[l,k])*uk
            end
        end
    end
    scales .= max.(1.,scales)
    return scales
end

function _counterflow_constraints_converged(f,r,tol,w)
    B,N=size(r)
    maximum(abs,@view(r[B-1:B,:]))<=tol || return false
    n=f.gas.n_species
    excess_left=w.excess_left
    excess_right=w.excess_right
    abs(r[excess_left+1,1])<=min(tol,1e-9) || return false
    abs(r[excess_right+1,N])<=min(tol,1e-9) || return false
    maximum(abs,@view(r[:,1]))<=tol && maximum(abs,@view(r[:,N]))<=tol || return false
    if _has_one_point_control(f)
        jc=_one_point_grid_index(f)
        abs(r[B-1,jc])<=tol || return false
    end
    return !_has_aux_flux_row(f) || maximum(abs,@view(r[n+2,:]))<=tol
end

# Retune a cached raw band Jacobian for a new pseudo-time step without a fresh
# evaluation: only interior T/species(/spread-rate) diagonal entries carry
# -_flame_timescale/dt, so a dt change is a constant diagonal shift plus a
# refactorization (SteadyStateSystem::initTimeInteg / updateTransient).
function _counterflow_transient_update!(J,f,dt_old,dt_new,skip_dependent=false)
    dt_old==dt_new && return J
    B,N=size(f.state); n=f.gas.n_species
    kmax=_has_aux_flux_row(f) ? n+1 : n+2
    k0=isempty(f.fixed_temperature) ? 1 : 2
    delta=_flame_timescale*(1/dt_old-1/dt_new)
    diag=4B-1
    for j in 2:N-1, k in k0:kmax
        # Interior species PDE rows, including the former dependent species, all
        # carry the pseudo-time diagonal. Closure is applied only at boundaries.
        skip_dependent && k==f.dependent_species+1 && continue
        J[diag,(j-1)*B+k]+=delta
    end
    return J
end

_counterflow_newton_continues(maxiters, iteration) =
    maxiters <= 0 || iteration < maxiters
_counterflow_retry_steady(successful_steps) =
    successful_steps >= _COUNTERFLOW_TIME_STEPS_BETWEEN_STEADY

# MultiNewton::boundStep returns the largest fraction in [0, 1] that keeps a
# trial state within its component bounds. It lands exactly on a bound; using a
# safety factor here can turn Cantera's bound-triggered failed step (and fresh
# Jacobian retry) into several accepted near-zero steps.
@inline function _counterflow_bound_fraction(value,step,lower,upper)
    trial=value+step
    if trial>upper
        return max(0.0,min(1.0,(upper-value)/(trial-value)))
    elseif trial<lower
        # Match MultiNewton::boundStep's asymmetric lower-bound branch. It
        # does not clamp to zero when the current value is already below the
        # bound and the proposed step moves farther out of range.
        return min(1.0,(value-lower)/(value-trial))
    end
    return 1.0
end

@inline function _cantera_counterflow_state_bounds(f,u,j,k)
    n=f.gas.n_species
    im=size(u,1); iv=im-2; il=im-1
    if k==1
        return _cantera_flame_temperature_bounds(f)
    elseif k<=n+1
        return _cantera_flame_species_bounds()
    elseif k==iv
        return (-1e20/_counterflow_Vscale,1e20/_counterflow_Vscale)
    elseif k==il
        return (-1e20/_counterflow_Lscale,1e20/_counterflow_Lscale)
    elseif k!=im
        return (-1e20,1e20) # auxiliary oxidizer flux under two-point control
    end
    inv_molecular_weight=0.0
    @inbounds for m in 1:n
        inv_molecular_weight+=u[m+1,j]/f.gas.MW[m]
    end
    velocity_scale=R*(1000*u[1,j])*inv_molecular_weight/f.pressure
    return _cantera_flame_velocity_bounds()./velocity_scale
end

@inline function _counterflow_interrupt!(interrupt,eval_count)
    if interrupt !== nothing
        eval_count[]+=1
        interrupt(eval_count[])
    end
    return nothing
end

@inline function _counterflow_control_bounds(low, k, B, n, correction_enabled, has_aux)
    if correction_enabled
        has_aux && k == n+2 && (low = 0.)
        k == B-2 && (low = -1e-5/_counterflow_Vscale)
    end
    return low
end

function _counterflow_newton!(f,w;previous=nothing,dt=Inf,maxiters=0,tolerance=1e-8,loglevel=0,
        analytic=true,iterations=Ref(0),skip_dependent_transient=false,
        transient_update! = _counterflow_transient_update!,
        newton_options=NewtonPolicyOptions(),step_trace=nothing,interrupt=nothing,eval_count=nothing)
    interrupt !== nothing && isnothing(eval_count) && (eval_count = Ref(0))
    newton_options=_newton_policy(newton_options,newton_options.cantera_compatible)
    use_cantera_step_bounds = newton_options.step_bounds === :cantera
    weighted_steady = newton_options.steady_convergence === :weighted_step
    residual_merit_damping = newton_options.damping_acceptance === :residual_merit
    jacobian_age = newton_options.jacobian_age::Int
    damping_trials = newton_options.damping_trials::Int
    damping_factor = newton_options.damping_factor::Float64
    jacobian_reevaluations = newton_options.jacobian_reevaluations::Int
    u=f.state
    (; r,trial,rt,correction,trial_correction,residual_scales)=w.scratch
    n=f.gas.n_species; bandwidth=2*size(u,1)-1
    correction_enabled=_has_control(f)
    has_aux=_has_aux_flux_row(f)
    one_point_steady=previous===nothing && _has_one_point_control(f)
    scaled_convergence=correction_enabled && !one_point_steady
    effective_maxiters=one_point_steady && maxiters<=0 ? 100 : maxiters
    one_point_polish=0
    best_one_point_res=Inf
    # Native temperature-controlled certification requires a fresh Jacobian.
    correction_enabled && !weighted_steady && (w.jac_age=21)
    # Pseudo-time steps end on Cantera's weighted-correction criterion.
    step_converged=previous!==nothing
    weights=_flame_correction_weights(f,u,previous!==nothing,newton_options)
    residual_valid = false
    weighted_converged=false
    reevals=0
    cs=_counterflow_stats(f)::CounterflowStats
    cs.newton_calls+=1; COUNTERFLOW_STATS.newton_calls+=1
    iteration = 0
    while _counterflow_newton_continues(effective_maxiters, iteration)
        iteration += 1
        iterations[]=iteration
        cs.newton_iterations+=1; COUNTERFLOW_STATS.newton_iterations+=1
        if !residual_valid
            _counterflow_interrupt!(interrupt,eval_count)
            counterflow_residual!(r,f,u,w;previous,dt,stats=cs)
        end
        residual_valid = false
        residualnorm=norm(r,Inf)
        residualnorm<tolerance && !weighted_steady &&
            (!one_point_steady || _one_point_coupling_converged(f,u)) && return true
        # Cantera reuses one Jacobian across a grid's Newton solves: re-evaluate
        # only when the cache is missing or older than 20 steps, and merely
        # refactorize when dt changes (MultiNewton.cpp:223-255,
        # SteadyStateSystem.cpp:117-121,426-428).
        refresh=!w.jac_valid || w.jac_age>jacobian_age
        loglevel>2 && println("Counterflow Jacobian decision: ",refresh ? "fresh" : "reuse",
            " age=",w.jac_age," dt=",dt)
        refreshed=false
        step=try
            if refresh
                J=_counterflow_jacobian!(f,u,w,r;previous,dt,analytic)
                w.jac_evals+=1
                cs.jacobians+=1; COUNTERFLOW_STATS.jacobians+=1
                _save_counterflow_matrix!(w)
                scaled_convergence && _counterflow_residual_scales!(residual_scales,J,u,bandwidth)
                _factor_counterflow_matrix!(w,bandwidth,length(u))
                w.jac_age=0; w.jac_dt=dt; w.jac_valid=true
                refreshed=true
            elseif w.jac_dt!=dt
                transient_update!(_counterflow_raw(w),f,w.jac_dt,dt,
                    skip_dependent_transient)
                _restore_counterflow_matrix!(w)
                _factor_counterflow_matrix!(w,bandwidth,length(u))
                w.jac_dt=dt
            end
            correction .= .-vec(r)
            _counterflow_newton_backsolve!(w,correction)
            reshape(correction,size(u))
        catch e
            weighted_steady && (w.jac_valid=false)
            e isa SingularException || rethrow()
            return false
        end
        all(isfinite,step) || return false
        w.jac_age+=1
        alpha=1.
        within_bounds=true
        for j in axes(u,2),k in axes(u,1)
            # Cantera permits -1e-7 trace species during damped Newton steps.
            # Enforcing strict positivity stalls initially absent hydrocarbon radicals.
            low=k==1 ? .2 : k<=n+1 ? -1e-7 : (k==size(u,1)-2 ? -1e20/_counterflow_Vscale : -1e20)
            high=k==1 ? 6. : k<=n+1 ? 1.00001 : (k==size(u,1)-2 ? 1e20/_counterflow_Vscale : 1e20)
            if use_cantera_step_bounds
                low,high=_cantera_counterflow_state_bounds(f,u,j,k)
            end
            if k==size(u,1)-1 && !use_cantera_step_bounds
                # Cantera's physical Lambda bounds, converted to stored Lambda/Lscale.
                low=-1e20/_counterflow_Lscale
                high=1e20/_counterflow_Lscale
            end
            low=_counterflow_control_bounds(low,k,size(u,1),n,correction_enabled,has_aux)
            within_bounds &= low<=u[k,j]<=high
            alpha=min(alpha,_counterflow_bound_fraction(u[k,j],step[k,j],low,high))
        end
        if !weighted_steady && step_converged && alpha==1 && _flame_policy_correction_norm(step,weights,f,newton_options)<1
            u .+= step
            _counterflow_interrupt!(interrupt,eval_count)
            return true
        end
        step_merit=_flame_policy_correction_norm(step,weights,f,newton_options)
        # A fresh small correction and componentwise backward error can certify
        # a root when the absolute residual is limited by state resolution.
        if !weighted_steady && scaled_convergence && refreshed && within_bounds && step_merit<1 &&
                _counterflow_constraints_converged(f,r,tolerance,w) &&
                all(i->abs(r[i])<=tolerance*residual_scales[i],eachindex(r))
            return true
        end
        accepted=false
        trial_merit=Inf
        # MultiNewton::dampStep returns a bound failure before evaluating trial
        # residuals when its exact bound fraction is below 1e-10.
        if alpha>=1e-10
            # Cantera's MultiNewton::dampStep: at most seven trials, each sqrt(2)
            # shorter. A deeper search only accepts round-off-level steps on
            # stiff trace species.
            for backtrack in 1:damping_trials
                @. trial=u+alpha*step
                counterflow_residual!(rt,f,trial,w;previous,dt,update_excess=false,stats=cs)
                contracts=false
                if all(isfinite,rt)
                    # Cantera accepts a damping when the next weighted correction
                    # s1 satisfies s1<1 or s1<s0 (MultiNewton.cpp).
                    copyto!(trial_correction,vec(rt))
                    _counterflow_newton_backsolve!(w,trial_correction)
                    trial_merit=_flame_policy_correction_norm(reshape(trial_correction,size(u)),weights,f,newton_options)
                    contracts = if residual_merit_damping
                        norm(rt)<norm(r)*(1-1e-4*alpha)
                    else
                        _newton_merit_accepts(newton_options,trial_merit,step_merit,true)
                    end
                end
                loglevel>2 && println("    backtrack ",backtrack," alpha=",alpha,
                    " trial_merit=",isfinite(trial_merit) ? trial_merit : -1.0)
                if contracts
                    u .= trial
                    _counterflow_interrupt!(interrupt,eval_count)
                    accepted=true; break
                end
                alpha/=damping_factor
            end
        end
        cantera_converged=_cantera_damped_step_converged(accepted,trial_merit)
        step_trace === nothing || push!(step_trace,(accepted,step_merit,trial_merit,cantera_converged))
        loglevel>1 && println("Counterflow Newton ",iteration," residual=",residualnorm," damping=",alpha)
        if !accepted
            if loglevel>2
                contrib=[(abs(step[i])/weights[(i-1)%size(u,1)+1],i) for i in eachindex(step)]
                sort!(contrib,rev=true)
                println("    stall: step_merit=",step_merit," top weighted step components:")
                B=size(u,1); names=vcat(["T"],f.gas.species_names,has_aux ? ["q","V","L","M"] : ["V","L","M"])
                for (ci,i) in contrib[1:min(6,length(contrib))]
                    k=(i-1)%B+1; j=(i-1)÷B+1
                    println("      ",names[k]," at node ",j,": |step|=",abs(step[i]),
                        " weight=",weights[k]," u=",u[k,j]," ratio=",ci)
                end
            end
            !weighted_steady && _damping_failure_fallback(accepted,trial_merit,weighted_converged && _counterflow_constraints_converged(f,r,tolerance,w)) && return true
            # Cantera retries a failed damped step with a fresh Jacobian when
            # the current one is stale (age>1), at most four times per solve; a
            # failure with a fresh Jacobian fails the solve (MultiNewton.cpp:271-283).
            if correction_enabled
                refreshed && return false
            else
                (w.jac_age<=1 || reevals>=jacobian_reevaluations) && return false
                reevals+=1
            end
            w.jac_age=21; continue
        end
        # Cantera's convergence is s1<1 after the damped step. Pseudo-time steps
        # stop there; steady solves keep polishing toward the residual tolerance
        # and fall back to it only when Newton cannot go further.
        if !correction_enabled && trial_merit<1
            previous===nothing || return true
            weighted_converged=true
        end
        # Reuse the accepted trial's residual and full properties at the
        # identical state.
        copyto!(r, rt)
        residual_valid = true
        if one_point_steady && refreshed && trial_merit<1
            polished_res=norm(r,Inf)
            polished_res<tolerance && _one_point_coupling_converged(f,u) && return true
            if polished_res<best_one_point_res && !isapprox(polished_res,best_one_point_res)
                best_one_point_res=polished_res
                one_point_polish=0
            else
                one_point_polish+=1
                one_point_polish>=8 && return false
            end
        end
        if weighted_steady
            if _cantera_damped_step_converged(accepted,trial_merit) &&
                    (!one_point_steady || (norm(r,Inf)<tolerance && _one_point_coupling_converged(f,u)))
                previous===nothing && (w.jac_age=0)
                return true
            end
        end
        (correction_enabled && !weighted_steady || one_point_steady) && trial_merit<1 && (w.jac_age=21)
    end
    _counterflow_interrupt!(interrupt,eval_count)
    counterflow_residual!(r,f,u,w;previous,dt,stats=cs)
    return weighted_converged && _counterflow_constraints_converged(f,r,tolerance,w)
end

function _counterflow_steady!(f;max_time_steps=800,timestep=Ref(_COUNTERFLOW_INITIAL_TIME_STEP),loglevel=0,
        growth_factor=1.5,growth_strategy=:fixed_growth,step_callback=nothing,analytic=true,
        newton_maxiters=0,transient_newton_maxiters=0,
        skip_dependent_transient=false,transient_update! = _counterflow_transient_update!,
        newton_options=NewtonPolicyOptions(),interrupt=nothing,eval_count=nothing,workspace=nothing)
    newton_options=_newton_policy(newton_options,newton_options.cantera_compatible)
    # One entry in both the flame's own stats and the family global.
    owned=_counterflow_stats(f)
    objs=(owned,COUNTERFLOW_STATS)
    snaps=[(s.newton_iterations,s.jacobians,s.time_steps,s.time_step_failures) for s in objs]
    for s in objs
        push!(s.grids,length(f.grid))
    end
    t0=time()
    converged=_counterflow_steady_impl!(f;max_time_steps,timestep,loglevel,
        growth_factor,growth_strategy,step_callback,analytic,newton_maxiters,
        transient_newton_maxiters,skip_dependent_transient,transient_update!,newton_options,interrupt,eval_count,workspace)
    for (s,snap) in zip(objs,snaps)
        push!(s.calls,(length(f.grid),timestep[],s.newton_iterations-snap[1],
            s.jacobians-snap[2],s.time_steps-snap[3],s.time_step_failures-snap[4],
            time()-t0,converged))
    end
    return converged
end

# Growth strategies compare Cantera's physical residuals, not the differently
# scaled rows used by the native Newton system (Flow1D::eval*).
_counterflow_growth_residual!(r,f,x,w;previous=nothing,dt=Inf) =
    counterflow_residual!(r,f,x,w;previous,dt)

function _counterflow_growth_residual!(r,f::CounterflowDiffusionFlame,x,w;previous=nothing,dt=Inf,update_excess=true)
    counterflow_residual!(r,f,x,w;previous,dt,update_excess)
    # Two-point control has different auxiliary/boundary equations.
    _has_control(f) && return r
    n,N=f.gas.n_species,length(f.grid)
    iv,il,im=n+2,n+3,n+4
    p=w.properties; z=f.grid
    for j in 1:N
        boundary=j==1 || j==N
        r[1,j]*=boundary || !isempty(f.fixed_temperature) ? 1000 : 1000/_flame_timescale
        r[iv,j]*=boundary ? _counterflow_Vscale : _counterflow_Vscale/_flame_timescale
        r[il,j]*=j==1 ? -1 : _counterflow_Lscale
        j<N && (r[im,j]/=-(z[j+1]-z[j]))
        if boundary
            # Cantera eliminates the largest species independently at each
            # inlet; native eliminates one species throughout the grid.
            flux=j==1 ? f.fuel_mass_flux : f.oxidizer_mass_flux
            yin=j==1 ? f.fuel_Y : f.oxidizer_Y
            for k in 1:n
                r[k+1,j]=j==1 ? flux*yin[k]-x[im,j]*x[k+1,j]-p.flux[k,1] :
                    p.flux[k,N-1]+x[im,j]*x[k+1,j]+flux*yin[k]
            end
            excess=j==1 ? w.excess_left : w.excess_right
            r[excess+1,j]=1-sum(@view x[2:n+1,j])
        else
            for k in 1:n
                r[k+1,j]/=_flame_timescale
            end
        end
    end
    return r
end

# Only a successfully completed steady solve can publish its factors. Check
# the old dt before resetting it: an early residual exit can leave a transient
# factor in the workspace without ever solving the steady linear system.
function _counterflow_steady_impl!(f;analytic=true,workspace=nothing,
        transient_update! = _counterflow_transient_update!,newton_options=NewtonPolicyOptions(),kwargs...)
    w=isnothing(workspace) ? _counterflow_workspace(f) : workspace
    policy=_newton_policy(newton_options,newton_options.cantera_compatible)
    reuse=policy.steady_convergence===:weighted_step
    key=f isa CounterflowDiffusionFlame && reuse && transient_update! === _counterflow_transient_update! ?
        _counterflow_jacobian_fingerprint(f,analytic) : nothing
    w.jac_valid &= key!==nothing && key===w.jac_fingerprint && w.jac_dt==Inf
    w.jac_age=0; w.jac_dt=Inf; w.jac_evals=0
    converged=false
    try
        converged=_counterflow_steady_iterations!(f,w;analytic,transient_update!,newton_options=policy,kwargs...)
        return converged
    finally
        w.jac_valid &= converged && key!==nothing && w.jac_dt==Inf
        w isa CounterflowWorkspace && (w.jac_fingerprint=w.jac_valid ? key : nothing)
    end
end

function _counterflow_steady_iterations!(f,w;max_time_steps=800,timestep=Ref(_COUNTERFLOW_INITIAL_TIME_STEP),loglevel=0,
        growth_factor=1.5,growth_strategy=:fixed_growth,step_callback=nothing,analytic=true,
        newton_maxiters=0,transient_newton_maxiters=0,
        skip_dependent_transient=false,transient_update! = _counterflow_transient_update!,
        newton_options=NewtonPolicyOptions(),interrupt=nothing,eval_count=nothing)
    interrupt !== nothing && isnothing(eval_count) && (eval_count = Ref(0))
    # A mechanism's rate coefficients can be edited between solves at the
    # same temperature. Start with the same cold rate cache as a new workspace.
    for cache in w.properties.rate_caches
        cache.temperature=NaN
    end
    cs=_counterflow_stats(f)
    # A failed steady trial must not replace the pseudo-time state; Cantera
    # writes trials to a separate vector (SteadyStateSystem::solve).
    (; checkpoint,previous,growth_residual)=w.scratch
    copyto!(checkpoint,f.state)
    _counterflow_newton!(f,w;loglevel,analytic,maxiters=newton_maxiters,
        skip_dependent_transient,transient_update!,newton_options,interrupt,eval_count) && return true
    cs.steady_failures+=1; COUNTERFLOW_STATS.steady_failures+=1
    copyto!(f.state,checkpoint)
    dt=timestep[]; iterations=Ref(0)
    successful_steps=0
    accepted_steps=0
    attempts=0
    residual_at!(r,x,previous,dt)=_counterflow_growth_residual!(r,f,x,w;previous,dt)
    failures=0
    retry_attempt=0
    while accepted_steps<max_time_steps
        attempts+=1
        copyto!(previous,f.state)
        j0=w.jac_evals
        if _counterflow_newton!(f,w;previous,dt,analytic,iterations,
                maxiters=transient_newton_maxiters,skip_dependent_transient,transient_update!,newton_options,interrupt,eval_count)
            cs.time_steps+=1; COUNTERFLOW_STATS.time_steps+=1
            failures=0
            # Cantera grows dt only when the step evaluated no Jacobian
            # (SteadyStateSystem::timeStep: m_jac->nEvals()==j0).
            w.jac_evals==j0 && (dt*=_timestep_growth(residual_at!,growth_residual,growth_strategy,growth_factor,
                previous,f.state,dt,iterations[]))
            dt=min(dt,1e8); timestep[]=dt
            step_callback===nothing || step_callback(dt)
            successful_steps+=1
            accepted_steps+=1
            # Cantera's timeStep(nsteps) is checked after each accepted time step,
            # before another steady Newton solve can start.
            accepted_steps>=max_time_steps && return false
            if _counterflow_retry_steady(successful_steps)
                retry=(successful_steps,attempts-retry_attempt)
                push!(cs.steady_retries,retry); push!(COUNTERFLOW_STATS.steady_retries,retry)
                retry_attempt=attempts
                loglevel>0 && println("Counterflow transient ",successful_steps," dt=",dt)
                copyto!(checkpoint,f.state)
                _counterflow_newton!(f,w;loglevel,analytic,maxiters=newton_maxiters,
                    skip_dependent_transient,transient_update!,newton_options,interrupt,eval_count) && return true
                copyto!(f.state,checkpoint)
                successful_steps=0
                failures=0
            end
        else
            f.state .= previous
            failures+=1
            cs.time_step_failures+=1; COUNTERFLOW_STATS.time_step_failures+=1
            if failures>2
                # SteadyStateSystem::timeStep: the third successive failure
                # resetBadValues clips negative species instead of cutting dt.
                loglevel>0 && println("Resetting negative species concentrations")
                _counterflow_reset_species!(f.state,size(w.source_gradient,1))
                failures=0
            else
                dt*=.5; timestep[]=dt
                dt>=1e-16 || return false
            end
        end
    end
    return false
end

# Flow1D::resetBadValues: clip negative mass fractions and renormalize each
# node. Counterflow species rows are 2:n+1; V, Lambda and flux rows keep
# their signed values, so _flame_reset_species! does not apply here.
function _counterflow_reset_species!(u,n)
    @inbounds for j in axes(u,2)
        total=0.0
        for k in 2:n+1
            u[k,j]<0 && (u[k,j]=0.0)
            total+=u[k,j]
        end
        total>0 && (@views u[2:n+1,j]./=total)
    end
    return u
end

function _check_counterflow_refine_criteria(ratio,slope,curve,prune)
    isfinite(ratio) && ratio>1 && 0<slope<=1 && 0<curve<=1 || throw(ArgumentError("invalid refinement criteria"))
    isfinite(prune) && prune<=min(slope,curve) || throw(ArgumentError("invalid pruning criterion"))
end

function _counterflow_reset!(f,grid)
    _invalidate_counterflow_jacobian!(f)
    initialized=CounterflowDiffusionFlame(f.gas;
        fuel=mole_fractions(f.gas,f.fuel_Y;basis=:mass),
        oxidizer=mole_fractions(f.gas,f.oxidizer_Y;basis=:mass),
        mdot_fuel=f.fuel_mass_flux,mdot_oxidizer=f.oxidizer_mass_flux,
        T_fuel=f.fuel_temperature,T_oxidizer=f.oxidizer_temperature,P=f.pressure,grid)
    f.grid=initialized.grid
    f.state=initialized.state
    f.anchor=1
    empty!(f.fixed_temperature)
    return f
end

"""
Solve the native axisymmetric counterflow diffusion flame. With `auto=true`,
recover failed or extinguished solves using the native prescribed initial
temperature profile and progressively finer initial grids, refining within
each attempt. For multicomponent transport or Soret diffusion, first try the
ladder with mixture-averaged transport and Soret disabled. If that ladder
fails, retry from the original state with the requested transport. Failure to
find a burning solution raises an error and leaves `converged=false`.
With `auto=false`, a converged extinguished state is returned for extinction
continuation. Two-point control always retains the current branch and disables
automatic reinitialization; call `set_two_point_control!` to choose new targets.
Time-step controls (`time_step_growth_factor`, `time_step_growth_strategy`,
`time_step_callback`, `time_step_regrid`, `jacobian_mode`) are as for premixed flames.

Pass `interrupt=count -> ...` to inspect the current flame state from the first
Newton evaluation through time stepping, automatic recovery and refinement.
The count starts at one for each solve and advances on current-state evaluations
and accepted updates. Trial and finite-difference states are excluded. The
callback's return value is ignored. Throw a custom exception to stop the solve
with the current state in `f.state` and `f.converged == false`.

Diffusion solves evolve every species equation at interior nodes and enforce
species closure only at the boundary excess species, matching Cantera's
algebraic-row handling. The Nakamura diffusion case is substantially more
expensive with this correct handling; performance work is tracked separately.
See `audit.md` and `verify.md` for source references and measured validation.
`:residual_ratio` growth is supported for this diffusion kind only among the
counterflow kinds; premixed, twin-premixed, and stagnation require Cantera
boundary-residual parity before using it.

The eight most recently used diffusion flames can retain a workspace. The cache
checks object identity for reaction and multicomponent transport data. Edits
inside these objects can affect reuse and convergence rate. Residual evaluations
still use the current model and the usual convergence criteria.

The default linear solver is `:banded`. Pass `linear_solver=:block_tridiagonal`
to factor the three grid stencil blocks per node with block elimination.
Newton corrections use one iterative refinement step with a compensated
linear residual. The solver reuses its private blocks across grid refinement.
"""
function solve!(f::CounterflowDiffusionFlame;kwargs...)
    try
        return _solve_counterflow_diffusion!(f;kwargs...)
    catch
        _invalidate_counterflow_jacobian!(f)
        rethrow()
    end
end

const _COUNTERFLOW_SOLVE_GENERATION=WeakKeyDict{CounterflowDiffusionFlame,Int}()
const _COUNTERFLOW_SOLVE_GENERATION_LOCK=ReentrantLock()
function _counterflow_solve_generation(f::CounterflowDiffusionFlame)
    lock(_COUNTERFLOW_SOLVE_GENERATION_LOCK) do
        return get(_COUNTERFLOW_SOLVE_GENERATION,f,0)
    end
end
function _bump_counterflow_solve_generation!(f::CounterflowDiffusionFlame)
    lock(_COUNTERFLOW_SOLVE_GENERATION_LOCK) do
        g=get(_COUNTERFLOW_SOLVE_GENERATION,f,0)+1
        _COUNTERFLOW_SOLVE_GENERATION[f]=g
        return g
    end
end

function _counterflow_refine_passes!(f, steady!, retry_on_regrid!; refine_grid, loglevel,
        initial_time_step, timestep, check_extinct, refine!)
    regrids=0
    for pass in 1:40
        (!refine_grid || !refine!(f)) && return (:ok, nothing)
        timestep[]=initial_time_step
        loglevel>0 && println("Counterflow solve on ",length(f.grid)," points")
        success,regrids=retry_on_regrid!(f,steady!(f),regrids)
        success || return (:failed, "native counterflow solver failed on $(length(f.grid)) points")
        check_extinct && extinct(f) && return (:extinct, "counterflow flame extinguished during refinement")
    end
    return (:pass_limit, "counterflow refinement did not finish")
end

function _solve_counterflow_diffusion!(f::CounterflowDiffusionFlame;refine_grid=true,ratio=4.,slope=.2,curve=.3,prune=0.,
        max_points=1200,max_time_steps=800,loglevel=0,linear_solver::Symbol=:banded,
        initial_time_step=_COUNTERFLOW_INITIAL_TIME_STEP,auto=true,
        time_step_growth_factor=1.5,time_step_growth_strategy=:fixed_growth,
        time_step_callback=nothing,time_step_regrid=0,jacobian_mode=:auto,interrupt=nothing,
        _transient_update! = _counterflow_transient_update!,
        _steady_solve = _counterflow_steady!, _refine! = _refine_flame!,
        newton_options=nothing,cantera_compatible::Bool=false)
    _check_counterflow_refine_criteria(ratio,slope,curve,prune)
    _check_counterflow_linear_solver(linear_solver)
    isfinite(initial_time_step) && initial_time_step>0 || throw(ArgumentError("positive finite initial time step required"))
    cantera_compatible && (jacobian_mode = :auto)
    _check_timestep_controls(time_step_growth_factor,time_step_growth_strategy,time_step_regrid,jacobian_mode)
    if _has_one_point_control(f)
        _validate_one_point_grid(f)
        auto=false
    end
    newton_options = _newton_policy(newton_options,cantera_compatible)
    reset!(_counterflow_stats(f))  # per-flame counters report this solve only
    _bump_counterflow_solve_generation!(f)
    _counterflow_stats(f).last_solve_options=(;jacobian_mode,newton_options,linear_solver,
        staged_ladder=false,auto,refine_grid,ratio,slope,curve,prune,max_points,
        max_time_steps,loglevel,initial_time_step,time_step_growth_factor,
        time_step_growth_strategy,time_step_callback,time_step_regrid)
    controls=(;growth_factor=time_step_growth_factor,growth_strategy=time_step_growth_strategy,
        step_callback=time_step_callback,analytic=jacobian_mode!==:finite_difference,newton_options,
        interrupt,eval_count=isnothing(interrupt) ? nothing : Ref(0))
    timestep=Ref(Float64(initial_time_step))
    # Opt-in factors live only for this call. Reuse their individual blocks
    # across grid refinement without overlapping two large allocations.
    linear_solver === :block_tridiagonal && _release_counterflow_workspace!(f)
    private_work = nothing
    function steady!(flow)
        workspace_arg = if linear_solver === :block_tridiagonal
            if isnothing(private_work)
                private_work = CounterflowWorkspace(flow;linear_solver)
            elseif size(private_work.perturbed) != size(flow.state) ||
                    !_flame_workspace_matches(private_work.properties,_counterflow_property_adapter(flow))
                a = _resize_blocks!(private_work.blocks,length(flow.grid))
                private_work = _counterflow_workspace_with_blocks(flow,a)
            end
            (;workspace=private_work)
        else
            (;)
        end
        return _steady_solve(flow;max_time_steps,timestep,loglevel,controls...,workspace_arg...,
            newton_maxiters=newton_options.counterflow_steady_maxiters,
            transient_newton_maxiters=newton_options.counterflow_transient_maxiters,
            transient_update! = _transient_update!)
    end
    if !isnothing(f.control_points)
        isempty(f.fixed_temperature) || throw(ArgumentError("two-point control conflicts with fixed_temperature"))
        zL,_,zR,_=f.control_points
        f.grid[1]<zL<zR<f.grid[end] && zL in f.grid && zR in f.grid ||
            throw(ArgumentError("two distinct interior control coordinates must remain on the grid"))
        auto=false
    end
    f.converged=false
    initial_N=length(f.grid)
    attempts=auto && refine_grid ? unique(vcat(initial_N,[N for N in (12,24,48) if N>initial_N])) : [initial_N]
    zmin,zmax=f.grid[1],f.grid[end]
    refine!(flow)=_refine!(flow;ratio,slope,curve,prune,max_points)
    function retry_on_regrid!(flow,success,regrids)
        while !success && refine_grid && regrids<time_step_regrid && refine!(flow)
            regrids+=1
            _counterflow_stats(flow).regrids+=1
            COUNTERFLOW_STATS.regrids+=1
            timestep[]=initial_time_step
            loglevel>0 && println("Counterflow regrid retry on ",length(flow.grid)," points")
            success=steady!(flow)
        end
        return success,regrids
    end
    refine_passes!(flow;check_extinct)=_counterflow_refine_passes!(flow,steady!,retry_on_regrid!;
        refine_grid,loglevel,initial_time_step,timestep,check_extinct,refine!)
    function solve_on_grid!(flow)
        timestep[]=initial_time_step
        loglevel>0 && println("Counterflow solve on ",length(flow.grid)," points")
        return steady!(flow)
    end
    function solve_ladder!(flow)
        last_error=auto ? "native counterflow solver did not find a burning solution" :
            "native counterflow continuation solver did not converge"
        for (attempt,N) in enumerate(attempts)
            regrids=0
            N<=max_points || error("counterflow initialization exceeds max_points=$max_points")
            if attempt>1
                _counterflow_reset!(flow,collect(range(zmin,zmax;length=N)))
            end
            success=solve_on_grid!(flow)
            if auto && (!success || extinct(flow))
                _counterflow_stats(flow).recoveries+=1
                COUNTERFLOW_STATS.recoveries+=1
                loglevel>0 && println("Recovering with the native initial temperature profile")
                _counterflow_reset!(flow,copy(flow.grid))
                flow.fixed_temperature=temperature(flow)
                timestep[]=initial_time_step
                success=try
                    steady!(flow)
                finally
                    empty!(flow.fixed_temperature)
                end
                if success
                    timestep[]=initial_time_step
                    success=steady!(flow)
                end
            end
            success,_=retry_on_regrid!(flow,success,regrids)
            if !success || (auto && extinct(flow))
                last_error=auto ? "native counterflow solver did not find a burning solution" :
                    "native counterflow continuation solver did not converge"
                continue
            end
            status,last_error=refine_passes!(flow;check_extinct=auto)
            status===:ok && return nothing
        end
        return last_error
    end
    staged_transport=auto && (f.transport_model===:multicomponent || f.soret_enabled)
    if staged_transport
        saved_model,saved_soret=f.transport_model,f.soret_enabled
        saved_grid0=copy(f.grid)
        saved_state0=copy(f.state)
        saved_anchor0=f.anchor
        mix_error=try
            f.transport_model=:mixture_averaged
            f.soret_enabled=false
            _invalidate_counterflow_jacobian!(f)
            solve_ladder!(f)
        finally
            f.transport_model=saved_model
            f.soret_enabled=saved_soret
            _invalidate_counterflow_jacobian!(f)
        end
        if isnothing(mix_error)
            success,_=retry_on_regrid!(f,solve_on_grid!(f),0)
            success || error("native counterflow solver failed on $(length(f.grid)) points")
            _,last_error=refine_passes!(f;check_extinct=false)
        else
            loglevel>0 && println("Retrying the counterflow ladder with requested transport")
            f.grid=copy(saved_grid0)
            f.state=copy(saved_state0)
            f.anchor=saved_anchor0
            empty!(f.fixed_temperature)
            timestep[]=initial_time_step
            last_error=solve_ladder!(f)
        end
    else
        last_error=solve_ladder!(f)
    end
    isnothing(last_error) || error(last_error)
    if !isnothing(f.control_points)
        f.fuel_mass_flux=f.state[end,1]
        f.oxidizer_mass_flux=-f.state[end,end]
    elseif _has_one_point_control(f)
        _store_one_point_fluxes!(f)
    end
    f.converged=true
    return f
end

export CounterflowDiffusionFlame, CounterflowWorkspace, CounterflowStats, COUNTERFLOW_STATS, counterflow_residual!, spread_rate, pressure_curvature, extinct
export set_radiation!, radiation_source, radiative_heat_loss

export set_two_point_control!, disable_two_point_control!
export set_one_point_control!, disable_one_point_control!

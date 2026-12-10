# SI charge per mole. Electrolyte concentration uses mol/m³.
const _ELECTROLYTE_FARADAY = 1.602176634e-19 * 6.02214076e23

"""
    PorousElectrolyteSaltTransport(; thicknesses, porosities, effective_diffusivities,
                                    transference_number, cells_per_layer)

A conservative through-thickness finite-volume model of a fixed porous
electrolyte. Supply negative-electrode, separator, and positive-electrode
values in that order. Thickness is in m, porosity is dimensionless, and
effective diffusivity is in m²/s and already includes the porous transport
correction. The cation transference number is shared by all three layers.
`cells_per_layer` can be one integer or three integers.

The state holds cell-average concentrations per m³ of electrolyte. A
prescribed areal cell current sets uniform and opposite electrolyte current
sources in the two electrodes. Both collectors have zero electrolyte flux.
"""
struct PorousElectrolyteSaltTransport
    cells_per_layer::NTuple{3,Int}
    transference_number::Float64
    face_positions::Vector{Float64}
    pore_lengths::Vector{Float64}
    face_conductances::Vector{Float64}
    interface_resistances_left::NTuple{2,Float64}
    current_fractions::Vector{Float64}
    source_per_current::Vector{Float64}
    operator::Tridiagonal{Float64,Vector{Float64}}
end

function PorousElectrolyteSaltTransport(; thicknesses, porosities, effective_diffusivities,
                                        transference_number, cells_per_layer)
    length(thicknesses) == length(porosities) == length(effective_diffusivities) == 3 ||
        throw(ArgumentError("supply all three electrolyte layers"))
    counts = cells_per_layer isa Integer ? ntuple(_ -> cells_per_layer, 3) : Tuple(cells_per_layer)
    length(counts) == 3 && all(n -> n isa Integer && n > 0, counts) ||
        throw(ArgumentError("positive integer cell count required in each layer"))
    counts = Int.(counts)
    thickness = Float64.(thicknesses)
    porosity = Float64.(porosities)
    diffusivity = Float64.(effective_diffusivities)
    all(x -> isfinite(x) && x > 0, thickness) &&
        all(x -> isfinite(x) && x > 0, diffusivity) ||
        throw(ArgumentError("positive finite layer thicknesses and diffusivities required"))
    all(x -> 0 < x <= 1, porosity) ||
        throw(ArgumentError("porosities must be in (0, 1]"))
    transference = Float64(transference_number)
    0 <= transference <= 1 || throw(ArgumentError("transference number must be in [0, 1]"))

    widths = vcat((fill(thickness[k]/counts[k], counts[k]) for k in 1:3)...)
    pore_lengths = vcat((fill(porosity[k]*thickness[k]/counts[k], counts[k]) for k in 1:3)...)
    half_resistances = vcat((fill((thickness[k]/counts[k])/diffusivity[k]/2, counts[k])
                            for k in 1:3)...)
    conductances = 1.0 ./ (half_resistances[1:end-1] .+ half_resistances[2:end])
    faces = [0.0; cumsum(widths)]
    all(isfinite, faces) && all(>(0), diff(faces)) &&
        all(>(0), pore_lengths) && all(x -> isfinite(x) && x > 0, conductances) ||
        throw(ArgumentError("electrolyte mesh or face conductances are not representable"))
    left = conductances ./ pore_lengths[2:end]
    right = conductances ./ pore_lengths[1:end-1]
    diagonal = -[0.0; left]-[right; 0.0]
    all(isfinite, diagonal) || throw(ArgumentError("nonfinite electrolyte diffusion operator"))
    count_n, count_s, count_p = counts
    interface_resistances_left = (half_resistances[count_n], half_resistances[count_n+count_s])
    current_fractions = [range(0.0, 1.0; length=count_n+1); ones(count_s);
        range(1.0, 0.0; length=count_p+1)[2:end]]
    total_source = (1-transference)/_ELECTROLYTE_FARADAY
    source_per_current = [fill(total_source/count_n, count_n); zeros(count_s);
        fill(-total_source/count_p, count_p)]
    return PorousElectrolyteSaltTransport(counts, transference, faces, pore_lengths, conductances,
        interface_resistances_left, current_fractions, source_per_current,
        Tridiagonal(left,diagonal,right))
end

function _electrolyte_current_value(value)
    value isa Real && isfinite(value) || throw(ArgumentError("finite areal current density required"))
    return value
end

_electrolyte_current_input(value::Real) = _electrolyte_current_value(Float64(value))
_electrolyte_current_input(callback) = callback
_electrolyte_current_at(value::Real, t) = value
_electrolyte_current_at(callback, t) = _electrolyte_current_value(callback(t))

"""
    electrolyte_salt_problem(model, tspan; initial_concentration, current_density=0)

Prepare the electrolyte salt ODE, its state Jacobian, and an accepted-state
domain check. Concentrations are in mol/m³ of electrolyte. Supply a uniform
initial concentration or one cell average per cell. `current_density` is a
signed constant in A/m² or a callable of time in seconds. Positive current
produces salt in the negative electrode and consumes it in the positive
electrode. For a current switch, restart from the last cell averages or pass
the switch time to the integrator.
"""
function electrolyte_salt_problem(model::PorousElectrolyteSaltTransport, tspan;
                                  initial_concentration, current_density=0.0)
    length(tspan) == 2 && all(isfinite, tspan) && tspan[2] > tspan[1] ||
        throw(ArgumentError("finite increasing integration interval required"))
    n = length(model.pore_lengths)
    u0 = initial_concentration isa Real ? fill(Float64(initial_concentration), n) :
        collect(Float64, initial_concentration)
    length(u0) == n || throw(DimensionMismatch("electrolyte concentration state length"))
    isoutofdomain(u, p, t) = any(value -> !isfinite(value) || value < 0, u)
    isoutofdomain(u0, nothing, first(tspan)) &&
        throw(ArgumentError("finite nonnegative initial concentrations required"))
    current = _electrolyte_current_input(current_density)
    function rhs!(du, u, p, t)
        length(du) == length(u) == n || throw(DimensionMismatch("electrolyte concentration state length"))
        I = _electrolyte_current_at(current, t)
        @. du = I*model.source_per_current
        for k in eachindex(model.face_conductances)
            flux = model.face_conductances[k] * (u[k]-u[k+1])
            du[k] -= flux
            du[k+1] += flux
        end
        du ./= model.pore_lengths
        return nothing
    end
    jacobian!(J, u, p, t) = (J .= model.operator; nothing)
    zero_time_gradient!(du, u, p, t) = (fill!(du, 0); nothing)
    return (; f=rhs!, jac=jacobian!, tgrad=current isa Real ? zero_time_gradient! : nothing,
        u0, tspan=(float(tspan[1]),float(tspan[2])), p=nothing, isoutofdomain)
end

"""
    solve_electrolyte_salt(model, tspan; integrator, initial_concentration, current_density=0, kwargs...)

Integrate the conservative salt equation through a caller-owned integrator.
"""
function solve_electrolyte_salt(model::PorousElectrolyteSaltTransport, tspan;
                                integrator, initial_concentration, current_density=0.0, kwargs...)
    return integrator(electrolyte_salt_problem(model,tspan; initial_concentration,current_density);
        kwargs...)
end

"""
    electrolyte_salt_properties(model, concentration; current_density=0)

Return mesh face positions (m), electrolyte interface concentrations and
pore-average concentration (mol/m³), and salt inventory per unit cross-sectional
area (mol/m²). The diffusive and total lithium-ion fluxes are at the mesh faces
(mol/m²/s), positive from the negative to the positive current collector. Pass
the areal current density at this state to include migration in the total flux.
"""
function electrolyte_salt_properties(model::PorousElectrolyteSaltTransport, concentration;
                                     current_density=0.0)
    length(concentration) == length(model.pore_lengths) ||
        throw(DimensionMismatch("electrolyte concentration state length"))
    I = _electrolyte_current_value(current_density)
    diffusive_flux = [0.0; -model.face_conductances .* diff(concentration); 0.0]
    lithium_ion_flux = diffusive_flux + (model.transference_number*I/_ELECTROLYTE_FARADAY) .* model.current_fractions
    n, s, _ = model.cells_per_layer
    interfaces = (n,n+s)
    interface_concentrations = ntuple(2) do j
        k = interfaces[j]
        concentration[k]-diffusive_flux[k+1]*model.interface_resistances_left[j]
    end
    salt_inventory = dot(model.pore_lengths,concentration)
    return (; face_positions=copy(model.face_positions), interface_concentrations,
        pore_average_concentration=salt_inventory/sum(model.pore_lengths), salt_inventory,
        diffusive_flux, lithium_ion_flux)
end

export PorousElectrolyteSaltTransport, electrolyte_salt_problem, solve_electrolyte_salt
export electrolyte_salt_properties

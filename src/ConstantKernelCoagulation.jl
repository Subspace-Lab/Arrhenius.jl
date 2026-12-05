"""
    ConstantKernelCoagulation(number_concentrations; monomer_mass, collision_kernel)

A closed, homogeneous particle population undergoing binary coagulation with
constant symmetric collision kernel `collision_kernel` (m³/s). Entry `k` of
`number_concentrations` is the initial number of clusters per m³ with mass
`k * monomer_mass` (kg). Initial concentrations are copied.

Clusters larger than the last resolved mass are represented by their total
number concentration and mass density. These two moments exactly account for
the unresolved collisions that affect the resolved bins for a constant
kernel. The model includes coagulation only.
"""
struct ConstantKernelCoagulation
    number_concentrations::Vector{Float64}
    monomer_mass::Float64
    collision_kernel::Float64

    function ConstantKernelCoagulation(number_concentrations::AbstractVector{<:Real};
                                       monomer_mass, collision_kernel)
        concentrations = collect(Float64, number_concentrations)
        isempty(concentrations) && throw(ArgumentError("at least one cluster size is required"))
        any(x -> !isfinite(x) || x < 0, concentrations) &&
            throw(ArgumentError("number concentrations must be finite and nonnegative"))
        mass, kernel = Float64(monomer_mass), Float64(collision_kernel)
        isfinite(mass) && mass > 0 || throw(ArgumentError("monomer mass must be finite and positive"))
        isfinite(kernel) && kernel >= 0 ||
            throw(ArgumentError("collision kernel must be finite and nonnegative"))
        isfinite((2length(concentrations))*mass) ||
            throw(ArgumentError("cluster masses must be finite"))
        return new(concentrations, mass, kernel)
    end
end

"""
    coagulation_state(model)

Return an independent initial state containing the resolved number
concentrations (m⁻³), followed by overflow number concentration (m⁻³) and
overflow mass density (kg/m³). Both overflow coordinates start at zero.
"""
coagulation_state(model::ConstantKernelCoagulation) =
    vcat(model.number_concentrations, 0.0, 0.0)

"""
    coagulation_rhs(model)

Prepare the in-place callback `f(dstate, state, p, t)`. It evaluates the
polynomial on signed solver trial states. To check accepted states, use the
domain predicate from [`coagulation_problem`](@ref).
"""
function coagulation_rhs(model::ConstantKernelCoagulation)
    bins = length(model.number_concentrations)
    kernel, monomer_mass = model.collision_kernel, model.monomer_mass
    return function (du, u, p, t)
        length(du) == length(u) == bins+2 || throw(DimensionMismatch("coagulation state length"))
        fill!(du, 0)
        iszero(kernel) && return nothing

        overflow_number = u[bins+1]
        loss_frequency = kernel * sum(@view u[1:bins+1])
        resolved_mass = zero(eltype(du))
        for i in 1:bins
            du[i] = -loss_frequency*u[i]
            resolved_mass += (i*monomer_mass)*u[i]
        end

        # Unordered cluster pairs. Identical clusters contribute half the event
        # rate because the loss term already counts both consumed clusters.
        for i in 1:bins
            rate_factor = kernel*u[i]
            for j in i:bins
                rate = (i == j ? rate_factor/2 : rate_factor)*u[j]
                product = i+j
                if product <= bins
                    du[product] += rate
                else
                    du[bins+1] += rate
                    du[bins+2] += (product*monomer_mass)*rate
                end
            end
        end

        tail_collision_frequency = kernel*overflow_number
        du[bins+1] -= (tail_collision_frequency/2)*overflow_number
        du[bins+2] += tail_collision_frequency*resolved_mass
        return nothing
    end
end

function _coagulation_jacobian!(J, u, model, bins)
    size(J) == (bins+2,bins+2) && length(u) == bins+2 ||
        throw(DimensionMismatch("coagulation Jacobian must match the state"))
    fill!(J, 0)
    kernel, monomer_mass = model.collision_kernel, model.monomer_mass
    iszero(kernel) && return nothing

    loss_frequency = kernel * sum(@view u[1:bins+1])
    overflow_number = u[bins+1]
    for i in 1:bins
        loss_derivative = -kernel*u[i]
        for j in 1:bins+1
            J[i,j] = loss_derivative
        end
        J[i,i] -= loss_frequency
        for j in 1:i-1
            J[i,j] += kernel*u[i-j]
        end
    end

    for j in 1:bins
        cluster_mass = j*monomer_mass
        J[bins+2,j] = (kernel*overflow_number)*cluster_mass
        J[bins+2,bins+1] += (kernel*u[j])*cluster_mass
        for i in bins-j+1:bins
            frequency = kernel*u[i]
            J[bins+1,j] += frequency
            J[bins+2,j] += ((i+j)*monomer_mass)*frequency
        end
    end
    J[bins+1,bins+1] = -(kernel*overflow_number)
    return nothing
end

"""
    coagulation_problem(model, tspan; initial_state=coagulation_state(model))

Prepare an autonomous ODE for a caller-owned integrator, including an analytic
`jac`, a zero `tgrad`, and an `isoutofdomain` callback that rejects negative or
nonfinite states. Pass a prior state as `initial_state` to restart while retaining
the accumulated overflow moments. Choose solver tolerances for the number and
mass coordinates in their respective units.
"""
function coagulation_problem(model::ConstantKernelCoagulation, tspan;
                             initial_state=coagulation_state(model))
    length(tspan) == 2 && all(isfinite, tspan) && tspan[2] > tspan[1] ||
        throw(ArgumentError("finite increasing integration interval required"))
    bins = length(model.number_concentrations)
    length(initial_state) == bins+2 || throw(DimensionMismatch("coagulation state length"))
    isoutofdomain = (u,p,t) -> any(x -> !isfinite(x) || x < 0, u)
    u0 = collect(Float64, initial_state)
    isoutofdomain(u0, nothing, first(tspan)) && throw(ArgumentError("invalid coagulation state"))
    minimum_tail_mass = ((bins+1)*model.monomer_mass)*u0[bins+1]
    isfinite(minimum_tail_mass) &&
        (u0[bins+2] >= minimum_tail_mass || isapprox(u0[bins+2], minimum_tail_mass; rtol=16eps(Float64))) &&
        !(iszero(u0[bins+1]) && !iszero(u0[bins+2])) ||
        throw(ArgumentError("overflow mass must be consistent with its number concentration"))
    return (; f=coagulation_rhs(model), jac=(J,u,p,t)->_coagulation_jacobian!(J,u,model,bins),
        tgrad=(du,u,p,t)->(fill!(du,0); nothing), u0,
        tspan=(float(tspan[1]), float(tspan[2])), p=nothing, isoutofdomain)
end

"""
    solve_coagulation(model, tspan; integrator, initial_state=coagulation_state(model), kwargs...)

Integrate using `integrator(coagulation_problem(...); kwargs...)`.
"""
function solve_coagulation(model::ConstantKernelCoagulation, tspan; integrator,
                           initial_state=coagulation_state(model), kwargs...)
    return integrator(coagulation_problem(model, tspan; initial_state); kwargs...)
end

"""
    coagulation_diagnostics(model, state=coagulation_state(model))

Return resolved cluster masses (kg) and number concentrations (m⁻³), overflow
number concentration (m⁻³) and mass density (kg/m³), and the total number
concentration and mass density including overflow.
"""
function coagulation_diagnostics(model::ConstantKernelCoagulation,
                                 state=coagulation_state(model))
    bins = length(model.number_concentrations)
    length(state) == bins+2 || throw(DimensionMismatch("coagulation state length"))
    cluster_masses = model.monomer_mass .* (1:bins)
    number_concentrations = state[1:bins]
    overflow_number_concentration = state[bins+1]
    overflow_mass_density = state[bins+2]
    total_number_concentration = sum(number_concentrations)+overflow_number_concentration
    total_mass_density = dot(cluster_masses,number_concentrations)+overflow_mass_density
    return (; cluster_masses, number_concentrations, overflow_number_concentration,
        overflow_mass_density, total_number_concentration, total_mass_density)
end

export ConstantKernelCoagulation, coagulation_state, coagulation_rhs, coagulation_problem
export solve_coagulation, coagulation_diagnostics

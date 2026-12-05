function _reduction_input(path, phase)
    root = YAML.load_file(path)
    root isa AbstractDict || throw(ArgumentError("mechanism YAML must contain a mapping"))
    phases = get(root, "phases", [])
    phases isa AbstractVector && !isempty(phases) && all(p -> p isa AbstractDict, phases) ||
        throw(ArgumentError("at least one mechanism phase mapping is required"))
    names = [get(p, "name", nothing) for p in phases]
    length(unique(names)) == length(names) && all(n -> n isa AbstractString, names) ||
        throw(ArgumentError("mechanism phases must have unique names"))
    if isnothing(phase)
        length(phases) == 1 || throw(ArgumentError("select a phase explicitly for a multiphase mechanism"))
        selected = only(phases)
    else
        index = findfirst(==(String(phase)), names)
        isnothing(index) && throw(ArgumentError("selected phase $phase is not in the mechanism"))
        selected = phases[index]
    end
    get(selected, "thermo", nothing) == "ideal-gas" ||
        throw(ArgumentError("reaction reduction requires a local ideal-gas phase"))
    get(selected, "kinetics", "gas") in ("gas", "bulk") ||
        throw(ArgumentError("reaction reduction requires gas kinetics"))
    get(selected, "reactions", "all") == "all" ||
        throw(ArgumentError("reaction reduction requires the root reactions section without selectors"))
    species = get(selected, "species", nothing)
    (species == "all" || (species isa AbstractVector && all(s -> s isa AbstractString, species))) ||
        throw(ArgumentError("reaction reduction requires locally defined species"))
    elements = get(selected, "elements", nothing)
    elements isa AbstractVector && all(e -> e isa AbstractString, elements) ||
        throw(ArgumentError("reaction reduction requires local element names"))
    known_phase_keys = ("name", "thermo", "kinetics", "elements", "species", "reactions",
        "transport", "state", "description", "note", "deprecated", "skip-undeclared-elements",
        "skip-undeclared-third-bodies", "explicit-third-body-duplicates")
    all(k -> k in known_phase_keys, keys(selected)) ||
        throw(ArgumentError("reaction reduction cannot resolve extra phase keys, including indexed rate multipliers"))
    !haskey(root, "extensions") && !haskey(root, "rate-multipliers") ||
        throw(ArgumentError("reaction reduction does not support extensions or indexed rate multipliers"))
    raw = get(root, "reactions", [])
    raw isa AbstractVector && all(r -> r isa AbstractDict, raw) ||
        throw(ArgumentError("root reactions must be a list of mappings"))
    offset = Int(!isempty(raw) && length(first(raw)) == 1 && haskey(first(raw), "units"))
    return root, selected, raw[(1+offset):end], raw[1:offset]
end

function _reduction_candidates(reactions, species, candidates)
    index = Dict(name => i for (i, name) in enumerate(species))
    groups = Dict{Tuple,Vector{Int}}()
    eligible = falses(length(reactions))
    marked = falses(length(reactions))
    for (i, reaction) in enumerate(reactions)
        lhs, rhs, _, collider = _gas_reaction_equation(get(reaction, "equation", nothing),
                                                      index, "reaction $i")
        # Net participants ignore inert collider entries. Coarse grouping
        # keeps potential duplicate partners together, including scaled and
        # reversed formulas. Shared species and specialized rates are kept.
        key = Tuple(findall(lhs .!= rhs))
        push!(get!(groups, key, Int[]), i)
        eligible[i] = get(reaction, "type", "elementary") == "elementary" &&
                      isnothing(collider) && !any((lhs .> 0) .& (rhs .> 0))
        duplicate = get(reaction, "duplicate", false)
        duplicate isa Bool || throw(ArgumentError("reaction $i duplicate flag must be a Bool"))
        marked[i] = duplicate
    end
    trials = Vector{Int}[]
    for group in sort!(collect(values(groups)); by=first)
        all(i -> eligible[i], group) || continue
        if length(group) == 1
            marked[only(group)] && throw(ArgumentError("ambiguous duplicate at reaction $(only(group))"))
            push!(trials, group)
        elseif all(i -> marked[i], group)
            push!(trials, group)
        end
    end
    isnothing(candidates) && return trials

    selected = collect(candidates)
    all(i -> i isa Integer && !(i isa Bool) && 1 <= i <= length(reactions), selected) ||
        throw(ArgumentError("candidate reaction indexes must be valid source positions"))
    requested = Set(selected)
    chosen = filter(group -> all(i -> i in requested, group), trials)
    Set(i for group in chosen for i in group) == requested ||
        throw(ArgumentError("candidates must select complete supported reaction groups"))
    return chosen
end

function _reduction_tolerances(tolerance, count, name)
    values = tolerance isa Real ? fill(tolerance, count) : collect(tolerance)
    length(values) == count || throw(ArgumentError("$name must contain one value per operating point"))
    all(x -> x isa Real && !(x isa Bool) && isfinite(Float64(x)) && x >= 0, values) ||
        throw(ArgumentError("$name must be finite and nonnegative"))
    return Float64.(values)
end

function _reduction_quantities(gas, points, quantity)
    return map(points) do point
        value = quantity(gas, point)
        isnothing(value) && return NaN
        value isa Real && !(value isa Bool) ||
            throw(ArgumentError("quantity must return a scalar real number or nothing"))
        Float64(value)
    end
end

function _reduction_cases(reference, values, budget)
    return map(eachindex(reference)) do i
        value = values[i]
        error = isfinite(value) ? abs(value-reference[i]) : Inf
        (; operating_point=i, reference=reference[i], value, absolute_error=error,
           allowed_error=budget[i], accepted=isfinite(error) && error <= budget[i])
    end
end

"""
    reduce_reactions(input, output; operating_points, quantity, atol=0.0, rtol=0.0,
                     phase=nothing, candidates=nothing)

Greedily remove reaction groups from a local ideal-gas YAML phase, in
source order. For every trial, load a fresh structurally reduced YAML file
with [`CreateSolution`](@ref) and call `quantity(gas, operating_point)` for
each supplied point. The callback returns a scalar physical observable or
`nothing` for a failed point. Use a deterministic callback that computes
each point independently. A deletion is accepted only if every finite
candidate value differs from the full input by at most
`atol + rtol*abs(reference)`. Tolerances may be scalars or per-point lists.
Exceptions from the callback propagate without publishing an output.

Candidate indexes refer to the original reaction order, excluding the
section's optional units entry. The default tests independent elementary
reactions and complete groups of marked duplicates with the same net
participants. Reactions with shared reactants and products, colliders,
specialized rates, or ambiguous group membership are kept. Supply
`candidates` to test only a subset of complete supported groups. The
one-pass selection is order dependent. It retains all species and their
original order and is a reaction-only reduction.

Use a local species list and the root reactions section. For files with
multiple phases, specify the desired `phase` by name. The output has only
that phase. The source is unchanged. The destination must be absent, and
the function publishes it only after an accepted deletion. The return
value contains the output path (or `nothing`), kept and removed reaction
indexes, per-point errors, and the full sequence of trial decisions.
"""
function reduce_reactions(input, output; operating_points, quantity, atol=0.0, rtol=0.0,
                          phase=nothing, candidates=nothing)
    destination = abspath(output)
    (ispath(destination) || islink(destination)) &&
        throw(ArgumentError("reaction reduction output already exists: $destination"))
    points = collect(operating_points)
    isempty(points) && throw(ArgumentError("at least one operating point is required"))
    atol = _reduction_tolerances(atol, length(points), "atol")
    rtol = _reduction_tolerances(rtol, length(points), "rtol")
    root, selected, reactions, units = _reduction_input(input, phase)
    full = CreateSolution(input; phase)
    trials = _reduction_candidates(reactions, full.species_names, candidates)
    reference = _reduction_quantities(full, points, quantity)
    all(isfinite, reference) || throw(ArgumentError("full mechanism failed an operating point"))
    budget = atol .+ rtol .* abs.(reference)
    all(isfinite, budget) || throw(ArgumentError("observable error budgets must be finite"))
    root["phases"] = [selected]
    decisions = NamedTuple[]
    kept = trues(length(reactions))

    return mktempdir(dirname(destination)) do staging
        trial_path = joinpath(staging, "trial.yaml")
        best_path = joinpath(staging, "validated.yaml")
        function evaluate(current)
            root["reactions"] = vcat(units, reactions[current])
            YAML.write_file(trial_path, root)
            gas = CreateSolution(trial_path)
            gas.species_names == full.species_names && gas.n_reactions == count(current) ||
                throw(ArgumentError("staged mechanism does not match selected species and reactions"))
            return _reduction_cases(reference, _reduction_quantities(gas, points, quantity), budget)
        end

        best = evaluate(kept)
        all(case -> case.accepted, best) ||
            throw(ArgumentError("unchanged YAML round-trip failed a quantity error gate"))
        for group in trials
            trial = copy(kept)
            trial[group] .= false
            cases = evaluate(trial)
            accepted = all(case -> case.accepted, cases)
            push!(decisions, (; reactions=group, accepted, cases))
            if accepted
                kept = trial
                best = cases
                mv(trial_path, best_path; force=true)
            end
        end
        removed = findall(!, kept)
        artifact = nothing
        if !isempty(removed)
            mv(best_path, destination)
            artifact = destination
        end
        return (; output=artifact, phase=String(selected["name"]), kept_reactions=findall(kept),
                 removed_reactions=removed, cases=best, decisions)
    end
end

export reduce_reactions

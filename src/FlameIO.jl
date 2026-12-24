"Species mole fractions, with species along rows and grid points along columns."
function mole_fractions(f::Union{AbstractPremixedFlame,CounterflowDiffusionFlame})
    X = mass_fractions(f) ./ f.gas.MW
    X ./= sum(X;dims=1)
    return X
end

"Mass density [kg/m³] at each grid point."
density(f::AbstractPremixedFlame) = f.pressure .* vec(transpose(f.gas.MW)*mole_fractions(f)) ./ (R .* temperature(f))

function density(f::CounterflowDiffusionFlame)
    Y = @view f.state[2:f.gas.n_species+1,:]
    return [_flame_density(f, 1000*f.state[1,j], @view(Y[:,j])).density for j in eachindex(f.grid)]
end

"Volumetric chemical heat release rate [W/m³], positive for heat release."
function heat_release_rate(f::AbstractPremixedFlame)
    w = FlameWorkspace(f)
    _flame_properties!(w,f,f.state;update_transport=false)
    return -vec(sum(w.h .* w.source;dims=1))
end

"""
    strain_rate(f::CounterflowDiffusionFlame, definition=:max; fuel=nothing, oxidizer="O2", stoich=nothing)

Return the axial strain rate [1/s]. Definitions accept strings or symbols.
`:mean` uses the velocity drop divided by the domain width, including on
shifted grids. `:max` takes the largest absolute axial velocity gradient.
`:stoichiometric` interpolates that gradient at the fuel/oxidizer equivalence
ratio of one. Supply a fuel species and, for oxidizers other than O2, the
molar stoichiometric oxidizer-to-fuel ratio. If the composition crosses
stoichiometry multiple times, the first fuel-to-oxidizer crossing is used
when the endpoint ratios bracket one. As in NumPy's `np.interp(-1, -phi, z)`,
`phi[1] <= 1` selects `z[1]` and otherwise `phi[end] >= 1` selects `z[end]`.

`:potential_flow_fuel` and `:potential_flow_oxidizer` use the fuel-side
pressure curvature and the indicated inlet density. Positive curvature
raises a `DomainError`.
"""
function strain_rate(f::CounterflowDiffusionFlame, definition::Union{Symbol,AbstractString}=:max;
        fuel=nothing, oxidizer="O2", stoich=nothing)
    mode = Symbol(definition)
    z = f.grid
    if mode === :max
        return _two_point_max_strain_rate(f, f.state)
    elseif mode === :mean
        v = velocity(f)
        return (v[1] - v[end]) / (z[end] - z[1])
    elseif mode in (:potential_flow_fuel, :potential_flow_oxidizer)
        lam = first(pressure_curvature(f))
        -lam >= 0 || throw(DomainError(lam, "potential-flow strain requires nonpositive pressure curvature"))
        rho = density(f)
        return sqrt(-lam / (mode === :potential_flow_fuel ? first(rho) : last(rho)))
    elseif mode !== :stoichiometric
        throw(ArgumentError("unknown strain-rate definition: $definition"))
    end
    isnothing(fuel) && throw(ArgumentError("stoichiometric strain requires a fuel species"))
    names = f.gas.species_names
    i_fuel = findfirst(==(String(fuel)), names)
    i_ox = findfirst(==(String(oxidizer)), names)
    isnothing(i_fuel) && throw(ArgumentError("unknown fuel species: $fuel"))
    isnothing(i_ox) && throw(ArgumentError("unknown oxidizer species: $oxidizer"))
    if isnothing(stoich)
        String(oxidizer) == "O2" || throw(ArgumentError("specify stoich for oxidizers other than O2"))
        stoich = 0.0
        for (element, coefficient) in (("O", -0.5), ("H", 0.25), ("C", 1.0))
            i = findfirst(==(element), f.gas.elements)
            isnothing(i) || (stoich += coefficient * f.gas.ele_matrix[i,i_fuel])
        end
    end
    stoich isa Real && isfinite(stoich) && stoich > 0 ||
        throw(ArgumentError("stoich must be positive and finite"))
    X = mole_fractions(f)
    phi = @views X[i_fuel,:] .* stoich ./ max.(X[i_ox,:], 1e-20)
    all(isfinite, phi) || throw(ArgumentError("stoichiometric strain rate requires finite equivalence-ratio profile"))
    v = velocity(f)
    # Cantera divides two unit-spacing gradients on a nonuniform grid.
    function gradient(j)
        lo, hi = max(j-1,1), min(j+1,length(z))
        return (v[hi] - v[lo]) / (z[hi] - z[lo])
    end
    phi[1] <= 1 && return abs(gradient(1))
    phi[end] >= 1 && return abs(gradient(length(z)))
    r = findfirst(<=(1), phi)
    isnothing(r) && throw(ArgumentError("no stoichiometric crossing in equivalence-ratio profile"))
    l = r - 1
    z_stoich = phi[r] == 1 ? z[r] : z[l] + (z[r]-z[l])/(phi[l]-phi[r])*(phi[l]-1)
    slope = (gradient(r) - gradient(l)) / (z[r] - z[l])
    return abs(gradient(l) + slope*(z_stoich-z[l]))
end

# Includes species order, chemistry, thermochemistry and transport fits. Display
# without truncation provides a deterministic fingerprint within a Julia version.
_flame_mechanism_signature(gas) = bytes2hex(SHA.sha256(repr(
    (gas.species_names,gas.MW,gas.thermo,gas.reaction,gas.trans);context=:limit=>false)))
_flame_utf8(value) = collect(codeunits(string(value)))

function _write_flame_csv(path, columns, data)
    open(path,"w") do io
        println(io,join(columns,","))
        for row in eachrow(data)
            println(io,join(row,","))
        end
    end
end

"""
    save_flame(path, flame; overwrite=false, basis=:mass)

Save a `.npz` restart snapshot or a `.csv` table. Snapshots retain the grid,
boundary conditions, temperature profile, transport options, spatial discretization,
profile-grid policy, and native state.
CSV columns contain position [m], velocity [m/s], temperature [K], density
[kg/m³], heat release [W/m³] and species fractions (`basis=:mass` or `:mole`).
"""
function save_flame(path::AbstractString,f::AbstractPremixedFlame;overwrite=false,basis=:mass)
    ispath(path) && !overwrite && throw(ArgumentError("output exists; use overwrite=true"))
    basis in (:mass,:mole) || throw(ArgumentError("basis must be :mass or :mole"))
    extension = lowercase(splitext(path)[2])
    if extension == ".csv"
        fractions = basis == :mass ? mass_fractions(f) : mole_fractions(f)
        data = hcat(f.grid,velocity(f),temperature(f),density(f),heat_release_rate(f),transpose(fractions))
        prefix = basis == :mass ? "Y_" : "X_"
        _write_flame_csv(path, vcat(["z_m","velocity_m_s","temperature_K","density_kg_m3","heat_release_W_m3"],
            prefix .* f.gas.species_names), data)
    elseif extension == ".npz"
        arrays = Dict{String,Any}(
            "format_utf8"=>_flame_utf8("arrhenius-premixed-flame-v1"),
            "kind_utf8"=>_flame_utf8(f isa FreeFlame ? "free" : "burner"),
            "mechanism_signature_utf8"=>_flame_utf8(_flame_mechanism_signature(f.gas)),
            "julia_version_utf8"=>_flame_utf8(VERSION),
            "species_names_utf8"=>_flame_utf8(join(f.gas.species_names,"\n")),
            "grid"=>f.grid,"state"=>f.state,"inlet_Y"=>f.inlet_Y,
            "conditions"=>[f.pressure,f.inlet_temperature,f.anchor,f.fixed_temperature],
            "transport_utf8"=>_flame_utf8(f.transport_model),
            "discretization_utf8"=>_flame_utf8(f.discretization),
            "gradient_basis_utf8"=>_flame_utf8(f.flux_gradient_basis),
            "soret"=>[Int(f.soret_enabled)])
        if f isa Union{FreeFlame,BurnerFlame} && !isnothing(f.transport_scales)
            for (name,v) in pairs(f.transport_scales)
                arrays["transport_scales_$name"] = v
            end
        end
        if f isa BurnerFlame
            arrays["mass_flux"] = [f.mass_flux]
            arrays["profile_grid_policy_utf8"] = _flame_utf8(f.profile_grid_policy)
            if !isempty(f.profile_positions)
                arrays["profile_positions"] = f.profile_positions
                arrays["profile_temperatures"] = f.profile_temperatures
            end
        end
        npzwrite(path,arrays)
    else
        throw(ArgumentError("flame output extension must be .csv or .npz"))
    end
    return path
end

"""
    save_flame(path, f::CounterflowDiffusionFlame; overwrite=false, basis=:mass)

Write a CSV table with the axial velocity, spread rate, pressure curvature,
temperature, density, chemical heat release and species fractions, or an NPZ
restart with the native state, inlet conditions and two-point control targets.
"""
function save_flame(path::AbstractString, f::CounterflowDiffusionFlame; overwrite=false, basis=:mass)
    ispath(path) && !overwrite && throw(ArgumentError("output exists; use overwrite=true"))
    basis in (:mass,:mole) || throw(ArgumentError("basis must be :mass or :mole"))
    extension = lowercase(splitext(path)[2])
    if extension == ".csv"
        fractions = basis === :mass ? mass_fractions(f) : mole_fractions(f)
        prefix = basis === :mass ? "Y_" : "X_"
        columns = vcat(["z_m","velocity_m_s","spread_rate_1_s","pressure_curvature_Pa_per_m2",
            "temperature_K","density_kg_m3","heat_release_W_m3"], prefix .* f.gas.species_names)
        data = hcat(f.grid, velocity(f), spread_rate(f), pressure_curvature(f), temperature(f),
            density(f), heat_release_rate(f), transpose(fractions))
        _write_flame_csv(path, columns, data)
    elseif extension == ".npz"
        _has_one_point_control(f) && throw(ArgumentError("disable one-point control before saving a counterflow snapshot"))
        arrays = Dict{String,Any}(
            "format_utf8"=>_flame_utf8("arrhenius-counterflow-diffusion-flame-v1"),
            "mechanism_signature_utf8"=>_flame_utf8(_flame_mechanism_signature(f.gas)),
            "julia_version_utf8"=>_flame_utf8(VERSION),
            "species_names_utf8"=>_flame_utf8(join(f.gas.species_names,"\n")),
            "grid"=>f.grid, "state"=>f.state, "fuel_Y"=>f.fuel_Y, "oxidizer_Y"=>f.oxidizer_Y,
            "conditions"=>[f.pressure,f.fuel_temperature,f.oxidizer_temperature,f.fuel_mass_flux,f.oxidizer_mass_flux],
            "transport_utf8"=>_flame_utf8(f.transport_model), "gradient_basis_utf8"=>_flame_utf8(f.flux_gradient_basis),
            "soret"=>[Int(f.soret_enabled)], "dependent_species"=>[f.dependent_species], "anchor"=>[f.anchor],
            "radiation"=>[Int(f.radiation_enabled),f.boundary_emissivities...])
        isnothing(f.control_points) || (arrays["two_point_control"] = collect(f.control_points))
        if !isnothing(f.transport_scales)
            for (name,v) in pairs(f.transport_scales)
                arrays["transport_scales_$name"] = v
            end
        end
        isempty(f.fixed_temperature) || (arrays["fixed_temperature"] = f.fixed_temperature)
        npzwrite(path,arrays)
    else
        throw(ArgumentError("flame output extension must be .csv or .npz"))
    end
    return path
end

"""
    restore_flame!(flame, path)

Restore a native `.npz` snapshot into a flame using the same mechanism and kind.
For multicomponent or Soret snapshots, supply matching `MultiTransportData` on
the destination flame. A restored state is marked converged only if its current
native steady residual satisfies the solver tolerance. Snapshots fingerprint
the numerical mechanism representation and are intended for the same Julia version.
Older archives without a profile-grid policy restore `:full_knots`; missing
spatial discretization retains historical finite-difference behavior. Invalid
archives leave the destination unchanged.
"""
function restore_flame!(f::Union{AbstractPremixedFlame,CounterflowDiffusionFlame},path::AbstractString)
    # Stage on a shallow shell sharing the immutable mechanism/transport inputs.
    # All mutable snapshot arrays are replaced before any profile/state mutation.
    staged = typeof(f)(ntuple(i->getfield(f,i),fieldcount(typeof(f)))...)
    _restore_flame_snapshot!(staged,path)
    for name in fieldnames(typeof(f))
        setfield!(f,name,getfield(staged,name))
    end
    f isa CounterflowDiffusionFlame && _invalidate_counterflow_jacobian!(f)
    return f
end

function _snapshot_transport_scales(a,f,model)
    names = ("transport_scales_D","transport_scales_lambda","transport_scales_mu")
    return if any(k->haskey(a,k),names)
        all(k->haskey(a,k),names) || throw(ArgumentError("incomplete snapshot transport scales"))
        _validate_flame_transport_scales(f.gas,model,
            (D=a[names[1]],lambda=a[names[2]],mu=a[names[3]]))
    else
        nothing
    end
end

function _restore_flame_snapshot!(f::AbstractPremixedFlame,path::AbstractString)
    arrays = npzread(path)
    text(key) = String(vec(UInt8.(arrays[key])))
    text("format_utf8") == "arrhenius-premixed-flame-v1" || throw(ArgumentError("unknown flame snapshot format"))
    text("kind_utf8") == (f isa FreeFlame ? "free" : "burner") || throw(ArgumentError("flame kind mismatch"))
    text("mechanism_signature_utf8") == _flame_mechanism_signature(f.gas) ||
        throw(ArgumentError("snapshot mechanism fingerprint does not match"))
    z,u,Y = vec(arrays["grid"]),arrays["state"],vec(arrays["inlet_Y"])
    n,N = f.gas.n_species,length(z)
    size(u) == (n+2,N) && length(Y)==n || throw(DimensionMismatch("snapshot state dimensions do not match"))
    conditions = vec(arrays["conditions"])
    length(conditions)==4 && all(isfinite,conditions) && conditions[1]>0 &&
        5<conditions[2]<=6000 && isinteger(conditions[3]) && 2<=conditions[3]<N ||
        throw(ArgumentError("invalid snapshot boundary conditions"))
    lower = _flame_temperature_lower_bound(conditions[2])/1000
    N>=5 && all(isfinite,z) && all(>(0),diff(z)) && all(isfinite,u) &&
        all(t->lower<=t<=6,@view(u[1,:])) && minimum(@view(u[2:n+1,:]))>=-1e-7 &&
        all(>(0),@view(u[end,:])) || throw(ArgumentError("invalid snapshot state or grid"))
    all(isfinite,Y) && all(>=(0),Y) && isapprox(sum(Y),1;atol=1e-10) || throw(ArgumentError("invalid snapshot inlet composition"))
    discretization = haskey(arrays,"discretization_utf8") ? Symbol(text("discretization_utf8")) : :finite_difference
    discretization in (:finite_difference,:conservative) || throw(ArgumentError("invalid snapshot discretization"))
    f.grid,f.state,f.inlet_Y = z,u,Y
    f.discretization = discretization
    f.pressure,f.inlet_temperature = conditions[1:2]
    f.anchor,f.fixed_temperature = Int(conditions[3]),conditions[4]
    f.dependent_species = argmax(Y)
    if f isa BurnerFlame
        f.mass_flux = only(arrays["mass_flux"])
        isfinite(f.mass_flux) && f.mass_flux>0 || throw(ArgumentError("invalid snapshot mass flux"))
        # Never clear arrays shared with the destination shell.
        f.profile_positions,f.profile_temperatures,f.imposed_temperature = Float64[],Float64[],Float64[]
        f.profile_grid_policy = :full_knots
        haskey(arrays,"profile_positions") == haskey(arrays,"profile_temperatures") ||
            throw(ArgumentError("snapshot requires both profile arrays"))
    end
    model = Symbol(text("transport_utf8"))
    scales = _snapshot_transport_scales(arrays,f,model)
    set_transport!(f,model;transport_scales=scales,soret=Bool(only(arrays["soret"])),
        flux_gradient_basis=Symbol(text("gradient_basis_utf8")))
    if f isa BurnerFlame
        policy = haskey(arrays,"profile_grid_policy_utf8") ? Symbol(text("profile_grid_policy_utf8")) : :full_knots
        policy in (:full_knots,:adaptive) || throw(ArgumentError("invalid snapshot profile grid policy"))
        if haskey(arrays,"profile_positions")
            set_temperature_profile!(f,vec(arrays["profile_positions"]),
                vec(arrays["profile_temperatures"]);relative=false,grid_policy=policy)
        elseif policy != :full_knots
            throw(ArgumentError("adaptive snapshot requires a temperature profile"))
        end
    end
    f.converged = norm(flame_residual!(similar(f.state),f),Inf) < 1e-8
    return f
end

function _restore_flame_snapshot!(f::CounterflowDiffusionFlame, path::AbstractString)
    a = npzread(path)
    text(key) = String(vec(UInt8.(a[key])))
    text("format_utf8") == "arrhenius-counterflow-diffusion-flame-v1" ||
        throw(ArgumentError("unknown counterflow snapshot format"))
    text("mechanism_signature_utf8") == _flame_mechanism_signature(f.gas) ||
        throw(ArgumentError("snapshot mechanism fingerprint does not match"))
    text("species_names_utf8") == join(f.gas.species_names,"\n") ||
        throw(ArgumentError("snapshot species order does not match"))

    z, u = a["grid"], a["state"]
    n, N = f.gas.n_species, length(z)
    z isa AbstractVector && N >= 5 && all(isfinite,z) && all(>(0),diff(z)) ||
        throw(ArgumentError("invalid counterflow snapshot grid"))
    controlled = haskey(a,"two_point_control")
    size(u) == (n+4+controlled,N) || throw(DimensionMismatch("invalid counterflow snapshot state dimensions"))
    all(t -> t > 0 && isfinite(1000.0*t), @view(u[1,:])) ||
        throw(ArgumentError("snapshot temperatures must be positive and finite in kelvin"))
    all(isfinite,u) || throw(ArgumentError("invalid counterflow snapshot state"))
    for j in axes(u,2)
        inverse_mw = sum(u[k+1,j]/f.gas.MW[k] for k in 1:n)
        isfinite(inverse_mw) && inverse_mw > 0 || throw(ArgumentError("invalid mixture at grid point $j"))
    end
    for Y in (a["fuel_Y"],a["oxidizer_Y"])
        size(Y) == (n,) && all(>=(0),Y) && isapprox(sum(Y),1;atol=1e-10) ||
            throw(ArgumentError("invalid counterflow snapshot inlet composition"))
    end
    c = a["conditions"]
    size(c) == (5,) && all(isfinite,c) && c[1]>0 && 200<=c[2]<=6000 && 200<=c[3]<=6000 &&
        c[4]>0 && c[5]>0 || throw(ArgumentError("invalid counterflow snapshot inlet conditions"))
    model = Symbol(text("transport_utf8"))
    scales = _snapshot_transport_scales(a,f,model)
    f.grid, f.state = z, u
    f.pressure, f.fuel_temperature, f.oxidizer_temperature, f.fuel_mass_flux, f.oxidizer_mass_flux = c
    f.fuel_Y, f.oxidizer_Y = a["fuel_Y"], a["oxidizer_Y"]

    f.control_points = nothing
    f.one_point_control = nothing
    if controlled
        ctrl = a["two_point_control"]
        size(ctrl) == (4,) && z[1]<ctrl[1]<ctrl[3]<z[end] && ctrl[1] in z && ctrl[3] in z &&
            200<=ctrl[2]<=6000 && 200<=ctrl[4]<=6000 && ctrl[2]>c[2] && ctrl[4]>c[3] ||
            throw(ArgumentError("invalid two-point control coordinates or temperatures"))
        f.control_points = Tuple(ctrl)
    end
    fixed = get(a,"fixed_temperature",Float64[])
    fixed isa AbstractVector && (isempty(fixed) || (!controlled && length(fixed)==N &&
        all(t->isfinite(t) && t>0, fixed))) || throw(ArgumentError("invalid fixed temperature profile"))
    f.fixed_temperature = fixed
    anchor, dep = only(a["anchor"]), only(a["dependent_species"])
    isinteger(anchor) && 1<=anchor<=N && isinteger(dep) && 1<=dep<=n ||
        throw(ArgumentError("invalid snapshot anchor or dependent species"))
    f.anchor, f.dependent_species = Int(anchor), Int(dep)

    f.transport_scales = scales
    f.transport_model, f.flux_gradient_basis = model, Symbol(text("gradient_basis_utf8"))
    f.transport_model in (:mixture_averaged,:multicomponent) && f.flux_gradient_basis in (:mole,:mass) ||
        throw(ArgumentError("invalid snapshot transport settings"))
    soret = only(a["soret"])
    soret in (0,1) || throw(ArgumentError("invalid snapshot Soret flag"))
    f.soret_enabled = Bool(soret)
    if f.soret_enabled || f.transport_model === :multicomponent
        data = f.multicomponent_data
        !isnothing(data) && data.species_names == f.gas.species_names && data.molecular_weights ≈ f.gas.MW ||
            throw(ArgumentError("matching multicomponent data required on destination flame"))
    end
    rad = a["radiation"]
    size(rad) == (3,) && rad[1] in (0,1) || throw(ArgumentError("invalid snapshot radiation settings"))
    set_radiation!(f,Bool(rad[1]); boundary_emissivities=(rad[2],rad[3]))

    # The staged flame owns its workspace and is a separate key for per-flame stats.
    w, r = CounterflowWorkspace(f), similar(f.state)
    counterflow_residual!(r,f,f.state,w)
    tol = 1e-8  # steady tolerance used by _counterflow_newton!
    if !controlled
        f.converged = norm(r,Inf) < tol
    elseif !_counterflow_constraints_converged(f,r,tol,w)
        f.converged = false
    elseif norm(r,Inf) < tol
        f.converged = true  # Every residual scale is at least one.
    else
        J = _counterflow_jacobian!(f,f.state,w,r)
        scales = _counterflow_residual_scales!(similar(r),J,f.state,2*size(r,1)-1)
        f.converged = all(i->abs(r[i])<=tol*scales[i],eachindex(r))
    end
    return f
end

# Recognized column spellings for flame CSV tables: the native `save_flame`
# output and Cantera's `SolutionArray.write_csv`/`Sim1D.save` CSV format.
const _flame_csv_columns = (
    grid = ("z_m", "grid"),
    velocity = ("velocity_m_s", "velocity"),
    temperature = ("temperature_K", "T"),
    density = ("density_kg_m3", "D"),
)

"""
    read_flame_csv(path) -> (; columns, data)

Read a flame CSV into tabulated data. Both layouts are recognized: the native
`save_flame` table (`z_m,velocity_m_s,temperature_K,density_kg_m3,...`) and the
equivalent Cantera table (`grid,velocity,T,D,X_<species>...`). `columns` holds
the header entries and `data` is a `Matrix{Float64}` with one row per saved
grid point, in file order. Rows or columns may be pruned before the table is
passed to `set_initial_guess!`.
"""
function read_flame_csv(path::AbstractString)
    isfile(path) || throw(ArgumentError("no such flame CSV: $path"))
    lines = collect(eachline(path))
    length(lines) >= 2 || throw(ArgumentError("flame CSV needs a header and at least one data row"))
    columns = String[strip(field) for field in split(lines[1], ",")]
    all(!isempty, columns) || throw(ArgumentError("flame CSV contains an empty header entry"))
    data = zeros(length(lines) - 1, length(columns))
    for (i, line) in enumerate(@view lines[2:end])
        fields = split(line, ",")
        length(fields) == length(columns) ||
            throw(ArgumentError("flame CSV row $i has $(length(fields)) fields for $(length(columns)) columns"))
        for j in eachindex(fields)
            value = tryparse(Float64, strip(fields[j]))
            value === nothing &&
                throw(ArgumentError("flame CSV row $i column $(columns[j]) is not a number: $(fields[j])"))
            data[i, j] = value
        end
    end
    return (; columns, data)
end

"""
    set_initial_guess!(flame, data)

Load a restart initial guess from tabulated flame data, following Cantera's
`FlameBase.set_initial_guess(data=...)`. `data` is a CSV path (see
`read_flame_csv`) or a `(; columns, data)` table, for example a pruned subset
of a previous `save_flame` export. The flame adopts the data grid and takes its
temperature, velocity and species fractions from the table; the temperature
profile is shifted so its inlet matches the flame inlet, species absent from
the table start at zero (renormalizing the supplied fractions per grid point,
as Cantera's `SolutionArray` restore does; a table without any species columns
keeps the inlet composition), and boundary conditions are not overwritten. For
a `FreeFlame` the saved velocity becomes the mass-flux profile, and the
fixed-temperature point is reselected on the loaded profile; for a `BurnerFlame`
the prescribed mass flux is retained. The flame is marked unconverged; call
`solve!` to continue from the guess.
"""
function set_initial_guess!(f::AbstractPremixedFlame, data::AbstractString)
    return set_initial_guess!(f, read_flame_csv(data))
end

function set_initial_guess!(f::AbstractPremixedFlame, table::NamedTuple)
    f isa Union{FreeFlame,BurnerFlame} ||
        throw(ArgumentError("set_initial_guess! supports FreeFlame and BurnerFlame"))
    hasproperty(table, :columns) && hasproperty(table, :data) ||
        throw(ArgumentError("restart data must provide columns and data; see read_flame_csv"))
    columns = String[string(column) for column in table.columns]
    raw = table.data
    raw isa AbstractMatrix ||
        throw(ArgumentError("restart data must be a matrix with grid points along rows"))
    size(raw, 2) == length(columns) ||
        throw(DimensionMismatch("restart data has $(size(raw,2)) columns for $(length(columns)) headers"))
    gas, n = f.gas, f.gas.n_species
    select(names) = findfirst(column -> column in names, columns)
    iz, iT = select(_flame_csv_columns.grid), select(_flame_csv_columns.temperature)
    iu = select(_flame_csv_columns.velocity)
    iz === nothing && throw(ArgumentError("restart data lacks a grid column (z_m or grid)"))
    iT === nothing && throw(ArgumentError("restart data lacks a temperature column (temperature_K or T)"))
    f isa FreeFlame && iu === nothing &&
        throw(ArgumentError("restart data lacks a velocity column (velocity_m_s or velocity)"))
    z = Float64.(vec(raw[:, iz]))
    N = length(z)
    N >= 5 && all(isfinite, z) && all(>(0), diff(z)) ||
        throw(ArgumentError("restart grid needs at least five strictly increasing coordinates"))
    T = Float64.(vec(raw[:, iT]))
    u = iu === nothing ? zeros(N) : Float64.(vec(raw[:, iu]))
    all(isfinite, T) && all(isfinite, u) ||
        throw(ArgumentError("restart data contains non-finite values"))
    species_index = Dict(name => k for (k, name) in enumerate(gas.species_names))
    mole_cols = Tuple{Int,Int}[]
    mass_cols = Tuple{Int,Int}[]
    for colidx in eachindex(columns)
        column = columns[colidx]
        if startswith(column, "X_") || startswith(column, "Y_")
            haskey(species_index, column[3:end]) ||
                throw(ArgumentError("restart data contains species $(column[3:end]) not present in the mechanism"))
            push!(startswith(column, "X_") ? mole_cols : mass_cols,
                (colidx, species_index[column[3:end]]))
        end
    end
    # Cantera's restore prefers mole fractions when both spellings appear.
    cols = !isempty(mole_cols) ? mole_cols : mass_cols
    fractions = zeros(n, N)
    for (colidx, k) in cols
        fractions[k, :] = Float64.(vec(raw[:, colidx]))
    end
    # Cantera's SolutionArray restore renormalizes the supplied fractions per
    # grid point; species absent from the table stay zero. Without any species
    # columns the inlet composition represents the gas, as a fresh Cantera
    # flame keeps its phase composition.
    for j in 1:N
        total = sum(@view fractions[:, j])
        total > 0 && (fractions[:, j] ./= total)
    end
    Y = fractions
    if !isempty(mole_cols)
        mean_MW = vec(transpose(gas.MW) * fractions)
        Y = fractions .* gas.MW ./ mean_MW'
    end
    if isempty(cols)
        Y = repeat(f.inlet_Y, 1, N)
    end
    # The inlet boundary shifts the whole profile; the flame state derives the
    # density from the shifted temperature, data composition and pressure, as
    # Cantera's flow domain does on restore.
    T = T .+ (f.inlet_temperature - T[1])
    lower = _flame_temperature_lower_bound(f)
    all(t -> lower <= t <= 6000, T) ||
        throw(ArgumentError("restart temperature profile must remain within $(lower)–6000 K after the inlet shift"))
    mdot = if f isa FreeFlame
        inverseMW = vec(transpose(Y) * (1 ./ gas.MW))
        mean_MW = 1 ./ inverseMW
        u .* f.pressure .* mean_MW ./ (R .* T)
    else
        fill(f.mass_flux, N)
    end
    state = zeros(n + 2, N)
    state[1, :] = T ./ 1000
    state[2:n+1, :] = Y
    state[end, :] = mdot
    f.grid, f.state = z, state
    if f isa FreeFlame
        # Mirror Cantera set_initial_guess: prefer a fixed-temperature point
        # close to Tmid (0.75 T0 + 0.25 Teq) without pinning the boundary
        # knot at the inlet as the anchor.
        T0, Teq, Tmid = T[1], T[end], .75 * T[1] + .25 * T[end]
        below = findall(<(Tmid), T)
        i = isempty(below) ? 1 : last(below)
        if Tmid - T[i] < 0.2 * (Tmid - T0)
            anchor, fT = i, T[i]
        elseif T[i+1] - Tmid < 0.2 * (Teq - Tmid)
            anchor, fT = i + 1, T[i+1]
        else
            anchor, fT = i, Tmid
        end
        f.anchor, f.fixed_temperature = clamp(anchor, 2, N - 1), fT
    else
        f.anchor = clamp(f.anchor, 2, N - 1)
    end
    f.converged = false
    return f
end

export density, heat_release_rate, strain_rate, save_flame, restore_flame!, read_flame_csv, set_initial_guess!

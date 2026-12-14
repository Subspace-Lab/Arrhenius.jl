# julia --project=. example/flames/chemkin_flame_extinction.jl [premixed_n2|twin|diffusion|all]
using Arrhenius
using LinearAlgebra
using Printf

const methane_air = "CH4:1,O2:2,N2:7.52"
const air = "O2:0.21,N2:0.79"

function trace_extinction(f, label; kwargs...)
    seed = deepcopy(f)
    warmup = (;kwargs...,max_steps=1)
    one_point_control!(deepcopy(seed);warmup...)
    trace_seconds = @elapsed points = one_point_control!(f;kwargs...)
    isempty(points) && error("$label returned no converged one-point solutions")
    fold = argmax([p.fuel_mass_flux for p in points])
    println(label)
    println("Step    N    Tctrl     Tmax      mdot     KGlobal      KExt      KFuel      KOxid      KMax")
    for p in points
        @printf("%4d %4d %8.2f %8.2f %9.4f %11.3f %9.3f %10.3f %10.3f %9.3f\n",
            p.step,length(p.grid),p.control_temperature,p.max_temperature,p.fuel_mass_flux,
            p.global_strain_rate,something(p.characteristic_strain_rate,NaN),
            p.fuel_max_strain_rate,p.oxidizer_max_strain_rate,p.max_strain_rate)
    end
    println("Sampled mass-flux maximum at entry $fold of $(length(points))")
    println("Trace time ",trace_seconds," s. ",one_point_stats(f))
    return (;flame=f,seed,points,fold,trace_seconds)
end

function premixed_n2_extinction(gas)
    products = "N2:1"
    inlet_density(x) = one_atm*dot(mole_fractions(gas,x),gas.MW)/(Arrhenius.R*296.)
    rho_mix, rho_n2 = inlet_density(methane_air), inlet_density(products)
    flux_ratio = sqrt(rho_n2/rho_mix)
    mdot_reactants = .8rho_mix
    f = CounterflowPremixedFlame(gas;reactants=methane_air,products,
        T_reactants=296.,T_products=296.,P=one_atm,width=.014,
        grid=range(0.,.014;length=61),mdot_reactants,mdot_products=mdot_reactants*flux_ratio)
    solve!(f;ratio=3.,slope=.1,curve=.1)
    for speed in (.95,1.1,1.3,1.5,1.7,1.85,2.,2.1)
        set_mass_flux!(f;reactants=speed*rho_mix,products=speed*rho_mix*flux_ratio)
        solve!(f;ratio=3.,slope=.1,curve=.1,prune=.02,auto=false)
    end
    return trace_extinction(f,"CHEMKIN Tutorial 2.3.10, methane/air opposed by nitrogen";
        mode=:equal_momentum,side=:fuel,control_fraction=.995,refine_grid=true,
        ratio=3.,slope=.1,curve=.1,prune=.02,max_steps=35,
        initial_temperature_decrement=6.,max_temperature_decrement=6.,
        max_time_steps=0,max_consecutive_errors=12)
end

function twin_extinction(gas;side=:fuel)
    f = CounterflowTwinPremixedFlame(gas;reactants=methane_air,mdot=10.,
        T=296.,P=one_atm,width=.01)
    solve!(f;ratio=3.,slope=.09,curve=.15,prune=.005)
    result = trace_extinction(f,"Twin premixed methane/air, control side $side";
        side,control_fraction=.98,refine_grid=true,ratio=3.,slope=.09,curve=.15,prune=.005,
        initial_temperature_decrement=5.,max_temperature_decrement=12.,
        target_delta_Tmax=8.,max_steps=45)
    if side === :symmetry
        delta_mdot = one_point_stats(f).initial_fuel_flux_change
        @assert delta_mdot == first(result.points).fuel_mass_flux-result.seed.fuel_mass_flux
        plane_error = maximum(abs(1000*p.state[1,end-1]-p.control_temperature) for p in result.points)
        println("First-step Δmdot=",delta_mdot," kg/(m² s). Maximum penultimate-node pin error ",
            plane_error," K.")
    end
    return result
end

function methane_diffusion_seed(gas)
    flux_ratio = sqrt(dot(mole_fractions(gas,air),gas.MW)/gas.MW[findfirst(==("CH4"),gas.species_names)])
    f = CounterflowDiffusionFlame(gas;fuel="CH4:1",oxidizer=air,
        mdot_fuel=.24,mdot_oxidizer=.24flux_ratio,T_fuel=300.,T_oxidizer=300.,P=one_atm,width=.02)
    solve!(f;ratio=4.,slope=.1,curve=.2)
    return f,flux_ratio
end

function diffusion_extinction(gas)
    f,_ = methane_diffusion_seed(gas)
    two = two_point_control!(f;max_steps=80,reject_branch_reversal=false)
    isempty(two) && error("The diffusion two-point trace returned no solutions")
    fold = argmax([p.max_strain_rate for p in two])
    fold < length(two) || error("The diffusion two-point trace did not reach the middle branch")
    mid = fold+argmin([abs(p.max_temperature-1685.) for p in two[fold+1:end]])
    p = two[mid]
    f.grid, f.state, f.control_points = copy(p.grid), copy(p.state), p.control_points
    f.fuel_mass_flux, f.oxidizer_mass_flux, f.converged = p.fuel_mass_flux,p.oxidizer_mass_flux,true
    physical = deepcopy(f)
    disable_two_point_control!(physical)
    handoff_residual = norm(counterflow_residual!(similar(physical.state),physical),Inf)
    println("Diffusion middle-branch handoff at ",p.max_temperature," K, ",length(p.grid),
        " nodes. Uncontrolled residual ",handoff_residual)
    return trace_extinction(f,"Diffusion methane/air, two-point to fixed-ratio one-point handoff";
        mode=:fixed_ratio,direction=1,max_steps=25,initial_temperature_decrement=8.,
        max_temperature_decrement=12.,max_time_steps=0,max_consecutive_errors=8)
end

function diffusion_momentum_extinction(gas)
    f,flux_ratio = methane_diffusion_seed(gas)
    for mdot in (.45,.7,1.,1.3,1.6,1.9,2.1,2.3)
        f.fuel_mass_flux, f.oxidizer_mass_flux = mdot,mdot*flux_ratio
        solve!(f;ratio=4.,slope=.075,curve=.15,prune=.01,auto=false)
    end
    return trace_extinction(f,"Diffusion methane/air, equal inlet momentum";
        mode=:equal_momentum,control_fraction=.995,refine_grid=true,
        ratio=4.,slope=.075,curve=.15,prune=.01,max_steps=30,
        initial_temperature_decrement=5.,max_temperature_decrement=8.,max_time_steps=0)
end

if abspath(PROGRAM_FILE) == @__FILE__
    selection = isempty(ARGS) ? "all" : only(ARGS)
    selection in ("premixed_n2","twin","diffusion","all") ||
        error("expected premixed_n2, twin, diffusion or all")
    BLAS.set_num_threads(1)
    gas = CreateSolution(joinpath(@__DIR__,"..","..","mechanism","gri30.yaml"))
    selection in ("premixed_n2","all") && premixed_n2_extinction(gas)
    if selection in ("twin","all")
        twin_extinction(gas;side=:fuel)
        twin_extinction(gas;side=:symmetry)
    end
    if selection in ("diffusion","all")
        diffusion_extinction(gas)
        diffusion_momentum_extinction(gas)
    end
end

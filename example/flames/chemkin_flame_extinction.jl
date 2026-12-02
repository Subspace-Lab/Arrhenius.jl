# julia --project=. example/flames/chemkin_flame_extinction.jl [twin|diffusion|both]
using Arrhenius
using LinearAlgebra

function twin_extinction(gas)
    f = CounterflowTwinPremixedFlame(gas; reactants="CH4:1,O2:2,N2:7.52",
        mdot=10., T=296., P=one_atm, width=.01)
    solve!(f; ratio=3., slope=.09, curve=.15, prune=.005)
    points = one_point_control!(f; initial_control_spacing=.98, unstable_control_spacing=.985,
        initial_temperature_decrement=5., max_temperature_decrement=12.,
        target_delta_Tmax=8., refine_grid=true, max_steps=45)
    isempty(points) && error("The twin trace returned no burning solutions")
    # Inlet mass flux is the load parameter for the symmetric twin jets.
    i = argmax(p.fuel_mass_flux for p in points)
    1 < i < length(points) || error("The sampled twin branch did not bracket a mass-flux maximum")
    p = points[i]
    sample = deepcopy(f)
    sample.grid = copy(p.grid)
    sample.state = copy(p.state)
    sample.fuel_mass_flux = p.fuel_mass_flux
    sample.one_point_control = merge(sample.one_point_control, p.control_point)
    rates = extinction_strain_rates(sample)
    println("Twin mass-flux turn, step $i of $(length(points)), Tmax=$(p.max_temperature) K")
    println("Strain rates [1/s] ", rates, "   Chemkin Figure 14.3 reports 550 /s")
    # Chemkin also describes average nozzle speed divided by nozzle separation.
    # For equal-speed nozzles the physical separation is twice the stored half-width.
    println("Average nozzle speed / full separation = ", rates.global_strain_rate/4, " /s")
    return (; points, fold=i, rates)
end

function diffusion_extinction(gas)
    fuel, air = "CH4:1", "O2:0.21,N2:0.79"
    # Equal momentum at equal inlet temperature and pressure.
    r = sqrt(dot(mole_fractions(gas,air),gas.MW) / dot(mole_fractions(gas,fuel),gas.MW))
    seed = CounterflowDiffusionFlame(gas; fuel, oxidizer=air, mdot_fuel=.24,
        mdot_oxidizer=.24r, T_fuel=300., T_oxidizer=300., P=one_atm, width=.02)
    solve!(seed; ratio=4., slope=.1, curve=.2, prune=0.)
    f = deepcopy(seed)
    two = two_point_control!(f)
    isempty(two) && error("The two-point trace returned no burning solutions")
    fold = argmax(p.max_strain_rate for p in two)
    fold < length(two) || error("The two-point trace did not reach the middle branch")
    # Recover an accepted point on this fixed grid, preserving its solved fluxes.
    mid = min(fold + 4, length(two))
    p = two[mid]
    f.state = copy(p.state)
    f.fuel_mass_flux, f.oxidizer_mass_flux = p.fuel_mass_flux, p.oxidizer_mass_flux
    f.control_points = p.control_points
    disable_two_point_control!(f)
    # At the near-peak crossing, raising Tctrl on the middle branch raises Tmax.
    back = one_point_control!(f; mode=:fixed_ratio, direction=1, max_steps=18,
        initial_temperature_decrement=8., max_temperature_decrement=12.,
        initial_control_spacing=.998, unstable_control_spacing=.999,
        max_time_steps=0, max_consecutive_errors=8)
    isempty(back) && error("The middle-branch handoff returned no solutions")
    turn = argmax(q.global_strain_rate for q in back)
    1 < turn < length(back) && last(back).max_temperature > back[turn].max_temperature ||
        error("The upward trace did not bracket a global-strain maximum")
    println("Diffusion two-point maximum axial strain=$(two[fold].max_strain_rate) /s",
        " at Tmax=$(two[fold].max_temperature) K")
    println("Middle-branch handoff at $(p.max_temperature) K. The upward trace turned ",
        "at $(back[turn].global_strain_rate) /s and ended at $(last(back).max_temperature) K")
    return (; two, fold, back, turn)
end

if abspath(PROGRAM_FILE) == @__FILE__
    which = isempty(ARGS) ? "both" : only(ARGS)
    which in ("twin","diffusion","both") || error("expected twin, diffusion or both")
    BLAS.set_num_threads(1)
    gas = CreateSolution(joinpath(@__DIR__,"..","..","mechanism","gri30.yaml"))
    which in ("twin","both") && twin_extinction(gas)
    which in ("diffusion","both") && diffusion_extinction(gas)
end

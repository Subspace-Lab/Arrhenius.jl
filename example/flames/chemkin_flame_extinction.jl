# julia --project=. example/flames/chemkin_flame_extinction.jl [premixed_n2|twin|diffusion|all]
using Arrhenius
using LinearAlgebra
using Printf

function premixed_n2_extinction(gas)
    reactants, products = "CH4:1,O2:2,N2:7.52", "N2:1"
    inlet_density(x) = one_atm * dot(mole_fractions(gas, x), gas.MW) / (Arrhenius.R * 296.)
    rho_mix, rho_n2 = inlet_density(reactants), inlet_density(products)
    mdot_reactants = 0.80 * rho_mix
    mdot_products = mdot_reactants * sqrt(rho_n2 / rho_mix)
    f = CounterflowPremixedFlame(gas; reactants, products, T_reactants=296., T_products=296.,
        P=one_atm, width=.014, grid=range(0., .014; length=61), mdot_reactants,
        mdot_products)
    solve!(f; ratio=3., slope=.1, curve=.1, prune=0.)
    # Approach the fold on the stable branch while retaining equal inlet momentum.
    for speed in (.95, 1.1, 1.3, 1.5, 1.7, 1.85, 2., 2.1)
        scale = speed / .80
        set_mass_flux!(f; reactants=mdot_reactants * scale, products=mdot_products * scale)
        solve!(f; ratio=3., slope=.1, curve=.1, prune=.02, auto=false)
    end
    points = one_point_control!(f; mode=:equal_momentum, side=:fuel, refine_grid=true,
        initial_control_spacing=.995, unstable_control_spacing=.999,
        initial_temperature_decrement=6., max_temperature_decrement=6.,
        target_delta_Tmax=10., max_steps=35, max_time_steps=0, max_consecutive_errors=12)
    isempty(points) && error("The premixed methane/air–nitrogen trace returned no solutions")

    println("GRI-Mech 3.0, premixed methane/air opposed by pure nitrogen")
    println("Step  Tmax(K)  VFuel(cm/s)  VOxid(cm/s)  KGlobal(/s)  KExt(/s)  KFuel(/s)  KOxid(/s)")
    rates = map(enumerate(points)) do (i, p)
        f.grid, f.state = p.grid, p.state
        r = extinction_strain_rates(f)
        v = velocity(f)
        @printf("%4d %8.2f %12.3f %12.3f %12.3f %9.3f %10.3f %10.3f\n",
            i, p.max_temperature, 100first(v), 100last(v), r.global_strain_rate,
            r.characteristic_strain_rate, r.fuel_max_strain_rate, r.oxidizer_max_strain_rate)
        r
    end
    fold = argmax(p.fuel_mass_flux for p in points)
    kext_turn = argmax(r.characteristic_strain_rate for r in rates)
    1 < fold < length(points) && 1 < kext_turn < length(points) &&
        last(points).max_temperature < points[fold].max_temperature ||
        error("The premixed trace did not bracket both the mass-flux and KExt maxima")
    println("Mass-flux maximum at step $fold, KExt maximum at step $kext_turn.")
    println("CHEMKIN Tutorial 2.3.10 (17 species), step 425: Tmax ≈ 1775–1780 K, ",
        "VFuel ≈ 203 and VOxid ≈ -201 cm/s, KGlobal = 289.42, KExt ≈ 550, ",
        "KFuel ≈ 2500 and KOxid ≈ 1400 /s.")
    return (; points, fold, kext_turn, rates)
end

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
    println("Twin strain rates [1/s] ", rates)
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
    which = isempty(ARGS) ? "all" : only(ARGS)
    which in ("premixed_n2","twin","diffusion","all") || error("expected premixed_n2, twin, diffusion or all")
    BLAS.set_num_threads(1)
    gas = CreateSolution(joinpath(@__DIR__,"..","..","mechanism","gri30.yaml"))
    which in ("premixed_n2","all") && premixed_n2_extinction(gas)
    which in ("twin","all") && twin_extinction(gas)
    which in ("diffusion","all") && diffusion_extinction(gas)
end

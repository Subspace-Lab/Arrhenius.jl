# julia --project=. example/flames/diffusion_flame_extinction.jl test/data/cantera_flux_gradient_mass/h2o2.yaml
# Follow the last burning H₂/O₂ solution using the Fiala–Sattelmayer (2014) strain scaling.
using Arrhenius

function diffusion_flame_extinction(gas)
    flame = CounterflowDiffusionFlame(gas; fuel="H2:1", oxidizer="O2:1",
        mdot_fuel=0.5, mdot_oxidizer=3.0, T_fuel=300, T_oxidizer=500, P=1e5, width=0.018)
    # Use Cantera's weighted correction criterion near the extinction fold.
    criteria = (; ratio=3.0, slope=0.1, curve=0.2, prune=0.03,
        cantera_compatible=true, max_time_steps=500)
    solve!(flame; criteria...)
    burning = deepcopy(flame)
    alpha, burning_alpha, increment = 1.0, 1.0, 1.0
    previous_peak = maximum(temperature(flame))
    while true
        trial_alpha = alpha + increment
        scale_counterflow_flame!(flame; strain_factor=trial_alpha/alpha)
        try
            solve!(flame; auto=false, criteria...)
        catch err
            # The Cantera sample encounters hot, unconverged iterates near the fold.
            # Use one as the next initial guess while retaining the converged checkpoint.
            err isa ErrorException && err.msg == "native counterflow continuation solver did not converge" || rethrow()
            maximum(temperature(flame)) > flame.oxidizer_temperature + 1 || rethrow()
            @warn "Using an unconverged hot iterate as a predictor" trial_alpha
            alpha = trial_alpha
            continue
        end
        peak = maximum(temperature(flame))
        println("Relative strain = ", trial_alpha, ", peak temperature = ", peak, " K")
        if !isapprox(peak, flame.oxidizer_temperature; rtol=1e-5, atol=1e-8)
            alpha = trial_alpha
            burning_alpha = alpha
            burning = deepcopy(flame)
        elseif previous_peak - peak < 1 && increment < 0.001
            break
        else
            # Repeat from the last burning state with a finer strain increment.
            increment /= 50
            flame = deepcopy(burning)
            alpha = burning_alpha
        end
        previous_peak = peak
    end
    println("Last burning peak temperature = ", maximum(temperature(burning)), " K")
    for mode in (:mean, :max, :potential_flow_fuel, :potential_flow_oxidizer, :stoichiometric)
        println(mode, " = ", strain_rate(burning, mode; fuel="H2"), " 1/s")
    end
    return burning
end

if abspath(PROGRAM_FILE) == @__FILE__
    diffusion_flame_extinction(CreateSolution(only(ARGS)))
end

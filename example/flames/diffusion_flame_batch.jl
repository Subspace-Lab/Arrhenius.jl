# julia --project=. example/flames/diffusion_flame_batch.jl test/data/cantera_flux_gradient_mass/h2o2.yaml
# Scale pressure from 1 to 100 bar, then restart at 1 bar and raise the strain to extinction.
using Arrhenius

struct FlameExtinguished <: Exception end

function diffusion_flame_batch(gas)
    flame = CounterflowDiffusionFlame(gas; fuel="H2:1", oxidizer="O2:1",
        mdot_fuel=0.5, mdot_oxidizer=3.0, T_fuel=300, T_oxidizer=300, P=1e5, width=0.018)
    criteria = (; ratio=3.0, slope=0.1, curve=0.2, prune=0.03)
    function interrupt(count)
        maximum(temperature(flame)) < 900 && throw(FlameExtinguished())
    end
    solve!(flame; interrupt, criteria...)
    initial = deepcopy(flame)
    for p_bar in round.(10.0 .^ range(0, 2; length=50); digits=1)
        previous = deepcopy(flame)
        scale_counterflow_flame!(flame; pressure_factor=p_bar/(flame.pressure/1e5))
        try
            solve!(flame; auto=false, interrupt, criteria...)
        catch err
            err isa FlameExtinguished || err isa ErrorException || rethrow()
            flame = previous
            @warn "Skipping pressure level after failed solve" p_bar err
            continue
        end
        println("Pressure = ", p_bar, " bar, peak temperature = ", maximum(temperature(flame)), " K")
    end

    flame = initial
    for step in Iterators.countfrom(1)
        scale_counterflow_flame!(flame; strain_factor=1.25)
        try
            solve!(flame; auto=false, interrupt, criteria...)
        catch err
            err isa FlameExtinguished || rethrow()
            println("Flame extinguished on strain step ", step)
            break
        end
        println("Strain step ", step, ", maximum strain = ", strain_rate(flame), " 1/s")
    end
    return flame
end

if abspath(PROGRAM_FILE) == @__FILE__
    diffusion_flame_batch(CreateSolution(only(ARGS)))
end

using Arrhenius, Test, YAML

function reduction_test_mechanism(path, names, channels)
    gas = Dict("name"=>"gas", "thermo"=>"ideal-gas", "kinetics"=>"gas",
               "elements"=>["Ar"], "species"=>names, "reactions"=>"all")
    species = [Dict("name"=>name, "composition"=>Dict("Ar"=>1),
                    "thermo"=>Dict("model"=>"constant-cp", "cp0"=>"21000 J/kmol/K"))
               for name in names]
    reactions = [Dict("equation"=>equation, "duplicate"=>duplicate,
                      "rate-constant"=>Dict("A"=>rate, "b"=>0.0, "Ea"=>0.0))
                 for (equation, rate, duplicate) in channels]
    YAML.write_file(path, Dict("description"=>"Native reduction analytical test.\nEqual-mass inert tracers.",
                               "phases"=>[gas], "species"=>species, "reactions"=>reactions))
end

function reduction_test_integrate(problem; steps=512)
    u = copy(problem.u0)
    t0, t1 = problem.tspan
    dt = (t1-t0)/steps
    a,b,c,d = (similar(u) for _ in 1:4)
    for i in 0:steps-1
        t = t0+i*dt
        problem.f(a, u, problem.p, t)
        problem.f(b, u+dt*a/2, problem.p, t+dt/2)
        problem.f(c, u+dt*b/2, problem.p, t+dt/2)
        problem.f(d, u+dt*c, problem.p, t+dt)
        u .+= dt*(a+2b+2c+d)/6
    end
    return u
end

function reduction_test_product(gas, point; product="B")
    reactor = IdealGasReactor(gas; temperature=point.temperature, pressure=101325.,
        mass_fractions=Dict("A"=>1.0), constraint=:constant_volume, energy=:isothermal)
    endpoint = solve_reactor(reactor, (0.0,point.time); integrator=reduction_test_integrate)
    return endpoint[findfirst(==(product), gas.species_names)]
end

@testset "Mechanism reduction tests cumulative physical error" begin
    mktempdir() do directory
        input = joinpath(directory, "full.yaml")
        output = joinpath(directory, "reduced.yaml")
        channels = [("A => B",2.0,false), ("A => C",0.009,true), ("A => C",0.009,true),
                    ("A => D",0.019,false)]
        reduction_test_mechanism(input, ["A","B","C","D"], channels)
        reference_bytes = read(input)
        points = [(temperature=600.0,time=0.4), (temperature=1000.0,time=1.0)]
        quantity = reduction_test_product
        result = reduce_reactions(input, output; operating_points=points, quantity,
            atol=[0.004,0.008])
        @test result.output == output
        @test result.phase == "gas"
        @test read(input) == reference_bytes
        @test result.kept_reactions == [1,4]
        @test result.removed_reactions == [2,3]
        @test [d.reactions for d in result.decisions] == [[1], [2,3], [4]]
        @test [d.accepted for d in result.decisions] == [false,true,false]

        # A first-order competing channel only changes the total rate.
        product(total,time) = -2*expm1(-total*time)/total
        @test result.cases[1].reference ≈ product(2.037,0.4) atol=1e-10
        @test result.cases[2].value ≈ product(2.019,1.0) atol=1e-10
        @test result.cases[2].absolute_error ≈ product(2.019,1.0)-product(2.037,1.0) atol=1e-10
        last_trial = last(result.decisions).cases
        @test last_trial[1].accepted && !last_trial[2].accepted
        @test last_trial[2].absolute_error ≈ product(2.0,1.0)-product(2.037,1.0) atol=1e-10
        @test product(2.018,1.0)-product(2.037,1.0) < last_trial[2].allowed_error

        gas = CreateSolution(output)
        @test gas.n_reactions == 2
        @test gas.species_names == ["A", "B", "C", "D"]
        @test YAML.load_file(output)["reactions"] == YAML.load_file(input)["reactions"][[1,4]]
        @test YAML.load_file(output)["description"] == YAML.load_file(input)["description"]
        @test quantity(gas, points[2]) == result.cases[2].value

        isolated = reduce_reactions(input, joinpath(directory,"only_four.yaml");
            operating_points=points, quantity, atol=0.008, candidates=[4])
        @test isolated.removed_reactions == [4]
        @test isolated.cases[2].absolute_error ≈ product(2.018,1.0)-product(2.037,1.0) atol=1e-10
        reversed = reduce_reactions(input, joinpath(directory,"reverse_input_order.yaml");
            operating_points=points, quantity, rtol=0.0094, candidates=[4,3,2,1])
        @test reversed.removed_reactions == [2,3]
        @test [d.reactions for d in reversed.decisions] == [[1],[2,3],[4]]
        @test !last(reversed.decisions).accepted

        invalid = joinpath(directory,"invalid.yaml")
        @test_throws ArgumentError reduce_reactions(input, invalid; operating_points=points,
            quantity, atol=0.008, candidates=[2])
        @test !ispath(invalid)
        @test_throws ArgumentError reduce_reactions(input, output; operating_points=points, quantity)
        @test read(input) == reference_bytes
        zero_tolerance = reduce_reactions(input, invalid; operating_points=points, quantity)
        @test zero_tolerance.output === nothing
        @test isempty(zero_tolerance.removed_reactions)
        @test !ispath(invalid)

        rejected_trial(gas, point) = gas.n_reactions == 1 ? nothing : quantity(gas, point)
        rejects = reduce_reactions(input, joinpath(directory,"valid_before_failed_case.yaml");
            operating_points=points, quantity=rejected_trial, atol=0.008)
        @test rejects.removed_reactions == [2,3]
        @test isinf(last(rejects.decisions).cases[2].absolute_error)
        throws_after_acceptance(gas, point) = gas.n_reactions == 1 ? error("solver exception") :
                                              quantity(gas, point)
        @test_throws ErrorException reduce_reactions(input, invalid; operating_points=points,
            quantity=throws_after_acceptance, atol=0.008)
        @test !ispath(invalid)
    end
end

@testset "Structural rewrite preserves units and phase scope" begin
    mktempdir() do directory
        input = joinpath(directory, "full.yaml")
        output = joinpath(directory, "reduced.yaml")
        reduction_test_mechanism(input, ["A","B","C"], [("A => B",0.002,false),
                                 ("A => C",0.00001,false)])
        document = YAML.load_file(input)
        pushfirst!(document["reactions"], Dict("units"=>Dict("time"=>"ms")))
        push!(document["phases"], merge(first(document["phases"]), Dict("name"=>"other")))
        YAML.write_file(input, document)
        bytes = read(input)
        operating_points = [(temperature=600.,time=1.0)]
        quantity = reduction_test_product
        @test_throws ArgumentError reduce_reactions(input, output; operating_points, quantity, atol=.01)
        result = reduce_reactions(input, output; operating_points, quantity, atol=.01, phase="other")
        @test result.removed_reactions == [2]
        @test result.kept_reactions == [1]
        @test result.cases[1].value ≈ -expm1(-2) atol=1e-10
        reduced = YAML.load_file(output)
        @test only(reduced["phases"]) == document["phases"][2]
        @test reduced["reactions"][1] == first(document["reactions"])
        @test read(input) == bytes
        @test CreateSolution(output; phase="other").n_reactions == 1

        invalid = joinpath(directory,"invalid.yaml")
        for reference in (Dict("reactions"=>["some-other.yaml/reactions"]),
                          Dict("species"=>[Dict("some-other.yaml/species"=>"all")]),
                          Dict("rate-multipliers"=>Dict("0"=>0.5)))
            modified = copy(document)
            modified["phases"] = [merge(first(document["phases"]),reference)]
            YAML.write_file(input,modified)
            @test_throws ArgumentError reduce_reactions(input, invalid; operating_points, quantity)
            @test !ispath(invalid)
        end
    end
end

@testset "Specialized chemistry remains intact" begin
    mktempdir() do directory
        input = joinpath(directory, "full.yaml")
        output = joinpath(directory, "reduced.yaml")
        channels = [("A => B",2.0,false), ("A => C",1e-5,false),
                    ("B => D",1e-5,false), ("B + M => D + M",1e-5,false)]
        reduction_test_mechanism(input, ["A","B","C","D"], channels)
        document = YAML.load_file(input)
        document["reactions"][4]["type"] = "three-body"
        document["reactions"][4]["efficiencies"] = Dict("A"=>2.0)
        YAML.write_file(input, document)
        points = [(temperature=600.,time=1.0)]
        quantity = reduction_test_product
        result = reduce_reactions(input, output; operating_points=points, quantity, atol=.01)
        @test result.removed_reactions == [2]
        @test [d.reactions for d in result.decisions] == [[1],[2]]
        @test YAML.load_file(output)["reactions"] == document["reactions"][[1,3,4]]
        @test CreateSolution(output).n_reactions == 3
    end
end

@testset "Longer physical chain reduction" begin
    mktempdir() do directory
        input = joinpath(directory, "chain.yaml")
        output = joinpath(directory, "skeleton.yaml")
        names = string.(collect('A':'I'))
        chain = [("$a => $b",1.0,false) for (a,b) in zip(names[1:6],names[2:7])]
        append!(chain, [("A => H",1e-7,false), ("D => I",1e-7,false)])
        reduction_test_mechanism(input,names,chain)
        points = [(temperature=750.,time=2.0), (temperature=825.,time=5.0)]
        quantity(gas,point) = reduction_test_product(gas,point; product="G")
        result = reduce_reactions(input,output; operating_points=points, quantity, atol=1e-6)
        @test result.kept_reactions == collect(1:6)
        @test result.removed_reactions == [7,8]
        @test [d.accepted for d in result.decisions] == [false,false,false,false,false,false,true,true]
        gas = CreateSolution(output)
        t = points[2].time
        analytical = 1-exp(-t)*sum(t^n/factorial(n) for n in 0:5)
        @test gas.n_reactions == 6
        @test quantity(gas,points[2]) ≈ analytical atol=1e-9
        # Full mechanism from an independent Poisson-uniformized Markov chain.
        @test result.cases[2].reference ≈ 0.38403929760363 atol=1e-9
        @test all(c -> c.absolute_error < 1e-6, result.cases)
    end
end

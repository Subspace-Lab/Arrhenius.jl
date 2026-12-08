using Test, Arrhenius, NPZ, LinearAlgebra

@testset "counterflow diagnostics and restart" begin
    gas = CreateSolution(joinpath(@__DIR__, "..", "mechanism", "h2o2.yaml"))
    inlets = (;fuel="H2:1", oxidizer="O2:1", mdot_fuel=0.5, mdot_oxidizer=3.0, T_oxidizer=500.0)

    @testset "strain on a shifted nonuniform grid" begin
        z = [0.,1.,3.,6.,10.] .+ 3
        f = CounterflowDiffusionFlame(gas; inlets..., grid=z)
        iH, iO = [findfirst(==(name), gas.species_names) for name in ("H2","O2")]
        # A non-monotone composition gives two fuel-to-oxidizer crossings.
        phi = [2.,0.5,2.,0.5,0.2]
        X = zeros(gas.n_species,length(z))
        for j in eachindex(z)
            X[[iH,iO],j] = [2phi[j],1] ./ (1+2phi[j])
            Y = X[:,j] .* gas.MW
            f.state[2:gas.n_species+1,j] = Y ./ sum(Y)
        end
        f.state[1,:] = range(0.3,0.5;length=length(z))
        v = .-(z .- first(z)).^2
        rho = f.pressure .* vec(gas.MW' * X) ./ (Arrhenius.R .* temperature(f))
        f.state[end,:] = rho .* v
        f.state[end-1,:] .= -4 / Arrhenius._counterflow_Lscale
        @test velocity(f) ≈ v
        @test mole_fractions(f) ≈ X
        @test density(f) ≈ rho
        @test strain_rate(f,:mean) ≈ 10
        @test strain_rate(f) ≈ 16
        @test strain_rate(f,"max") ≈ 16
        @test strain_rate(f,"potential_flow_fuel") ≈ sqrt(4/first(rho))
        @test strain_rate(f,:potential_flow_oxidizer) ≈ sqrt(4/last(rho))
        # Gradient magnitudes at the first pair of grid points are 1 and 3.
        @test strain_rate(f,:stoichiometric;fuel=:H2) ≈ 1 + (2/3)*(3-1)
        @test strain_rate(f,:stoichiometric;fuel="H2",stoich=0.5) ≈ 7/3
        # These ratios put every node on one side of stoichiometry.
        @test all(0.01 .* X[iH,:] ./ X[iO,:] .< 1)
        @test strain_rate(f,:stoichiometric;fuel="H2",stoich=0.01) ≈ abs((v[2]-v[1])/(z[2]-z[1]))
        @test all(10 .* X[iH,:] ./ X[iO,:] .> 1)
        @test strain_rate(f,:stoichiometric;fuel="H2",stoich=10.) ≈ abs((v[end]-v[end-1])/(z[end]-z[end-1]))
        malformed = deepcopy(f)
        malformed.state[1+iH,3] = NaN
        @test_throws ArgumentError strain_rate(malformed,:stoichiometric;fuel="H2")
        @test_throws ArgumentError strain_rate(malformed,:stoichiometric;fuel="H2",stoich=0.01)
        @test strain_rate(f,:stoichiometric;fuel="O2",oxidizer="H2",stoich=1.) ≈ 1
        @test_throws ArgumentError strain_rate(f,:stoichiometric)
        @test_throws ArgumentError strain_rate(f,:stoichiometric;fuel="H2",oxidizer="OH")
        @test_throws ArgumentError strain_rate(f,:stoichiometric;fuel="He")
        @test_throws ArgumentError strain_rate(f,:stoichiometric;fuel="H2",oxidizer="He",stoich=1.)
        @test_throws ArgumentError strain_rate(f,:stoichiometric;fuel="H2O")
        for bad in (NaN,Inf,0.,-1.)
            @test_throws ArgumentError strain_rate(f,:stoichiometric;fuel="H2",stoich=bad)
        end
        @test_throws ArgumentError strain_rate(f,"other")
        f.state[end-1,1] = 1
        @test_throws DomainError strain_rate(f,:potential_flow_fuel)
        @test_throws DomainError strain_rate(f,:potential_flow_oxidizer)
    end

    @testset "restart, resume and invalid archives" begin
        grid = collect(range(0,0.018;length=12))
        f = CounterflowDiffusionFlame(gas; inlets..., grid)
        solve!(f;refine_grid=false)
        mktempdir() do dir
            path = joinpath(dir,"flame.npz")
            dest = CounterflowDiffusionFlame(gas; inlets..., width=0.025)
            set_radiation!(dest,true;boundary_emissivities=(0.3,0.7))
            dest.fixed_temperature = temperature(dest)
            dest.flux_gradient_basis = :mass
            dest.pressure *= 2
            for control in (false,true)
                if control
                    set_two_point_control!(f;temperature=0.8maximum(temperature(f)),decrement=5.)
                    solve!(f;refine_grid=false,auto=false)
                end
                @test save_flame(path,f;overwrite=control) == path
                @test restore_flame!(dest,path) === dest
                @test dest.converged
                for k in fieldnames(typeof(f))
                    @test getfield(dest,k) == getfield(f,k)
                end
                @test reinterpret(UInt64,vec(dest.state)) == reinterpret(UInt64,vec(f.state))
                @test_throws ArgumentError save_flame(path,f)
            end
            saved = npzread(path)
            # Resume two restored copies of the same physical state.
            restore_flame!(f,path)
            for flame in (f,dest)
                set_two_point_control!(flame;temperature=0.8maximum(temperature(flame)),decrement=1.)
                solve!(flame;refine_grid=false,auto=false)
            end
            @test f.control_points == dest.control_points && f.state == dest.state
            @test f.fuel_mass_flux == dest.fuel_mass_flux && f.oxidizer_mass_flux == dest.oxidizer_mass_flux

            @testset "restart with a warm destination" begin
                source, warm, cold = deepcopy(f), deepcopy(f), deepcopy(f)
                options = (;refine_grid=false, auto=false, cantera_compatible=true)
                function advance!(flame, decrement)
                    zl, tl, zr, tr = flame.control_points
                    flame.control_points = (zl,tl-decrement,zr,tr-decrement)
                    solve!(flame;options...)
                end
                # Different states and targets on the same grid have the same
                # structural fingerprint, so restore must explicitly discard the LU.
                advance!(source,0.05)
                advance!(warm,0.15)
                sw = Arrhenius._counterflow_workspace(source)
                dw = Arrhenius._counterflow_workspace(warm)
                @test sw.jac_valid && dw.jac_valid
                save_flame(joinpath(dir,"warm.csv"),source)
                @test_throws ArgumentError save_flame(path,source)
                @test_throws SystemError save_flame(joinpath(dir,"absent","flame.npz"),source)
                @test sw.jac_valid
                invalid = joinpath(dir,"invalid-warm.npz")
                npzwrite(invalid,merge(saved,Dict("soret"=>[2])))
                @test_throws ArgumentError restore_flame!(warm,invalid)
                @test dw.jac_valid

                restart = joinpath(dir,"warm.npz")
                save_flame(restart,source)
                @test sw.jac_valid
                restore_flame!(warm,restart)
                @test !dw.jac_valid
                restore_flame!(cold,restart)
                for flame in (source,warm,cold)
                    advance!(flame,0.05)
                end
                @test solver_stats(source).jacobians == 0
                @test solver_stats(cold).jacobians > 0
                @test reinterpret(UInt64,warm.state) == reinterpret(UInt64,cold.state)
                @test warm.fuel_mass_flux === cold.fuel_mass_flux
                @test warm.oxidizer_mass_flux === cold.oxidizer_mass_flux
                @test solver_stats(warm).jacobians == solver_stats(cold).jacobians
                @test solver_stats(warm).newton_iterations == solver_stats(cold).newton_iterations
            end

            for basis in (:mass,:mole)
                csv = joinpath(dir,"$basis.csv")
                save_flame(csv,f;basis)
                table = read_flame_csv(csv)
                @test table.columns[1:7] == ["z_m","velocity_m_s","spread_rate_1_s",
                    "pressure_curvature_Pa_per_m2","temperature_K","density_kg_m3","heat_release_W_m3"]
                @test table.columns[8:end] == (basis === :mass ? "Y_" : "X_") .* gas.species_names
                @test table.data[:,1:7] == hcat(f.grid,velocity(f),spread_rate(f),pressure_curvature(f),
                    temperature(f),density(f),heat_release_rate(f))
                @test table.data[:,8:end] == transpose(basis === :mass ? mass_fractions(f) : mole_fractions(f))
            end
            @test maximum(heat_release_rate(f)) > 0
            @test_throws ArgumentError save_flame(joinpath(dir,"bad.csv"),f;basis=:volume)
            @test_throws ArgumentError save_flame(joinpath(dir,"bad.txt"),f)

            # Preserve array contents and identity even when validation fails late.
            fields = fieldnames(typeof(dest))
            before = [getfield(dest,k) for k in fields]
            values = [v isa AbstractArray ? copy(v) : v for v in before]
            dest_stats = solver_stats(dest)
            previous_stats = deepcopy(dest_stats)
            stats_unchanged() = solver_stats(dest) === dest_stats &&
                all(k -> isequal(getfield(dest_stats,k), getfield(previous_stats,k)), fieldnames(typeof(dest_stats)))
            zl, tl, zr, tr = saved["two_point_control"]
            invalid = joinpath(dir,"invalid.npz")
            for (key,value,err) in (
                ("format_utf8",UInt8[1],ArgumentError),
                ("mechanism_signature_utf8",UInt8[1],ArgumentError),
                ("species_names_utf8",UInt8[1],ArgumentError),
                ("grid",reverse(f.grid),ArgumentError),
                ("grid",f.grid[1:4],ArgumentError),
                ("state",saved["state"][1:end-1,:],DimensionMismatch),
                ("two_point_control",[first(f.grid),tl,zr,tr],ArgumentError),
                ("two_point_control",[nextfloat(zl),tl,zr,tr],ArgumentError),
                ("two_point_control",[zr,tl,zl,tr],ArgumentError),
                ("anchor",[0],ArgumentError),
                ("dependent_species",[0],ArgumentError),
                ("radiation",[1.,0.2,2.],ArgumentError),
                ("gradient_basis_utf8",UInt8[1],ArgumentError),
                ("soret",[1],ArgumentError),
                ("fixed_temperature",temperature(f),ArgumentError))
                npzwrite(invalid,merge(saved,Dict(key=>value)))
                @test_throws err restore_flame!(dest,invalid)
                @test all(i->getfield(dest,fields[i]) === before[i] && before[i] == values[i], eachindex(fields))
                @test stats_unchanged()
            end
            for invalid_T in (NaN, Inf, -0.1, 0.0, floatmax(Float64))
                state = copy(saved["state"])
                state[1,2] = invalid_T
                npzwrite(invalid,merge(saved,Dict("state"=>state)))
                @test_throws ArgumentError restore_flame!(dest,invalid)
                @test all(i->getfield(dest,fields[i]) === before[i] && before[i] == values[i], eachindex(fields))
                @test stats_unchanged()
            end
            # A legal but unsatisfied target must not retain a stale convergence flag.
            npzwrite(invalid,merge(saved,Dict("two_point_control"=>[zl,tl+2,zr,tr])))
            restore_flame!(dest,invalid)
            @test !dest.converged
            # Change the interior chemistry at fixed density. Both control targets
            # and all continuity and boundary constraints still hold, so only
            # the componentwise backward-error check can catch this perturbation.
            perturbed = copy(saved["state"])
            j = length(f.grid) ÷ 2
            a = argmax(@view perturbed[2:gas.n_species+1,j])
            b = a == 1 ? 2 : 1
            delta = 0.01 * perturbed[a+1,j]
            perturbed[a+1,j] -= delta
            perturbed[b+1,j] += delta * gas.MW[b]/gas.MW[a]
            npzwrite(invalid,merge(saved,Dict("state"=>perturbed)))
            restore_flame!(dest,invalid)
            @test !dest.converged
            @test stats_unchanged()
            w = CounterflowWorkspace(dest)
            r = counterflow_residual!(similar(dest.state),dest,dest.state,w)
            @test Arrhenius._counterflow_constraints_converged(dest,r,1e-8,w)

            disable_two_point_control!(f)
            f.fixed_temperature = temperature(f)
            f.flux_gradient_basis = :mass
            set_radiation!(f,true;boundary_emissivities=(0.25,0.75))
            save_flame(path,f;overwrite=true)
            restore_flame!(dest,path)
            @test dest.control_points === nothing && dest.state == f.state
            @test dest.fixed_temperature == f.fixed_temperature && dest.flux_gradient_basis === :mass
            @test dest.radiation_enabled && dest.boundary_emissivities == (0.25,0.75)
        end
    end
end

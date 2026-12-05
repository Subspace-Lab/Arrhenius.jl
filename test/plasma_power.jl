@testset "Bracketed plasma power at an accepted gas state" begin
    mktempdir() do directory
        path,_ = PlasmaThermochemistryTests.fixture(directory)
        mechanism = PlasmaMechanism(path)
        options = TwoTermOptions(rtol=1e-8)
        td = 1e-21
        thermal_bracket = (0.0,0.95td)
        boltzmann_bracket = (2td,2.5td)
        target_field = 2.31td
        # Prescribed-field baseline in the synthetic thermal fixture. Evaluate
        # power separately from the new inverse using electron number density.
        forward = PlasmaState(mechanism)
        set_reduced_electric_field!(forward,target_field)
        update_eedf!(forward;options)
        prescribed = plasma_properties(forward)
        ne = prescribed.rho * prescribed.Y[mechanism.electron_index] /
            mechanism.MW[mechanism.electron_index] * 6.02214076e26
        q = 1.602176634e-19 * ne * prescribed.electron_mobility * prescribed.electric_field^2
        @test q ≈ 3.68841840639e12 rtol=5e-8

        state = PlasmaState(mechanism)
        original = plasma_properties(state)
        @test set_absorbed_power_density!(state,q; bracket=boltzmann_bracket,options) === state
        high = plasma_properties(state)
        @test high.reduced_electric_field ≈ target_field rtol=5e-8
        @test high.joule_heating ≈ q rtol=options.rtol
        @test (high.T,high.Te,high.P,high.rho,high.Y) ==
            (original.T,original.Te,original.P,original.rho,original.Y)

        # At fixed gas conditions the fallback mobility is independent of E/N.
        low_forward = PlasmaState(mechanism)
        set_reduced_electric_field!(low_forward,thermal_bracket[2])
        update_eedf!(low_forward;options)
        low_ref = plasma_properties(low_forward)
        expected_low_field = thermal_bracket[2]*sqrt(q/low_ref.joule_heating)
        set_absorbed_power_density!(state,q; bracket=thermal_bracket,options)
        low = plasma_properties(state)
        @test low.reduced_electric_field ≈ expected_low_field rtol=options.rtol
        @test low.reduced_electric_field/td ≈ 0.414389306917 rtol=5e-8
        @test low.joule_heating ≈ high.joule_heating rtol=2options.rtol
        @test state.eedf.iterations == 0

        # Endpoint roots and user-controlled absolute residual.
        set_absorbed_power_density!(state,low_ref.joule_heating; bracket=thermal_bracket,options)
        @test plasma_properties(state).electric_field == low_ref.electric_field
        set_absorbed_power_density!(state,low_ref.joule_heating+1; bracket=thermal_bracket,
            options,power_rtol=1e-15,power_atol=2)
        @test plasma_properties(state).electric_field == low_ref.electric_field

        saved = (state.electric_field,state.eedf)
        @test_throws ArgumentError set_absorbed_power_density!(state,q; bracket=(0.0,2.5td),options)
        @test_throws ArgumentError set_absorbed_power_density!(state,-q; bracket=thermal_bracket,options)
        @test_throws ArgumentError set_absorbed_power_density!(state,q; bracket=(1td,1td),options)
        @test_throws DomainError set_absorbed_power_density!(state,1e14; bracket=thermal_bracket,options)
        @test_throws ErrorException set_absorbed_power_density!(state,q; bracket=thermal_bracket,
            options,power_rtol=1e-14,max_bisections=1)
        @test (state.electric_field,state.eedf) === saved
        set_absorbed_power_density!(state,0.0; bracket=thermal_bracket,options)
        @test iszero(plasma_properties(state).joule_heating)
        @test iszero(state.electric_field)
        @test_throws DomainError set_absorbed_power_density!(state,0.0; bracket=(0.1td,0.5td),options)
        set_absorbed_power_density!(state,0.0; bracket=(0.0,0.0),
            options=TwoTermOptions(low_field_threshold=0.0))
        @test iszero(state.electric_field) && state.eedf.iterations == 0
        @test_throws ArgumentError set_absorbed_power_density!(state,q;
            bracket=(0.0,nextfloat(options.low_field_threshold)),options)
        set_absorbed_power_density!(state,q; bracket=(0.0,options.low_field_threshold),options)
        @test state.eedf.iterations == 0
        @test plasma_properties(state).joule_heating ≈ q rtol=options.rtol
        set_absorbed_power_density!(state,0.0; bracket=(0.0,0.0),options)

        neutral = PlasmaState(mechanism; mole_fractions=Dict("H2"=>0.7,"H"=>0.3))
        @test_throws DomainError set_absorbed_power_density!(neutral,q; bracket=thermal_bracket,options)
        set_absorbed_power_density!(neutral,0.0; bracket=thermal_bracket,options)
        @test iszero(neutral.electric_field)

        for volume in (0.25,0.5)
            reactor = PlasmaEnergyReactor(state;volume)
            rhs = reactor_rhs(reactor)
            u = reactor_state(reactor)
            untouched = copy(u)
            @test set_absorbed_power_density!(rhs,u,q; bracket=boltzmann_bracket,options) === rhs
            p = reactor_properties(rhs,u)
            @test p.reduced_electric_field ≈ target_field rtol=5e-8
            du = similar(u)
            rhs(du,u)
            @test du[2] ≈ q*volume rtol=options.rtol
            @test du[2]/p.volume ≈ q rtol=options.rtol
            @test u == untouched && p.Te == original.Te

            reference = reactor_rhs(PlasmaEnergyReactor(forward;volume))
            update_eedf!(reference,u; reduced_field=p.reduced_electric_field,options)
            reference_du = similar(u)
            reference(reference_du,u)
            @test rhs.workspace.collision_rates ≈ reference.workspace.collision_rates rtol=2e-8
            @test du ≈ reference_du rtol=2e-8
            J,ref_J = zeros(length(u),length(u)),zeros(length(u),length(u))
            reactor_jacobian!(J,u,rhs)
            reactor_jacobian!(ref_J,u,reference)
            @test J ≈ ref_J rtol=2e-8
            old_caches = deepcopy((rhs.last_temperature,rhs.workspace.h,rhs.workspace.cp,
                rhs.workspace.s0,rhs.workspace.X,rhs.workspace.collision_rates))
            old_operating_point = (rhs.electric_field,rhs.eedf,rhs.mobility)
            altered = copy(u)
            altered[2] *= 1.05
            @test_throws ErrorException set_absorbed_power_density!(rhs,altered,q;
                bracket=boltzmann_bracket,options=TwoTermOptions(max_iterations=1))
            @test (rhs.electric_field,rhs.eedf,rhs.mobility) === old_operating_point
            @test (rhs.last_temperature,rhs.workspace.h,rhs.workspace.cp,
                rhs.workspace.s0,rhs.workspace.X,rhs.workspace.collision_rates) == old_caches
            again = similar(u)
            rhs(again,u)
            @test again == du
            old_J = copy(J)
            reactor_jacobian!(J,u,rhs)
            @test J == old_J
        end

        # The reactor overload uses the provided gas state, even when the
        # reactor was prepared from a different temperature and composition.
        hot = PlasmaState(mechanism;temperature=420,
            mole_fractions=Dict("H2"=>0.6,"H"=>0.396,"H+"=>0.002,"e"=>0.002))
        hot_field = 0.6td
        set_reduced_electric_field!(hot,hot_field)
        update_eedf!(hot;options)
        hot_q = plasma_properties(hot).joule_heating
        hot_u = reactor_state(PlasmaEnergyReactor(hot))
        cool_rhs = reactor_rhs(PlasmaEnergyReactor(state))
        set_absorbed_power_density!(cool_rhs,hot_u,hot_q; bracket=thermal_bracket,options)
        hot_properties = reactor_properties(cool_rhs,hot_u)
        @test hot_properties.T ≈ 420 rtol=1e-12
        @test hot_properties.reduced_electric_field ≈ hot_field rtol=5e-8
    end
end

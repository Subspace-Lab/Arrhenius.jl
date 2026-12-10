using Arrhenius, SHA, Test

@testset "Cantera Nakamura NH3/H2 free flame" begin
    mechanism = joinpath(@__DIR__, "..", "data", "nakamura_2017.yaml")
    @test bytes2hex(sha256(read(mechanism))) ==
          "f380148eb2fcb19d29888f9e18cae51ca3ded7c34f4f790bd14dcfc2eec37097"
    @test bytes2hex(sha256(read(mechanism * ".npz"))) ==
          "73f9e9a80e400ff1aa19d19a0757de3370cc23b327dcd227b910d417596b1b29"

    gas = CreateSolution(mechanism)
    flame = FreeFlame(gas; T=300.0, P=one_atm, X="NH3:0.7, H2:0.3, O2:0.5625, N2:2.115",
        width=0.03, transport_model=:mixture_averaged, discretization=:finite_difference)
    solve!(flame; ratio=3.0, slope=0.03, curve=0.06, prune=0.0)
    @test flame.converged && all(isfinite, flame.state)

    # Match the established 1% speed gate against the refined Cantera L8
    # reference for this case (Cantera 4.0.0a2 at 726522be4).
    reference_speed = 0.2105837610894335  # m/s
    @test abs(flame_speed(flame) - reference_speed) <= 0.01 * reference_speed

    # Apply the original TestFreeFlame.run_mix criterion at every grid point.
    inlet_mass_flux = flame.state[end, 1]
    @test isfinite(inlet_mass_flux) && inlet_mass_flux > 0
    mass_flux = density(flame) .* velocity(flame)
    @test all(abs.(mass_flux .- inlet_mass_flux) .<= max(1e-4 * abs(inlet_mass_flux), 1e-12))
end

using Arrhenius, Test

@testset "counterflow similarity scaling" begin
    gas = CreateSolution(joinpath(@__DIR__, "..", "mechanism", "h2o2.yaml"))
    f = CounterflowDiffusionFlame(gas; fuel="H2:1", oxidizer="O2:1",
        mdot_fuel=0.5, mdot_oxidizer=3.0)
    f.converged = true
    original = deepcopy(f)
    @test scale_counterflow_flame!(f; strain_factor=4, pressure_factor=16) === f
    @test !f.converged
    @test f.grid == original.grid / 64
    @test f.pressure == original.pressure * 16
    @test f.fuel_mass_flux == original.fuel_mass_flux * 64
    @test f.oxidizer_mass_flux == original.oxidizer_mass_flux * 64
    @test f.state[end, :] == original.state[end, :] * 64
    @test f.state[end-2, :] == original.state[end-2, :] * (4 * 64)
    @test f.state[end-1, :] == original.state[end-1, :] * (16 * 16^4)
    @test f.state[1:end-3, :] == original.state[1:end-3, :]
    small_int = deepcopy(original)
    scale_counterflow_flame!(small_int; pressure_factor=UInt8(4))
    @test small_int.state[end-1, :] == original.state[end-1, :] * 256
    for factor in (-1, 0, Inf, NaN)
        @test_throws ArgumentError scale_counterflow_flame!(f; strain_factor=factor)
        @test_throws ArgumentError scale_counterflow_flame!(f; pressure_factor=factor)
    end
    f.control_points = (f.grid[2], 1000.0, f.grid[end-1], 1000.0)
    @test_throws ArgumentError scale_counterflow_flame!(f)
    f.control_points = nothing
    f.state = vcat(f.state, f.state[end:end, :])
    @test_throws ArgumentError scale_counterflow_flame!(f)
end

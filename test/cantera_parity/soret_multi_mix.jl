using Arrhenius, SHA, Test

@testset "Cantera FreeFlame transport and Soret switching" begin
    mechanism = joinpath(@__DIR__, "..", "data", "cantera_flux_gradient_mass", "h2o2.yaml")
    multicomponent = mechanism * ".multicomponent.npz"
    @test bytes2hex(sha256(read(mechanism))) ==
          "0efc6c52862741a29e0c29b65d979c7d8cb409db5282bca83b9c5437b3d8c8d4"
    @test bytes2hex(sha256(read(mechanism * ".npz"))) ==
          "1cc087ea45a8451ebf575ee35d9edee90445c6d08260f0a92669ee4457f528b5"
    @test bytes2hex(sha256(read(multicomponent))) ==
          "1be2429c2adb45bf42b384578eff897a69a646cee6a0067888c75fc8b1af121d"

    gas = CreateSolution(mechanism)
    data = MultiTransportData(multicomponent, gas; mechanism)
    flame = FreeFlame(gas; T=300.0, P=101325.0, X="H2:1.0, O2:1.0", width=0.05)
    @test (flame.transport_model, flame.soret_enabled) == (:mixture_averaged, false)

    # Cantera TestFreeFlame.test_set_soret_multi_mix at 726522be4.
    # Each Cantera setter preserves the other option. Pass that option explicitly
    # when Arrhenius combines the two settings in set_transport!.
    set_transport!(flame, :multicomponent; data, soret=flame.soret_enabled)
    @test (flame.transport_model, flame.soret_enabled) == (:multicomponent, false)
    set_transport!(flame, flame.transport_model; soret=true)
    @test (flame.transport_model, flame.soret_enabled) == (:multicomponent, true)

    set_transport!(flame, :mixture_averaged; soret=flame.soret_enabled)
    @test (flame.transport_model, flame.soret_enabled) == (:mixture_averaged, true)
    set_transport!(flame, flame.transport_model; soret=false)
    @test (flame.transport_model, flame.soret_enabled) == (:mixture_averaged, false)

    set_transport!(flame, flame.transport_model; soret=true)
    @test (flame.transport_model, flame.soret_enabled) == (:mixture_averaged, true)
    set_transport!(flame, :multicomponent; soret=flame.soret_enabled)
    @test (flame.transport_model, flame.soret_enabled) == (:multicomponent, true)
end

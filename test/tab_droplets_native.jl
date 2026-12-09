using Arrhenius
using Test

@testset "Taylor analogy droplet breakup onset" begin
    water_drop(weber, viscosity) = TABDroplet(diameter=100e-6, liquid_density=1000.0,
        gas_density=1.2, surface_tension=0.072, liquid_viscosity=viscosity,
        slip_speed=sqrt(weber * 0.072 / (1.2 * 100e-6)))

    zero_slip = water_drop(0, 0.001)
    @test tab_deformation(zero_slip, 12.0) == (deformation=0.0, deformation_rate=0.0)
    @test tab_breakup_time(zero_slip) === nothing
    @test tab_breakup_time(water_drop(11.9, 0.0)) === nothing

    # In this fixture the computed diameter-based Weber number is exactly 12.
    tangent = TABDroplet(diameter=1, liquid_density=1, gas_density=1, surface_tension=3,
                         liquid_viscosity=0, slip_speed=6)
    @test tangent.weber_number == 12
    @test tab_deformation(tangent, π / tangent.natural_frequency).deformation ≈ 1
    @test tab_breakup_time(tangent) === nothing

    inviscid = water_drop(15, 0.0)
    @test inviscid.natural_frequency ≈ 67882.25099390854
    @test tab_breakup_time(inviscid) ≈ 32.61968192225803e-6 rtol=1e-12
    @test tab_breakup_time(water_drop(12.2, 0.001)) === nothing
    @test tab_breakup_time(water_drop(15, 0.1)) === nothing

    for (weber, viscosity, expected) in ((12.5, 0.001, 42.30253817928789e-6),
                                         (15.0, 0.001, 33.21584883109748e-6),
                                         (30.0, 0.1,   66.83244065178725e-6))
        drop = water_drop(weber, viscosity)
        onset = tab_breakup_time(drop)
        @test onset ≈ expected rtol=1e-11
        @test tab_deformation(drop, 0.0) == (deformation=0.0, deformation_rate=0.0)
        @test tab_deformation(drop, onset).deformation ≈ 1 rtol=1e-12
        @test tab_deformation(drop, onset).deformation_rate > 0
        @test tab_deformation(drop, 0.999onset).deformation < 1
        @test tab_deformation(drop, 1.001onset).deformation > 1
    end
    water = water_drop(15, 0.001)
    @test water.damping_ratio ≈ 0.014731391274719743
    @test water.weber_number ≈ 15
    @test tab_deformation(water, 1e-12).deformation ≈ (15 / 48) *
        (water.natural_frequency * 1e-12)^2 rtol=1e-8

    critical_drop(; gas_density=1.5, liquid_viscosity=0.4) =
        TABDroplet(diameter=2, liquid_density=1, gas_density=gas_density,
                   surface_tension=0.125, liquid_viscosity=liquid_viscosity, slip_speed=1)
    critical = critical_drop()
    @test critical.damping_ratio == 1
    @test critical.weber_number == 24
    @test tab_breakup_time(critical) === nothing
    @test tab_deformation(critical, 2).deformation ≈ 1 - 3exp(-2)
    @test tab_deformation(critical, 2).deformation_rate ≈ 2exp(-2)
    for viscosity in (prevfloat(0.4), nextfloat(0.4))
        near_critical = critical_drop(; liquid_viscosity=viscosity)
        @test tab_deformation(near_critical, 2).deformation ≈ 1 - 3exp(-2)
    end
    for viscosity in (0.39999, prevfloat(0.4))
        underdamped = critical_drop(; liquid_viscosity=viscosity)
        ζ = underdamped.damping_ratio
        @test ζ < 1
        @test tab_breakup_time(underdamped) ≈ (π - acos(ζ)) /
            sqrt((1 - ζ) * (1 + ζ)) rtol=1e-12
    end
    late_crossing = critical_drop(; gas_density=nextfloat(1.5))
    late_onset = tab_breakup_time(late_crossing)
    @test late_onset > 35
    @test tab_deformation(late_crossing, late_onset).deformation ≈ 1
    @test tab_deformation(late_crossing, late_onset).deformation_rate > 0

    @test_throws ArgumentError TABDroplet(diameter=0, liquid_density=1, gas_density=1,
        surface_tension=1, liquid_viscosity=0, slip_speed=1)
    @test_throws ArgumentError water_drop(1, -0.1)
    @test_throws ArgumentError water_drop(Inf, 0.001)
    @test_throws ArgumentError tab_deformation(water, -1.0)
    @test_throws ArgumentError tab_deformation(water, NaN)
end

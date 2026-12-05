@testset "Lambertian wafer evaporation" begin
    radius = 0.08
    gap = 0.08
    emitted = 5.0e-6
    sticking = 0.72
    volume = 1.10e-5
    duration = 50.0
    geometry = (; gap, wafer_radius=radius, emission_rate=emitted,
        sticking, molar_volume=volume, duration)
    film = lambertian_wafer_deposition([0.0, radius / 2, radius]; geometry...)

    # Cosine-law emission inside the 45° cone is half the forward total.
    @test film.intercepted_rate ≈ 2.5e-6
    @test film.deposited_rate ≈ 1.8e-6
    @test film.unretained_rate ≈ 7.0e-7
    @test film.off_wafer_rate ≈ 2.5e-6
    @test film.deposited_rate + film.unretained_rate + film.off_wafer_rate ≈ emitted
    @test film.incident_flux[3] / film.incident_flux[1] ≈ 0.25
    @test film.deposition_flux ≈ sticking .* film.incident_flux
    @test film.growth_rate ≈ volume .* film.deposition_flux
    @test film.thickness[1] ≈ 9.847712103811025e-8 rtol=2e-14
    @test film.thickness[3] ≈ 2.461928025952757e-8 rtol=2e-14
    @test all(<(0), diff(film.thickness))

    # Midpoints uniformly spaced in r² represent annuli of equal area.
    annuli = 2048
    radii = radius .* sqrt.(((1:annuli) .- 0.5) ./ annuli)
    radial = lambertian_wafer_deposition(radii; geometry...)
    integrated_volume = (π * radius^2 / annuli) * sum(radial.thickness)
    @test integrated_volume ≈ 9.9e-10 rtol=1e-7
    @test radial.deposited_rate == film.deposited_rate

    no_sticking = lambertian_wafer_deposition([radius]; merge(geometry, (; sticking=0))...)
    @test no_sticking.incident_flux == film.incident_flux[3:3]
    @test only(no_sticking.thickness) == 0
    @test no_sticking.deposited_rate == 0
    @test no_sticking.unretained_rate == film.intercepted_rate
    full_sticking = lambertian_wafer_deposition([0.0]; merge(geometry, (; sticking=1))...)
    @test full_sticking.deposited_rate == film.intercepted_rate
    @test full_sticking.unretained_rate == 0
    zero_emission = lambertian_wafer_deposition([0.0]; merge(geometry, (; emission_rate=0))...)
    @test only(zero_emission.incident_flux) == 0
    @test zero_emission.off_wafer_rate == 0
    zero_duration = lambertian_wafer_deposition([0.0]; merge(geometry, (; duration=0))...)
    @test only(zero_duration.thickness) == 0
    @test only(zero_duration.growth_rate) == film.growth_rate[1]
    @test zero_duration.deposited_rate == film.deposited_rate
    ledger = lambertian_wafer_deposition(Float64[]; geometry...)
    @test isempty(ledger.incident_flux)
    @test ledger.deposited_rate == film.deposited_rate

    for invalid in ((; gap=0), (; wafer_radius=NaN), (; emission_rate=-1),
            (; sticking=1.01), (; molar_volume=Inf), (; duration=-1))
        @test_throws ArgumentError lambertian_wafer_deposition([0.0]; merge(geometry, invalid)...)
    end
    for invalid_radius in (-0.01, 1.01radius, NaN)
        @test_throws ArgumentError lambertian_wafer_deposition([invalid_radius]; geometry...)
    end
end

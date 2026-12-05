"""
    solve_surface_film(surface::IdealSurface, species; carrier, mass_transfer_coefficient,
                       coverages=surface.coverages, rtol=1e-10)

Couple one dilute gas species to native surface rates at fixed coverages using a
supplied film transfer coefficient in m/s. `surface.mole_fractions` specifies the
bulk gas. The named carrier replaces the tracked species mole for mole at the
wall and must have zero net stoichiometry. Temperature, pressure, and other gas
mole fractions are prescribed. The film equation applies to the tracked species. Gas and solid chemistry use the
same conventions as [`surface_rates`](@ref).

The signed film flux is positive from bulk gas to wall. It balances the negative
of the tracked species' net surface production. The search runs from the bulk
composition toward depletion or enrichment, as indicated by the rate at bulk
conditions. An unavailable bracket throws `DomainError`. At zero transfer the
wall rate must vanish. When the bulk composition already balances the wall, it
is returned directly. A balance is accepted at relative residual `rtol` using the
larger of the absolute film flux and the gross surface rate as scale.

Returns the wall mole fractions in mechanism gas order, the tracked species
concentrations in mol/m³, fluxes and balance residual in mol/(m² s), and signed
bulk growth rates in m/s in mechanism bulk order. Negative growth represents
etching into the persistent bulk phase. Wall coverages and hydrodynamic transfer
coefficients are supplied independently of this scalar balance.
"""
function solve_surface_film(surface::IdealSurface, species::Union{AbstractString,Symbol};
        carrier::Union{AbstractString,Symbol}, mass_transfer_coefficient::Real,
        coverages=surface.coverages, rtol::Real=1e-10)
    transfer_coefficient = Float64(mass_transfer_coefficient)
    isfinite(transfer_coefficient) && transfer_coefficient >= 0 ||
        throw(ArgumentError("mass_transfer_coefficient must be finite and nonnegative"))
    isfinite(rtol) && 0 < rtol < 1 || throw(ArgumentError("rtol must lie between zero and one"))

    mechanism = surface.mechanism
    ns, ng = mechanism.n_surface, mechanism.n_gas
    gas_names = @view mechanism.species_names[ns+1:ns+ng]
    target = findfirst(==(String(species)), gas_names)
    inert = findfirst(==(String(carrier)), gas_names)
    isnothing(target) && throw(ArgumentError("unknown gas species $species"))
    isnothing(inert) && throw(ArgumentError("unknown carrier gas species $carrier"))
    target != inert || throw(ArgumentError("tracked gas and carrier must be distinct"))
    all(iszero, @view(mechanism.stoichiometry[ns+inert, :])) ||
        throw(ArgumentError("carrier $carrier must have zero net stoichiometry in every reaction"))

    wall = copy(surface.mole_fractions)
    length(wall) == ng || throw(DimensionMismatch("bulk surface gas composition"))
    all(isfinite, wall) && all(>=(0), wall) && abs(sum(wall) - 1) <= 8eps(Float64) ||
        throw(ArgumentError("bulk surface gas mole fractions must be nonnegative and sum to one"))
    theta = _surface_composition(mechanism.species_names[1:ns], coverages)
    bulk_target, bulk_carrier = wall[target], wall[inert]
    bulk_carrier > 0 || throw(ArgumentError("carrier $carrier must be present in the bulk gas"))
    concentration = surface.pressure / (R * surface.gas_temperature)
    film_scale = transfer_coefficient * concentration
    isfinite(concentration) && concentration > 0 && isfinite(film_scale) ||
        throw(DomainError(film_scale, "gas concentration and film flux scale must be finite"))
    workspace = SurfaceWorkspace(mechanism)
    target_stoichiometry = @view mechanism.stoichiometry[ns+target, :]

    # Solve in the concentration drop so high-transfer cases retain the flux
    # even when subtraction of two rounded wall and bulk compositions would lose it.
    function evaluate(drop)
        wall[target] = bulk_target - drop
        wall[inert] = bulk_carrier + drop
        surface_rates!(workspace, mechanism, surface.temperature, surface.pressure,
            wall, theta; gas_temperature=surface.gas_temperature)
        film = film_scale * drop
        production = workspace.production_rates[ns+target]
        gross = sum((abs(nu) * (abs(forward) + abs(reverse)) for (nu, forward, reverse) in
            zip(target_stoichiometry, workspace.forward_rates, workspace.reverse_rates)); init=0.0)
        residual = film + production
        all(isfinite, workspace.production_rates) && isfinite(residual) && isfinite(gross) ||
            throw(DomainError(wall[target], "nonfinite surface-film balance for $species"))
        scale = max(abs(film), abs(production), gross)
        relative = iszero(scale) ? 0.0 : abs(residual) / scale
        return (film=film, production=production, residual=residual, relative=relative)
    end

    result = evaluate(0.0)
    iterations = 0
    if result.relative > rtol
        bulk_residual = result.residual
        near = 0.0
        far = bulk_residual < 0 ? bulk_target : -bulk_carrier
        result = evaluate(far)
        if result.relative > rtol
            signbit(result.residual) != signbit(bulk_residual) ||
                throw(DomainError((bulk_residual, result.residual),
                    "surface-film balance for $species is not bracketed toward the feasible wall composition (kmol/(m² s))"))
            estimate = -bulk_residual / film_scale
            drop = 0 < abs(estimate) < abs(far) ? estimate : far / 2
            for iteration in 1:256
                iterations = iteration
                result = evaluate(drop)
                result.relative <= rtol && break
                if signbit(result.residual) == signbit(bulk_residual)
                    near = drop
                else
                    far = drop
                end
                midpoint = near + (far - near) / 2
                (midpoint == near || midpoint == far) && break
                drop = midpoint
            end
            result.relative <= rtol ||
                error("surface-film balance for $species did not converge within rtol; relative residual $(result.relative)")
        end
    end

    bulk_rates = workspace.production_rates[ns+ng+1:end]
    growth = bulk_rates .* mechanism.bulk_molar_volumes
    return (wall_mole_fractions=wall,
        bulk_concentration_mol_m3=1000 * concentration * bulk_target,
        wall_concentration_mol_m3=1000 * concentration * wall[target],
        film_flux_mol_m2_s=1000 * result.film,
        gas_production_mol_m2_s=1000 * result.production,
        balance_residual_mol_m2_s=1000 * result.residual,
        balance_relative_residual=result.relative,
        bulk_species=mechanism.species_names[ns+ng+1:end],
        bulk_rates_mol_m2_s=1000 .* bulk_rates,
        bulk_growth_rates_m_s=growth, iterations=iterations)
end

export solve_surface_film

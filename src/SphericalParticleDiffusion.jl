"""
    SphericalParticleDiffusion(; radius, diffusivity, shells)

Constant-diffusivity Fickian transport in one spherical particle. Radius is in
metres, diffusivity is in m²/s, and the state holds volume-average concentrations
in mol/m³ in concentric shells ordered from the centre to the surface. The
published `shell_radii` are the shell midpoint radii in metres.
"""
struct SphericalParticleDiffusion
    radius::Float64
    diffusivity::Float64
    shell_radii::Vector{Float64}
    volume_fractions::Vector{Float64}
    operator::Tridiagonal{Float64,Vector{Float64}}
end

function SphericalParticleDiffusion(; radius, diffusivity, shells::Integer)
    r, D = Float64(radius), Float64(diffusivity)
    all(value -> isfinite(value) && value > 0, (r, D)) ||
        throw(ArgumentError("positive finite radius and diffusivity required"))
    shells >= 1 || throw(ArgumentError("at least one radial shell required"))

    edges = range(0.0, 1.0; length=shells+1)
    # Each weight is the shell volume divided by the full sphere volume.
    volume_fractions = diff(edges .^ 3)
    shell_radii = (r/shells) .* collect(0.5:1:(shells-0.5))
    diffusion_scale = (D/r)/r
    isfinite(diffusion_scale) && diffusion_scale > 0 ||
        throw(ArgumentError("particle diffusion scale must be positive and finite"))
    transfer = (3*diffusion_scale*shells) .* edges[2:end-1] .^ 2
    lower = transfer ./ volume_fractions[2:end]
    upper = transfer ./ volume_fractions[1:end-1]
    diagonal = -vcat(upper, 0.0)-vcat(0.0, lower)
    all(isfinite, diagonal) || throw(ArgumentError("particle diffusion operator is nonfinite"))
    return SphericalParticleDiffusion(r, D, shell_radii, volume_fractions,
        Tridiagonal(lower, diagonal, upper))
end

"""
    particle_diffusion_problem(particle, tspan; initial_concentration, surface_flux=0.0)

Build a conservative shell balance for an interval with constant outward
surface flux in mol/m²/s. Positive flux removes material and negative flux
adds it. The centre is symmetric. Supply either a uniform initial concentration
or one volume-average concentration per shell. For a current interruption,
end the first interval at the switch and use its final state to initialise
the next interval with zero flux.
"""
function particle_diffusion_problem(particle::SphericalParticleDiffusion, tspan;
                                    initial_concentration, surface_flux=0.0)
    length(tspan) == 2 && all(isfinite, tspan) && tspan[1] < tspan[2] ||
        throw(ArgumentError("finite increasing integration interval required"))
    n = length(particle.shell_radii)
    u0 = initial_concentration isa Real ? fill(Float64(initial_concentration), n) :
        collect(Float64, initial_concentration)
    length(u0) == n || throw(DimensionMismatch("particle concentration state"))
    all(value -> isfinite(value) && value >= 0, u0) ||
        throw(ArgumentError("finite nonnegative initial concentrations required"))
    boundary_source = -3*Float64(surface_flux)/particle.radius/particle.volume_fractions[end]
    isfinite(boundary_source) || throw(ArgumentError("finite particle surface source required"))

    function rhs!(du, u, p, t)
        length(du) == length(u) == n || throw(DimensionMismatch("particle concentration state"))
        fill!(du, 0)
        # Evaluate each face's concentration jump before applying its two
        # volume scalings, so a uniform profile has exactly zero internal flux.
        lower, upper = particle.operator.dl, particle.operator.du
        for k in eachindex(upper)
            jump = u[k+1]-u[k]
            du[k] += upper[k]*jump
            du[k+1] -= lower[k]*jump
        end
        du[end] += boundary_source
        return nothing
    end
    function jacobian!(J, u, p, t)
        J .= particle.operator
        return nothing
    end
    time_gradient!(du, u, p, t) = (fill!(du, 0); nothing)
    isoutofdomain(u, p, t) = any(value -> !isfinite(value) || value < 0, u)
    return (f=rhs!, jac=jacobian!, tgrad=time_gradient!, u0,
        tspan=(float(tspan[1]), float(tspan[2])), p=nothing, isoutofdomain)
end

"""
    solve_particle_diffusion(particle, tspan; integrator, initial_concentration, surface_flux=0.0, kwargs...)

Pass the conservative particle problem to a caller-provided time integrator.
"""
function solve_particle_diffusion(particle::SphericalParticleDiffusion, tspan; integrator,
                                  initial_concentration, surface_flux=0.0, kwargs...)
    problem = particle_diffusion_problem(particle, tspan; initial_concentration, surface_flux)
    return integrator(problem; kwargs...)
end

"""
    particle_diffusion_properties(particle, u; surface_flux=0.0)

Return the volume-average concentration and the surface concentration in
mol/m³. The surface value reconstructs the outer shell's concentration to the
wall using the imposed flux. Supply the flux for the corresponding interval.
Strong extraction can give a negative wall estimate even while shell averages
are positive. The imposed-flux model does not limit extraction at depletion.
"""
function particle_diffusion_properties(particle::SphericalParticleDiffusion, u; surface_flux=0.0)
    n = length(particle.shell_radii)
    length(u) == n || throw(DimensionMismatch("particle concentration state"))
    isfinite(surface_flux) || throw(ArgumentError("finite particle surface flux required"))
    distance = particle.radius/(2n)
    return (average_concentration=dot(particle.volume_fractions, u),
        surface_concentration=u[end]-(surface_flux/particle.diffusivity)*distance)
end

export SphericalParticleDiffusion, particle_diffusion_problem, solve_particle_diffusion
export particle_diffusion_properties

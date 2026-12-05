using SciMLBase
using OrdinaryDiffEqBDF

function native_network_bdf(problem; callback=nothing, kwargs...)
    if hasproperty(problem, :wall_clearance)
        wall_contact = ContinuousCallback(problem.wall_clearance, nothing, terminate!)
        callback = CallbackSet(wall_contact, callback)
    end
    f = ODEFunction(problem.f; jac=problem.jac, tgrad=problem.tgrad)
    ode = ODEProblem(f, problem.u0, problem.tspan, problem.p)
    result = solve(ode, QNDF(); isoutofdomain=problem.isoutofdomain, callback, kwargs...)
    SciMLBase.successful_retcode(result) || error("network integration failed: $(result.retcode)")
    return result
end

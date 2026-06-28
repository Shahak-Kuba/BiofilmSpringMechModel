# Thin solve wrapper. Defaults to Tsit5; pass a stiff solver and tolerances via
# kwargs when contact penalties make the system stiff (M2+).

"""
    simulate(positions, tspan, params; solver=Tsit5(), kwargs...) -> ODESolution

Build and solve the overdamped spring-chain problem. Extra keyword arguments
(`saveat`, `reltol`, `abstol`, ...) are forwarded to `solve`.
"""
function simulate(positions, tspan, params::ModelParams; solver = Tsit5(), kwargs...)
    prob = build_problem(positions, tspan, params)
    return solve(prob, solver; kwargs...)
end

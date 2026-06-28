# M1 example: relaxation of a spring chain with no substrate.
#
# Run from the project root with:
#   julia --project=. examples/01_relaxation.jl
#
# A chain pinned at both ends, started in a stretched/wavy configuration, relaxes
# toward the straight, evenly spaced equilibrium. We print the chain length,
# spring energy, and force residual over time — energy and residual should
# decrease monotonically toward equilibrium.

using BiofilmSpringModel
using StaticArrays
using Printf

# --- initial chain: 9 nodes from (0,0) to (8,0), perturbed in y ---
N = 8                                   # springs
L = 8.0
xs = range(0, L; length = N + 1)
positions = [SA[xs[i], (i == 1 || i == N + 1) ? 0.0 : 0.8 * sin(2π * (i - 1) / N)]
             for i in 1:N+1]

params = ModelParams(
    law       = Hookean(1.0),           # stiffness k
    a_springs = fill(0.7, N),           # rest length per spring (< spacing -> tension)
    η         = 1.0,                    # drag
    left      = FIXED,
    right     = FIXED,
)

tspan = (0.0, 40.0)
sol = simulate(positions, tspan, params; saveat = 5.0, reltol = 1e-9, abstol = 1e-9)

@printf("%6s  %12s  %12s  %12s\n", "t", "length", "energy", "max|dr/dt|")
for (t, u) in zip(sol.t, sol.u)
    @printf("%6.1f  %12.6f  %12.6e  %12.6e\n",
            t, chain_length(u), spring_energy(u, params), force_residual(u, params))
end

uf = sol.u[end]
println("\nFinal node positions (x, y):")
for p in node_positions(uf)
    @printf("  (% .4f, % .4f)\n", p[1], p[2])
end
println("\nExpected equilibrium: evenly spaced on y=0, Δx = L/N = ", L / N)

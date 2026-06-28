# M2 example: a free spring chain adhering to a flat substrate.
#
#   julia +1.10 --project=. examples/02_adhesion_flat.jl
#
# The chain starts suspended within adhesion range above a flat substrate. The
# adhesion force pulls it down; the contact constraint (normal reaction) stops it
# passing through. We print the minimum signed distance (non-penetration check),
# the spring energy, and the force residual over time.

using BiofilmSpringModel
using StaticArrays
using Printf

substrate = FlatSubstrate(0.0)

N = 10
xs = range(0, 10; length = N + 1)
positions = [SA[x, 0.5] for x in xs]      # flat, 0.5 above the substrate

params = ModelParams(
    law       = Hookean(2.0),
    a_springs = fill(1.0, N),
    η         = 1.0,
    left      = FREE,
    right     = FREE,
    substrate = substrate,
    β         = 3.0,                       # adhesion strength
    dmax      = 1.0,                       # adhesion range
)

sol = simulate(positions, (0.0, 30.0), params; saveat = 3.0,
               reltol = 1e-8, abstol = 1e-8)

@printf("%6s  %14s  %12s  %12s\n", "t", "min φ (gap)", "energy", "max|dr/dt|")
for (t, u) in zip(sol.t, sol.u)
    @printf("%6.1f  %14.6e  %12.6e  %12.6e\n",
            t, min_signed_distance(u, substrate),
            spring_energy(u, params), force_residual(u, params))
end

println("\nFinal node heights y_i (substrate at y=0):")
for p in node_positions(sol.u[end])
    @printf("  % .5f\n", p[2])
end

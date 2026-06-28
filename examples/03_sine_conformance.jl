# M3 example: a soft chain conforming to a sinusoidal substrate by adhesion.
#
#   julia +1.10 --project=. examples/03_sine_conformance.jl
#
# The chain starts flat, suspended above a sine substrate within adhesion range.
# Adhesion pulls each node down; the chain conforms to the curve and settles
# exactly on the surface (the contact constraint prevents penetration). We print
# the conformance error and the non-penetration margin over time.

using BiofilmSpringModel
using StaticArrays
using Printf

substrate = SineSubstrate(0.3, 1.0, 0.0, 0.0)   # y = 0.3 sin(x)

N = 16
xs = range(0, 8; length = N + 1)
positions = [SA[x, 1.0] for x in xs]            # flat, above the troughs/crests

params = ModelParams(
    law       = Hookean(0.3),                   # soft springs so adhesion can win
    a_springs = fill(0.5, N),
    η         = 1.0,
    substrate = substrate,
    β         = 5.0,
    dmax      = 1.5,
)

sol = simulate(positions, (0.0, 120.0), params; saveat = 20.0,
               reltol = 1e-7, abstol = 1e-7)

@printf("%6s  %14s  %16s  %12s\n", "t", "min φ (margin)", "max|φ| (conform)", "max|dr/dt|")
for (t, u) in zip(sol.t, sol.u)
    nodes = node_positions(u)
    maxphi = maximum(abs(signed_distance(substrate, r)[1]) for r in nodes)
    @printf("%6.1f  %14.6e  %16.6e  %12.6e\n",
            t, min_signed_distance(u, substrate), maxphi, force_residual(u, params))
end

println("\nFinal nodes vs. substrate height:")
@printf("%10s %10s %10s\n", "x", "y_node", "y_subs")
for r in node_positions(sol.u[end])
    ys = substrate.y0 + substrate.A * sin(substrate.k * r[1] + substrate.phase)
    @printf("%10.4f %10.4f %10.4f\n", r[1], r[2], ys)
end

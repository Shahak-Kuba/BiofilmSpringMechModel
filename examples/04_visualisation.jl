# M3+ visualisation: plots and GIFs of a mechanically relaxing chain, for
# fixed (static) and free boundary conditions. All text and tick labels are
# rendered with the LaTeX engine (see ext/BiofilmSpringModelMakieExt.jl).
#
#   julia +1.10 --project=. examples/04_visualisation.jl
#
# Outputs are written to docs/figures/.

using BiofilmSpringModel
using CairoMakie          # triggers the plotting extension
using StaticArrays

outdir = normpath(joinpath(@__DIR__, "..", "docs", "figures"))
mkpath(outdir)

substrate = SineSubstrate(0.3, 1.0, π/2, 0.0)
# A chain bulged upward, ends on the x-axis. Same initial shape for both cases;
# only the boundary condition differs.
N  = 30
positions = conforming_initial_condition(substrate, N; gap = 0.5, arclength=10)#xspan = (0.0, 6.0))
#xs = range(0, 6; length = N + 1)
#positions = [SA[xs[i], 0.7 * sin(π * (i - 1) / N)] for i in 1:N+1]

# Springs in tension (rest length < spacing) so the relaxed state is well defined.
common = (law = Hookean(1.0), a_springs = fill(0.1, N), η = 1.0, substrate = substrate, β = 0.1, dmax = 0.5)

cases = [
    ("fixed", "Fixed boundaries", ModelParams(; common..., left = FIXED, right = FIXED)),
    ("free",  "Free boundaries",  ModelParams(; common..., left = FREE,  right = FREE)),
]

for (name, title, params) in cases
    println("• $title …")
    sol = simulate(positions, (0.0, 50.0), params;
                   saveat = 0.1, reltol = 1e-8, abstol = 1e-8)

    save(joinpath(outdir, "$(name)_snapshot.png"),
         plot_chain(sol.u[end], params; title = "$title (relaxed)"))
    save(joinpath(outdir, "$(name)_evolution.png"),
         plot_evolution(sol, params; nframes = 9, title = title))
    save(joinpath(outdir, "$(name)_diagnostics.png"),
         plot_diagnostics(sol, params; title = title))
    animate_evolution(sol, params, joinpath(outdir, "$(name)_relaxation.gif");
                      fps = 25, nframes = 160, title = title)
end

println("\nWrote plots and GIFs to $outdir")
foreach(f -> println("  ", f), sort(readdir(outdir)))

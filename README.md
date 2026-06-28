# BiofilmMechSpringModel

Simulation software for investigating biofilm mechanics with a 2D chain-of-springs
model in the overdamped regime, built in Julia using
[`DifferentialEquations.jl`](https://docs.sciml.ai/DiffEqDocs/stable/).

The biofilm interface is a chain of nodes $\mathbf r_i=(x_i,y_i)$ joined by
Hookean springs, interacting with a user-defined substrate through a normal
reaction force and a finite-range adhesion force. Boundaries can be fixed or
free (left and/or right).

## Usage

```bash
julia +1.10 --project=. -e 'using Pkg; Pkg.instantiate()'   # first time
julia +1.10 --project=. test/runtests.jl                     # run tests
julia +1.10 --project=. examples/01_relaxation.jl            # run example
```

```julia
using BiofilmSpringModel, StaticArrays
params = ModelParams(law = Hookean(1.0), a_springs = fill(0.7, 8),
                     η = 1.0, left = FIXED, right = FIXED)
positions = [SA[x, 0.0] for x in range(0, 8; length = 9)]
sol = simulate(positions, (0.0, 40.0), params)
```

### Initial conditions

Generate a starting chain above a substrate — either **flat** or **conforming**
(following the substrate's shape, just above it). Nodes are distributed by total
`arclength` (preferred; equal segment lengths) or across an `xspan`; both
generators guarantee no node starts below the substrate.

```julia
substrate = SineSubstrate(0.4, 1.2, 0.0, 0.0)
flat = flat_initial_condition(substrate, 14; arclength = 7.0, clearance = 0.6)
conf = conforming_initial_condition(substrate, 30; arclength = 7.0, gap = 0.15)
a = segment_lengths(conf)        # per-spring rest lengths for a stress-free start
```

## Visualisation

Plotting lives in [`src/plotting.jl`](src/plotting.jl) (CairoMakie is a direct
dependency, so the plotting functions are available as soon as you
`using BiofilmSpringModel`). All text and tick labels are rendered with the LaTeX
engine.

```julia
using BiofilmSpringModel, CairoMakie, StaticArrays
params = ModelParams(law = Hookean(1.0), a_springs = fill(0.4, 12),
                     left = FIXED, right = FIXED)
positions = [SA[x, 0.7sin(π*x/6)] for x in range(0, 6; length = 13)]
sol = simulate(positions, (0.0, 8.0), params; saveat = 0.05)

plot_chain(sol.u[end], params; title = "relaxed")   # single snapshot
plot_evolution(sol, params; nframes = 9)             # time-coloured overlay
plot_diagnostics(sol, params)                        # energy / length / residual
animate_evolution(sol, params, "relax.gif"; fps = 25)  # GIF


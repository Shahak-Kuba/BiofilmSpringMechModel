using BiofilmSpringModel
using CairoMakie

# defining substrate
substrate = HalfCircleDipSubstrate(3; center = (4.0, 0.0))
# spring mechanics related parameters
N  = 21;
k = 0.3;
a = fill(0.3, N);            # rest length < node spacing => springs in TENSION (pull taut)
η = 1.0;
# adhesion forces parameters (linearly increasing law: A(d) = βmin + β·d for d ≤ dmax, else 0)
β = 0.1;                    # adhesion gradient (rate of increase with distance)
dmax = 4.0;                 # adhesion range (magnitude is zero beyond this)
βmin = 0.01;                 # adhesion offset at contact (d = 0)
adhesion = LinearIncreasingAdhesion(β, dmax; βmin = βmin)
# boundary conditions
lBC = FREE;
rBC = FREE;
# generating initial positions of the chain
# Seed the LIFTED state: start flat, just above the dip mouth (not draped inside it).
IC = flat_initial_condition(substrate, N; height = 0.01, xspan = (0.0, 8.0))
#IC = conforming_initial_condition(substrate, N; gap = 0.3, xspan = (0.0, 8.0))  # this seeds the DRAPED state instead
# model simulation parameters
params = ModelParams(; law = Hookean(k), a_springs = a, η = η, substrate = substrate,
                 left = lBC, right = rBC, adhesion = adhesion)

tspan = (0.0, 300.0) # time span for the simulation

# simulating model
# NB: the dip has a sharp rim, so use a moderate tolerance (~1e-6); tighter values
# can stall the adaptive solver at the corner.
sol = simulate(IC, tspan, params; saveat = 0.1, reltol = 1e-6, abstol = 1e-6);

# Plotting
outdir = normpath(joinpath(@__DIR__, "..", "output", "figures"));
mkpath(outdir);
name = "lifted_bridge_on_dip";
title = "";

animate_evolution(sol, params, joinpath(outdir, "$(name)_relaxation.gif");
                      fps = 25, nframes = 300, title = title)

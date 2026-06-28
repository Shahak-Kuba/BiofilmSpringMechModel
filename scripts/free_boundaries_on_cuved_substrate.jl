using BiofilmSpringModel
using CairoMakie          

# defining substrate
substrate = HalfCircleDipSubstrate(10; center = (0.0, 0.0)) #SineSubstrate(0.3, 1.0, π/2, 0.0)
# spring mechanics related parameters
N  = 41;
k = 0.02;
a = fill(1.5, N); 
η = 1.0; 
# adhesion forces parameters (linearly increasing law: A(d) = βmin + β·d for d ≤ dmax, else 0)
β = 0.003;                    # adhesion gradient (rate of increase with distance)
dmax = 10.0;                 # adhesion range (magnitude is zero beyond this)
βmin = 0.0001;                 # adhesion offset at contact (d = 0)
#adhesion = LinearIncreasingAdhesion(β, dmax; βmin = βmin)
adhesion = LinearAdhesion(β, dmax) # alternative adhesion law (default)
# boundary conditions
lBC = FREE;
rBC = FREE;
# generating initial positions of the chain
IC = conforming_initial_condition(substrate, N; gap = 0.01, xspan = (-7.0, 7.0))
#IC = flat_initial_condition(substrate, N; height = 0.2, xspan = (1.0, 7.0))

bending = WormLikeBending(0.02)#BarrierBending(0.01) 
# model simulation parameters
params =ModelParams(; law = Hookean(k), a_springs = a, η = η, substrate = substrate,
                 left = lBC, right = rBC, adhesion = adhesion, bounds = XBounds(-50,50), bending = bending)#XBounds(-15.0, 15.0), bending = bending)

tspan = (0.0, 100000.0) # time span for the simulation

# simulating model
sol = simulate(IC, tspan, params; saveat = 0.1, reltol = 1e-6, abstol = 1e-6);

# Plotting
outdir = normpath(joinpath(@__DIR__, "..", "output", "figures"));
mkpath(outdir);
name = "WormLikeBending";
title = "";

animate_evolution(sol, params, joinpath(outdir, "$(name)_relaxation_hookean.gif");
                      fps = 25, nframes = 500, title = title)

save(joinpath(outdir, "$(name)_snapshot_hookean_k_$(k)_a_$(a[1])_beta_$(β).pdf"),
         plot_chain_stack(sol, params, [1, 100001, 250001]; title = "Biofilm relaxation", layout = :horizontal, xLim = 15.0))



"""
    BiofilmSpringModel

A 2D chain-of-springs model for biofilm mechanics in the overdamped regime.

Milestone M1: Hookean springs with free/fixed boundary conditions, no substrate
and no proliferation yet (those are stubbed via `NoSubstrate` / `NoProliferation`
and arrive in M2/M5). See `docs/BUILD_PLAN.md`.

The integrated state is a flat, interleaved `Vector{Float64}`
`[x0, y0, x1, y1, ...]` so that it can later be grown in place with `resize!`
when proliferation is added; `reinterpret(SVector{2,Float64}, u)` recovers clean
2D vector math in the RHS.
"""
module BiofilmSpringModel

using LinearAlgebra
using StaticArrays
using Random
using OrdinaryDiffEq
using CairoMakie
using LaTeXStrings

include("forces.jl")
include("adhesion.jl")
include("substrate.jl")
include("bounds.jl")
include("stiffness.jl")
include("bending.jl")
include("parameters.jl")
include("rhs.jl")
include("problem.jl")
include("simulate.jl")
include("diagnostics.jl")
include("initial_conditions.jl")
include("plotting.jl")

export ForceLaw, Hookean, Nonlinear
export StiffnessProfile, UniformStiffness, LinearStiffnessProfile
export AdhesionLaw, LinearAdhesion, LinearIncreasingAdhesion, ConstantAdhesion,
       ExponentialAdhesion, NoAdhesion
export Substrate, NoSubstrate, FlatSubstrate, SineSubstrate, FunctionSubstrate,
       PolylineSubstrate, HalfCircleDipSubstrate, signed_distance
export EndBC, FIXED, FREE
export PositionBounds, NoBounds, XBounds
export BendingLaw, NoBending, WormLikeBending, BarrierBending
export ProliferationModel, NoProliferation
export ModelParams
export build_problem, simulate, node_positions
export spring_energy, center_of_mass, chain_length, force_residual
export min_signed_distance, substrate_height
export flat_initial_condition, conforming_initial_condition, segment_lengths
export plot_chain, plot_chain_stack, plot_evolution, animate_evolution, plot_diagnostics

end # module

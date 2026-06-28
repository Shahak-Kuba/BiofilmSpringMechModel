# Model parameters and the boundary-condition / proliferation enums & types.

"""Boundary condition for a chain end."""
@enum EndBC FIXED FREE

# Proliferation models are pluggable; M1 ships only the disabled case.
abstract type ProliferationModel end

"""Disable proliferation (fixed-size chain)."""
struct NoProliferation <: ProliferationModel end

"""
    ModelParams(; law, a_springs, η=1.0, left=FREE, right=FREE,
                  substrate=NoSubstrate(), prolif=NoProliferation(),
                  adhesion=nothing, β=0.0, dmax=1.0)

Parameters for the overdamped spring chain.

- `law`        : restoring-force law `f(ℓ, a)` (e.g. `Hookean(k)`).
- `a_springs`  : rest length **per spring** (length `N` for `N+1` nodes). Stored
                 per-spring so divisions can append entries later.
- `η`          : drag coefficient (velocity = force / η).
- `left,right` : `FIXED` (pinned, zero velocity) or `FREE` (no spring on that
                 side for the end node).
- `substrate`  : substrate interaction (`NoSubstrate()` for spring-only).
- `prolif`     : proliferation model (`NoProliferation()` to disable).
- `adhesion`   : adhesion magnitude law `A(d)` (an `AdhesionLaw`, e.g.
                 `LinearAdhesion(β, dmax)`), swappable like `law`. If omitted, a
                 `LinearAdhesion(β, dmax)` is built from the `β` / `dmax`
                 convenience keywords.
- `bounds`     : optional hard limits on node positions. `NoBounds()` (default,
                 off) or `XBounds(xmin, xmax)` to confine every node to
                 `xmin ≤ x ≤ xmax`.
- `stiffness`  : spring-stiffness profile along the chain. `UniformStiffness()`
                 (default, off — stiffness comes from `law`) or
                 `LinearStiffnessProfile(kmax, kmin, smax)` to vary the stiffness
                 with arclength distance from the chain's middle.
- `bending`    : optional bending stiffness at interior nodes, penalising the
                 turning angle so the chain resists folding/overlap. `NoBending()`
                 (default, off), `WormLikeBending(κ)` (soft), or `BarrierBending(κ)`
                 (diverges at the fold, strictly forbidding overlap).

The substrate normal reaction is a **constraint** force, not a tunable penalty:
zero when a node is above the surface, and exactly the force needed to cancel the
inward normal component of the other forces while a node is in contact (so it
slides along the surface without penetrating). See `substrate_force`.
"""
struct ModelParams{L<:ForceLaw, S<:Substrate, P<:ProliferationModel, A<:AdhesionLaw,
                   B<:PositionBounds, SP<:StiffnessProfile, BL<:BendingLaw}
    law::L
    a_springs::Vector{Float64}
    η::Float64
    left::EndBC
    right::EndBC
    substrate::S
    prolif::P
    adhesion::A
    bounds::B
    stiffness::SP
    bending::BL
end

function ModelParams(; law::ForceLaw,
                       a_springs::AbstractVector{<:Real},
                       η::Real = 1.0,
                       left::EndBC = FREE,
                       right::EndBC = FREE,
                       substrate::Substrate = NoSubstrate(),
                       prolif::ProliferationModel = NoProliferation(),
                       adhesion::Union{AdhesionLaw,Nothing} = nothing,
                       β::Real = 0.0,
                       dmax::Real = 1.0,
                       bounds::PositionBounds = NoBounds(),
                       stiffness::StiffnessProfile = UniformStiffness(),
                       bending::BendingLaw = NoBending())
    η > 0 || throw(ArgumentError("drag coefficient η must be positive"))
    isempty(a_springs) && throw(ArgumentError("a_springs must have ≥ 1 entry"))
    adh = adhesion === nothing ? LinearAdhesion(β, dmax) : adhesion
    return ModelParams(law, collect(Float64, a_springs), Float64(η),
                       left, right, substrate, prolif, adh, bounds, stiffness, bending)
end

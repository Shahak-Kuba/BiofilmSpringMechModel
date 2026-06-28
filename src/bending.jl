# Optional bending stiffness at interior nodes. The axial spring forces only
# know each spring's own two endpoints, so nothing resists curvature and the
# chain can fold a node back through its neighbour at zero cost (overlap). A
# bending law penalises the turning angle θ_i at node i, where
#
#     e₁ = r_i − r_{i−1},   e₂ = r_{i+1} − r_i,   cos θ_i = ê₁ · ê₂
#
# so θ = 0 is straight and θ → π is folded back on itself (interior angle → 0).
# The bending force is the negative gradient of a bending energy U(cos θ); it is
# an internal elastic force (sums to zero over the triple) and is applied before
# the substrate reaction so contact correctly cancels its inward component.
#
# Toggle by the type passed to `ModelParams(; bending = ...)`: `NoBending()`
# (off, the default), `WormLikeBending(κ)`, or `BarrierBending(κ)`.

abstract type BendingLaw end

"""No bending stiffness (default; chain resists folding only via the springs)."""
struct NoBending <: BendingLaw end

"""
    WormLikeBending(κ)

Soft (worm-like-chain) bending with energy `U = κ (1 − cos θ)` at each interior
node. For small bends this is harmonic (`U ≈ κ θ²/2`) and strongly discourages
folding. Note that the restoring force *vanishes* exactly at the fold `θ = π`
(an unstable equilibrium), so a hard enough push can still flip a node through;
use [`BarrierBending`](@ref) if you need to strictly forbid overlap.
"""
struct WormLikeBending <: BendingLaw
    κ::Float64
    function WormLikeBending(κ)
        κ ≥ 0 || throw(ArgumentError("bending stiffness κ must be ≥ 0"))
        new(Float64(κ))
    end
end

"""
    BarrierBending(κ)

Stiff bending with a hard barrier against folding: energy
`U = κ tan²(θ/2) = κ (1 − cos θ)/(1 + cos θ)`. For small bends it is harmonic
(`U ≈ κ θ²/4`, i.e. half the modulus of `WormLikeBending` at equal `κ`), but as
`θ → π` it diverges, so the bending
force grows without bound and the turning angle **cannot reach the fold** — the
interior angle stays strictly positive and springs cannot overlap. The divergence
makes the RHS stiff near a fold; the adaptive integrator handles it by shrinking
the step, but very small `κ` together with a near-folded initial condition can
demand tight tolerances.
"""
struct BarrierBending <: BendingLaw
    κ::Float64
    function BarrierBending(κ)
        κ ≥ 0 || throw(ArgumentError("bending stiffness κ must be ≥ 0"))
        new(Float64(κ))
    end
end

# dU/d(cos θ) for each law. The force is −(dU/dc) ∂c/∂r, so this scalar carries
# the law-specific stiffness; the geometric ∂c/∂r is shared (see bending_forces).
@inline bending_dUdc(law::WormLikeBending, c::Real) = -law.κ
@inline bending_dUdc(law::BarrierBending, c::Real)  = -2.0 * law.κ / (1.0 + c)^2

"""
    bending_forces(law, p_prev, p, p_next) -> (F_prev, F_i, F_next)

Bending forces on the three nodes of an interior triple from the negative
gradient of the bending energy `U(cos θ)`. With `e₁ = p − p_prev`,
`e₂ = p_next − p`, `û = ê₁`, `v̂ = ê₂`, `c = û·v̂`,

    ∂c/∂p_prev = −(v̂ − c û)/|e₁|,   ∂c/∂p_next = (û − c v̂)/|e₂|

and the centre node gets `−(F_prev + F_next)` by translation invariance, so the
triple exerts no net force.
"""
@inline function bending_forces(law::BendingLaw, pm::SVector{2},
                                p::SVector{2}, pp::SVector{2})
    e1 = p - pm
    e2 = pp - p
    l1 = norm(e1)
    l2 = norm(e2)
    u  = e1 / l1
    v  = e2 / l2
    c  = dot(u, v)
    dUdc = bending_dUdc(law, c)
    dc_dpm = -(v - c * u) / l1
    dc_dpp =  (u - c * v) / l2
    Fm = -dUdc * dc_dpm
    Fp = -dUdc * dc_dpp
    Fi = -(Fm + Fp)
    return Fm, Fi, Fp
end

# Accumulate bending forces onto the nodal force vector (no-op when off). Applied
# over interior triples (2:n-1); the ends carry no bending term.
@inline apply_bending!(dnodes, nodes, ::NoBending) = nothing

function apply_bending!(dnodes, nodes, law::BendingLaw)
    n = length(nodes)
    @inbounds for i in 2:n-1
        Fm, Fi, Fp = bending_forces(law, nodes[i-1], nodes[i], nodes[i+1])
        dnodes[i-1] += Fm
        dnodes[i]   += Fi
        dnodes[i+1] += Fp
    end
    return nothing
end

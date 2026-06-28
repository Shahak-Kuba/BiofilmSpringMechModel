# Adhesion magnitude laws A(d): given the shortest distance d ≥ 0 from a node to
# the substrate, return the (non-negative) adhesion magnitude. The force itself
# points toward the substrate (applied in `substrate_force`). New laws only need
# to subtype `AdhesionLaw` and implement the call operator `(law)(d)`, exactly as
# `ForceLaw` does for the springs.

abstract type AdhesionLaw end

"""
    LinearAdhesion(β, dmax)

Adhesion magnitude `A(d) = max(β (1 - d/dmax), 0)`: strength `β` at contact,
decreasing linearly to zero at range `dmax`. This is the default adhesion law.
"""
struct LinearAdhesion <: AdhesionLaw
    β::Float64
    dmax::Float64
    function LinearAdhesion(β, dmax)
        β ≥ 0 || throw(ArgumentError("adhesion strength β must be ≥ 0"))
        dmax > 0 || throw(ArgumentError("adhesion range dmax must be positive"))
        new(Float64(β), Float64(dmax))
    end
end
@inline (law::LinearAdhesion)(d::Real) = max(law.β * (1.0 - d / law.dmax), 0.0)

"""
    LinearIncreasingAdhesion(β, dmax; βmin = 0.0)

Adhesion that increases linearly with distance from an offset `βmin` at contact,
`A(d) = βmin + β·d` for `0 ≤ d ≤ dmax`, and zero beyond `dmax`. The gradient is
`β`, so it is `βmin` at contact (`A(0) = βmin`) and strongest at the edge of range
(`A(dmax) = βmin + β·dmax`), then drops to zero. Note this leaves a discontinuity
at `dmax` (the magnitude jumps from `βmin + β·dmax` to `0`), which can make the
solver take small steps when a node crosses that range — keep tolerances moderate
(~`1e-6`) if this matters.
"""
struct LinearIncreasingAdhesion <: AdhesionLaw
    β::Float64
    dmax::Float64
    βmin::Float64
    function LinearIncreasingAdhesion(β, dmax; βmin = 0.0)
        β ≥ 0 || throw(ArgumentError("gradient β must be ≥ 0"))
        dmax > 0 || throw(ArgumentError("adhesion range dmax must be positive"))
        βmin ≥ 0 || throw(ArgumentError("offset βmin must be ≥ 0"))
        new(Float64(β), Float64(dmax), Float64(βmin))
    end
end
@inline (law::LinearIncreasingAdhesion)(d::Real) =
    d ≤ law.dmax ? law.βmin + law.β * d : 0.0

"""
    ConstantAdhesion(β, dmax)

Adhesion of constant magnitude `β` everywhere within range `dmax`, and zero
beyond it.
"""
struct ConstantAdhesion <: AdhesionLaw
    β::Float64
    dmax::Float64
    function ConstantAdhesion(β, dmax)
        β ≥ 0 || throw(ArgumentError("adhesion strength β must be ≥ 0"))
        dmax > 0 || throw(ArgumentError("adhesion range dmax must be positive"))
        new(Float64(β), Float64(dmax))
    end
end
@inline (law::ConstantAdhesion)(d::Real) = d ≤ law.dmax ? law.β : 0.0

"""
    ExponentialAdhesion(β, λ)

Adhesion that decays exponentially with distance, `A(d) = β exp(-d/λ)`, with
strength `β` at contact and decay length `λ`. (No hard cut-off.)
"""
struct ExponentialAdhesion <: AdhesionLaw
    β::Float64
    λ::Float64
    function ExponentialAdhesion(β, λ)
        β ≥ 0 || throw(ArgumentError("adhesion strength β must be ≥ 0"))
        λ > 0 || throw(ArgumentError("decay length λ must be positive"))
        new(Float64(β), Float64(λ))
    end
end
@inline (law::ExponentialAdhesion)(d::Real) = law.β * exp(-d / law.λ)

"""
    NoAdhesion()

No adhesion (`A(d) = 0`).
"""
struct NoAdhesion <: AdhesionLaw end
@inline (::NoAdhesion)(d::Real) = 0.0

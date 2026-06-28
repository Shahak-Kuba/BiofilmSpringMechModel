# Restoring-force magnitude laws f(ℓ, a): a spring of current length ℓ and rest
# length a returns a scalar magnitude. Positive => stretched (pulls neighbours
# together); negative => compressed (pushes apart). New laws (e.g. FENE) only
# need to subtype `ForceLaw` and implement the call operator.

abstract type ForceLaw end

"""
    Hookean(k)

Linear restoring-force law `f(ℓ, a) = k (ℓ - a)` with stiffness `k`.
"""
struct Hookean <: ForceLaw
    k::Float64
end

@inline (law::Hookean)(ℓ::Real, a::Real) = law.k * (ℓ - a)

"""
    Nonlinear(k)

Nonlinear restoring-force law `f(ℓ, a) = k (1/ℓ - 1/a)` with stiffness `k`.
"""
struct Nonlinear <: ForceLaw
    k::Float64
end

@inline (law::Nonlinear)(ℓ::Real, a::Real) = law.k * (1/a - 1/ℓ)
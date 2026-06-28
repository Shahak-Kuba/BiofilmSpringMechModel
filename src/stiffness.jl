# Optional spring-stiffness profile that varies along the chain. By default the
# stiffness is uniform (taken from the force law). A profile instead sets the
# stiffness of each spring from its arclength distance `s` to the middle of the
# chain, measured along the **rest** configuration (cumulative rest lengths), so
# the profile is a fixed material property, symmetric about the middle. Toggle by
# the type passed to `ModelParams(; stiffness = ...)`: `UniformStiffness()` (off,
# the default) or `LinearStiffnessProfile(kmax, kmin, smax)` (on).

abstract type StiffnessProfile end

"""Uniform stiffness taken from the force law (default; profile off)."""
struct UniformStiffness <: StiffnessProfile end

"""
    LinearStiffnessProfile(kmax, kmin, smax)

Spring stiffness decreasing linearly with arclength distance `s` from the middle
of the chain: `k(s) = max(kmax (1 - s/smax), kmin)`. So `k = kmax` at the middle,
falls to the floor `kmin` by `s = smax`, and stays at `kmin` beyond. `s` is
measured along the chain's rest configuration (cumulative rest lengths), making
the profile symmetric about the middle and fixed in time.

When a profile is active the force law supplies only the *shape* of the spring
force (e.g. `ℓ - a` for `Hookean`); the magnitude is `k(s)` times that shape, so
the law's own stiffness is overridden.
"""
struct LinearStiffnessProfile <: StiffnessProfile
    kmax::Float64
    kmin::Float64
    smax::Float64
    function LinearStiffnessProfile(kmax, kmin, smax)
        smax > 0 || throw(ArgumentError("smax must be positive"))
        kmin ≥ 0 || throw(ArgumentError("kmin must be ≥ 0"))
        kmax ≥ kmin || throw(ArgumentError("kmax must be ≥ kmin"))
        new(Float64(kmax), Float64(kmin), Float64(smax))
    end
end
@inline (p::LinearStiffnessProfile)(s::Real) = max(p.kmax * (1.0 - s / p.smax), p.kmin)

# Force "shape" g(ℓ, a) such that  law(ℓ, a) = stiffness · g(ℓ, a).  Lets a force
# law be re-scaled by a position-dependent stiffness. Define one per `ForceLaw`
# to make it usable with a stiffness profile.
@inline force_shape(::Hookean, ℓ::Real, a::Real) = ℓ - a
@inline force_shape(::Nonlinear, ℓ::Real, a::Real) = 1.0 / a - 1.0 / ℓ

# Per-spring force magnitude. Uniform: the law as-is (s ignored). Profile: the
# stiffness k(s) times the law's shape.
@inline spring_force_magnitude(::UniformStiffness, law::ForceLaw, s, ℓ, a) = law(ℓ, a)
@inline spring_force_magnitude(p::StiffnessProfile, law::ForceLaw, s, ℓ, a) =
    p(s) * force_shape(law, ℓ, a)

# Scalar diagnostics for validation and monitoring. These accept a flat state
# vector `u` and so work at any chain size (relevant once proliferation grows it).

"""
    spring_energy(u, params)

Total Hookean spring potential energy ``Σ ½ k (ℓ_j - a_j)^2``. (Hookean-specific;
generalise per `ForceLaw` when nonlinear laws are added.)
"""
function spring_energy(u, params::ModelParams{<:Hookean})
    nodes = reinterpret(SVector{2,Float64}, u)
    k = params.law.k
    E = 0.0
    @inbounds for j in 1:length(nodes)-1
        ℓ = norm(nodes[j+1] - nodes[j])
        E += 0.5 * k * (ℓ - params.a_springs[j])^2
    end
    return E
end

"""Centre of mass of the chain nodes."""
function center_of_mass(u)
    nodes = reinterpret(SVector{2,Float64}, u)
    s = zero(SVector{2,Float64})
    @inbounds for i in eachindex(nodes)
        s += nodes[i]
    end
    return s / length(nodes)
end

"""Total contour length of the chain (sum of spring lengths)."""
function chain_length(u)
    nodes = reinterpret(SVector{2,Float64}, u)
    L = 0.0
    @inbounds for j in 1:length(nodes)-1
        L += norm(nodes[j+1] - nodes[j])
    end
    return L
end

"""
    min_signed_distance(u, substrate) -> Float64

Smallest signed distance `min_i φ(r_i)` of any node to the substrate. Positive
means the whole chain is above; values below `-ε` indicate penetration.
Returns `Inf` for `NoSubstrate`.
"""
function min_signed_distance(u, substrate::Substrate)
    nodes = reinterpret(SVector{2,Float64}, u)
    m = Inf
    @inbounds for i in eachindex(nodes)
        φ, _, _ = signed_distance(substrate, nodes[i])
        m = min(m, φ)
    end
    return m
end
min_signed_distance(::Any, ::NoSubstrate) = Inf

"""
    force_residual(u, params)

Maximum node speed ``max_i ‖dr_i/dt‖`` at state `u`; → 0 at mechanical
equilibrium. Useful as a steady-state / convergence check.
"""
function force_residual(u, params::ModelParams)
    du = similar(u)
    spring_rhs!(du, u, params, 0.0)
    dnodes = reinterpret(SVector{2,Float64}, du)
    return maximum(norm, dnodes)
end

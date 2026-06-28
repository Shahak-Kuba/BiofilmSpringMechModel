# Overdamped right-hand side: η ṙ_i = Σ forces. In-place, O(N).

"""
    spring_rhs!(du, u, params, t)

In-place overdamped RHS. `u` and `du` are flat interleaved vectors
`[x0,y0,x1,y1,...]`. Each interior spring contributes equal-and-opposite forces
to its two endpoints (Newton's third law); free ends simply lack the missing
spring; fixed ends have their velocity zeroed.
"""
function spring_rhs!(du, u, params::ModelParams, t)
    nodes  = reinterpret(SVector{2,Float64}, u)
    dnodes = reinterpret(SVector{2,Float64}, du)
    n = length(nodes)
    z = zero(SVector{2,Float64})

    @inbounds for i in 1:n
        dnodes[i] = z
    end

    # Spring restoring forces. Spring j joins node j and j+1; the force on node j
    # points toward j+1 (unit û); node j+1 gets -F. The magnitude is f(ℓ, a_j),
    # whose stiffness may vary with the spring's rest-arclength distance `s` from
    # the middle of the chain (a no-op for UniformStiffness).
    Lhalf = 0.5 * sum(params.a_springs)
    cum = 0.0
    @inbounds for j in 1:n-1
        a_j = params.a_springs[j]
        Δ = nodes[j+1] - nodes[j]
        ℓ = norm(Δ)
        û = Δ / ℓ
        s = abs(cum + 0.5 * a_j - Lhalf)        # arclength of spring j's midpoint from the middle
        F = spring_force_magnitude(params.stiffness, params.law, s, ℓ, a_j) * û
        dnodes[j]   += F
        dnodes[j+1] -= F
        cum += a_j
    end

    # Bending stiffness at interior nodes: penalises the turning angle so the
    # chain resists folding/overlap. An internal elastic force (no-op for
    # NoBending) accumulated before the substrate reaction, so contact cancels
    # its inward component along with the springs'.
    apply_bending!(dnodes, nodes, params.bending)

    # Substrate interaction: adhesion + contact normal reaction. The reaction
    # cancels the inward normal component of the forces accumulated so far
    # (springs + bending), so `dnodes[i]` is passed in as `F_other`.
    @inbounds for i in 1:n
        dnodes[i] += substrate_force(params.substrate, nodes[i], dnodes[i], params)
    end

    # Overdamped: velocity = net force / η.
    invη = inv(params.η)
    @inbounds for i in 1:n
        dnodes[i] *= invη
    end

    # Optional x-position bounds: cancel any velocity that would push a node past
    # a wall (no-op for NoBounds).
    apply_bounds!(dnodes, nodes, params.bounds)

    # Fixed boundary conditions: clamp end velocities to zero.
    params.left  == FIXED && (@inbounds dnodes[1] = z)
    params.right == FIXED && (@inbounds dnodes[n] = z)

    return nothing
end

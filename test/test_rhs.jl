using BiofilmSpringModel: spring_rhs!

@testset "rhs assembly" begin
    z = zero(SVector{2,Float64})

    # Three free nodes, no substrate.
    pos = [SA[0.0, 0.0], SA[1.2, 0.3], SA[2.5, -0.1]]
    a = [1.0, 1.0]
    params = ModelParams(law = Hookean(1.5), a_springs = a, η = 1.0)
    u = collect(reinterpret(Float64, pos))
    du = similar(u)
    spring_rhs!(du, u, params, 0.0)
    dn = reinterpret(SVector{2,Float64}, du)

    # Newton's third law: net internal force (= η * Σ velocities) is zero.
    @test isapprox(sum(dn) * params.η, z; atol = 1e-12)

    # Fixed ends -> exactly zero velocity.
    pfix = ModelParams(law = Hookean(1.5), a_springs = a, η = 1.0,
                       left = FIXED, right = FIXED)
    dufix = similar(u)
    spring_rhs!(dufix, u, pfix, 0.0)
    dnfix = reinterpret(SVector{2,Float64}, dufix)
    @test dnfix[1] == z
    @test dnfix[end] == z
    # interior node still moves
    @test dnfix[2] != z

    # Free ends, N=2: hand value. ℓ=2, a=1, k=1 -> |F|=1.
    pos2 = [SA[0.0, 0.0], SA[2.0, 0.0]]
    p2 = ModelParams(law = Hookean(1.0), a_springs = [1.0], η = 1.0)
    u2 = collect(reinterpret(Float64, pos2))
    du2 = similar(u2)
    spring_rhs!(du2, u2, p2, 0.0)
    dn2 = reinterpret(SVector{2,Float64}, du2)
    @test isapprox(dn2[1], SA[ 1.0, 0.0]; atol = 1e-12)  # pulled toward +x neighbour
    @test isapprox(dn2[2], SA[-1.0, 0.0]; atol = 1e-12)  # pulled toward -x neighbour
end

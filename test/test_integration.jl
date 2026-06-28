@testset "two-node relaxation (analytic)" begin
    # Two free nodes, no substrate. Separation obeys ℓ̇ = -(2k/η)(ℓ - a), so
    # ℓ(t) = a + (ℓ0 - a) exp(-2k t / η); centre of mass is stationary.
    k, a, η = 1.0, 1.0, 1.0
    ℓ0 = 2.0
    pos = [SA[0.0, 0.0], SA[ℓ0, 0.0]]
    params = ModelParams(law = Hookean(k), a_springs = [a], η = η)
    sol = simulate(pos, (0.0, 3.0), params;
                   solver = Tsit5(), reltol = 1e-10, abstol = 1e-10, saveat = 0.5)

    rate = 2k / η
    for (t, u) in zip(sol.t, sol.u)
        ℓ_exact = a + (ℓ0 - a) * exp(-rate * t)
        @test isapprox(chain_length(u), ℓ_exact; atol = 1e-6, rtol = 1e-6)
    end

    @test isapprox(center_of_mass(sol.u[end]), center_of_mass(sol.u[1]); atol = 1e-8)
    @test isapprox(chain_length(sol.u[end]), a; atol = 1e-2)  # relaxes to rest length
end

@testset "fixed-fixed chain even spacing" begin
    # Ends pinned at (0,0) and (L,0); interior perturbed in y. Springs are in
    # tension (a < L/N), so the straight, evenly spaced line is the stable
    # equilibrium regardless of a.
    N = 4
    L = 4.0
    xs = range(0, L; length = N + 1)
    pos = [SA[xs[i], (i == 1 || i == N + 1) ? 0.0 : 0.4 * sin(i)] for i in 1:N+1]
    a = fill(0.5, N)          # rest length < spacing (=1.0) -> tension
    params = ModelParams(law = Hookean(1.0), a_springs = a, η = 1.0,
                         left = FIXED, right = FIXED)
    sol = simulate(pos, (0.0, 50.0), params; solver = Tsit5(),
                   reltol = 1e-9, abstol = 1e-9)

    nodes = node_positions(sol.u[end])
    for i in 1:N+1
        @test isapprox(nodes[i][1], (i - 1) * L / N; atol = 1e-3)
        @test isapprox(nodes[i][2], 0.0; atol = 1e-3)
    end
    @test force_residual(sol.u[end], params) < 1e-4
end

using BiofilmSpringModel: bending_forces, apply_bending!, bending_dUdc

# turning angle θ at the interior node of a triple (0 = straight, π = folded)
function turning_angle(pm, p, pp)
    u = (p - pm) / norm(p - pm)
    v = (pp - p) / norm(pp - p)
    return acos(clamp(dot(u, v), -1.0, 1.0))
end

@testset "bending constructors" begin
    @test_throws ArgumentError WormLikeBending(-1.0)
    @test_throws ArgumentError BarrierBending(-0.5)
    @test WormLikeBending(2.0).κ == 2.0
    @test BarrierBending(3.0).κ == 3.0
end

@testset "no force on a straight chain" begin
    pm, p, pp = SA[-1.0, 0.0], SA[0.0, 0.0], SA[1.0, 0.0]
    for law in (WormLikeBending(1.5), BarrierBending(1.5))
        Fm, Fi, Fp = bending_forces(law, pm, p, pp)
        @test isapprox(Fm, SA[0.0, 0.0]; atol = 1e-12)
        @test isapprox(Fi, SA[0.0, 0.0]; atol = 1e-12)
        @test isapprox(Fp, SA[0.0, 0.0]; atol = 1e-12)
    end
end

@testset "a bend is pushed straight" begin
    # symmetric tent: apex up, ends on the x-axis
    pm, p, pp = SA[-1.0, 0.0], SA[0.0, 1.0], SA[1.0, 0.0]
    for law in (WormLikeBending(1.0), BarrierBending(1.0))
        Fm, Fi, Fp = bending_forces(law, pm, p, pp)
        # internal forces sum to zero
        @test isapprox(Fm + Fi + Fp, SA[0.0, 0.0]; atol = 1e-12)
        # apex pushed down, both ends pushed up -> flattening
        @test Fi[2] < 0.0
        @test Fm[2] > 0.0
        @test Fp[2] > 0.0
        # left/right mirror symmetry about x = 0
        @test isapprox(Fm[1], -Fp[1]; atol = 1e-12)
        @test isapprox(Fm[2],  Fp[2]; atol = 1e-12)
    end
end

@testset "barrier vs worm-like stiffness ratio" begin
    κ = 1.0
    # moderate bend (θ = π/2 here, cos θ = 0): barrier prefactor −2κ/(1+c)² is 2x
    pm, p, pp = SA[-1.0, 0.0], SA[0.0, 1.0], SA[1.0, 0.0]
    Fw = bending_forces(WormLikeBending(κ), pm, p, pp)[2]
    Fb = bending_forces(BarrierBending(κ),  pm, p, pp)[2]
    @test isapprox(norm(Fb), 2 * norm(Fw); rtol = 1e-10)

    # nearly straight: barrier modulus is half (U ≈ κθ²/4 vs κθ²/2), so the
    # force ratio → 1/2 as the chain straightens (prefactor −2κ/(1+c)² → −κ/2)
    pm2, p2, pp2 = SA[-1.0, 0.0], SA[0.0, 1e-4], SA[1.0, 0.0]
    Fw2 = bending_forces(WormLikeBending(κ), pm2, p2, pp2)[2]
    Fb2 = bending_forces(BarrierBending(κ),  pm2, p2, pp2)[2]
    @test isapprox(norm(Fb2), 0.5 * norm(Fw2); rtol = 1e-3)
end

@testset "worm-like force vanishes at the fold, barrier diverges" begin
    # exact fold: segments antiparallel (cos θ = -1)
    pm, p, pp = SA[0.0, 0.0], SA[1.0, 0.0], SA[0.0, 0.0]
    Fm, Fi, Fp = bending_forces(WormLikeBending(1.0), pm, p, pp)
    @test isapprox(Fm, SA[0.0, 0.0]; atol = 1e-12)   # unstable equilibrium
    @test isapprox(Fi, SA[0.0, 0.0]; atol = 1e-12)

    # barrier prefactor blows up as θ → π (cos θ → -1)
    @test bending_dUdc(BarrierBending(1.0), -0.9)  |> abs >
          bending_dUdc(BarrierBending(1.0),  0.0)  |> abs
    @test abs(bending_dUdc(BarrierBending(1.0), -0.999)) >
          abs(bending_dUdc(BarrierBending(1.0), -0.9)) * 50
end

@testset "apply_bending! accumulates over interior triples (NoBending no-op)" begin
    nodes  = [SA[-1.0, 0.0], SA[0.0, 1.0], SA[1.0, 0.0], SA[2.0, 1.0], SA[3.0, 0.0]]
    dnodes = [zero(SVector{2,Float64}) for _ in nodes]
    apply_bending!(dnodes, nodes, NoBending())
    @test all(d -> d == SA[0.0, 0.0], dnodes)

    apply_bending!(dnodes, nodes, BarrierBending(1.0))
    @test sum(dnodes) ≈ SA[0.0, 0.0] atol = 1e-12   # no net force on the chain
    @test any(d -> norm(d) > 1e-6, dnodes)          # bent chain actually feels it
end

@testset "bending straightens a kinked free chain" begin
    # rest-length springs seeded as a zig-zag: the springs are happy, only the
    # bending energy is nonzero, so a free chain should relax toward straight.
    N = 6
    h  = 0.4
    dx = sqrt(1.0 - h^2)                 # x-step that keeps every segment length 1
    pos = [SA[i * dx, iseven(i) ? 0.0 : h] for i in 0:N]
    # measure the worst (largest) turning angle before and after
    worst_before = maximum(turning_angle(pos[i-1], pos[i], pos[i+1]) for i in 2:N)

    params = ModelParams(law = Hookean(1.0), a_springs = fill(1.0, N), η = 1.0,
                         left = FREE, right = FREE, bending = BarrierBending(0.5))
    sol = simulate(pos, (0.0, 200.0), params; saveat = 200.0,
                   reltol = 1e-8, abstol = 1e-8)
    final = node_positions(sol.u[end])
    worst_after = maximum(turning_angle(final[i-1], final[i], final[i+1]) for i in 2:N)

    @test worst_after < worst_before
    @test worst_after < 1e-2          # essentially straight
end

@testset "barrier bending forbids fold-through" begin
    # An interior node shoved hard toward its neighbour: with a barrier the
    # turning angle must never reach the fold (θ < π, interior angle > 0).
    pos = [SA[-1.0, 0.0], SA[0.0, 0.05], SA[1.0, 0.0]]
    # compressed outer springs (rest length > spacing) try to buckle the middle
    params = ModelParams(law = Hookean(2.0), a_springs = [1.6, 1.6], η = 1.0,
                         left = FIXED, right = FIXED, bending = BarrierBending(0.2))
    sol = simulate(pos, (0.0, 50.0), params; saveat = 1.0,
                   reltol = 1e-7, abstol = 1e-7)
    for u in sol.u
        p = node_positions(u)
        θ = turning_angle(p[1], p[2], p[3])
        @test θ < π - 1e-3            # never folds through
    end
end

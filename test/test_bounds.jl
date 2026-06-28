using BiofilmSpringModel: spring_rhs!, apply_bounds!

@testset "x-bounds constraint" begin
    # constructor validation
    @test_throws ArgumentError XBounds(2.0, -2.0)
    @test XBounds(-2.0, 2.0).xmin == -2.0

    # apply_bounds! cancels only the wall-crossing x-velocity, keeps the rest
    b = XBounds(-2.0, 2.0)
    nodes  = [SA[-2.0, 0.0], SA[-2.0, 0.0], SA[2.0, 0.0], SA[2.0, 0.0], SA[0.0, 0.0]]
    dnodes = [SA[-1.0, 0.5],   # at xmin, moving out (left)  -> cancel vx
              SA[ 1.0, 0.5],   # at xmin, moving in  (right) -> keep
              SA[ 1.0, 0.5],   # at xmax, moving out (right) -> cancel vx
              SA[-1.0, 0.5],   # at xmax, moving in  (left)  -> keep
              SA[ 9.0, 9.0]]   # interior -> untouched
    apply_bounds!(dnodes, nodes, b)
    @test dnodes[1] == SA[0.0, 0.5]    # outward vx cancelled, vy kept
    @test dnodes[2] == SA[1.0, 0.5]    # inward motion allowed
    @test dnodes[3] == SA[0.0, 0.5]    # outward vx cancelled
    @test dnodes[4] == SA[-1.0, 0.5]   # inward motion allowed
    @test dnodes[5] == SA[9.0, 9.0]    # interior unchanged

    # NoBounds is a no-op
    dn = [SA[5.0, 5.0]]
    apply_bounds!(dn, [SA[100.0, 0.0]], NoBounds())
    @test dn[1] == SA[5.0, 5.0]
end

@testset "bounds keep an expanding chain confined" begin
    # Compressed springs (rest length > spacing) push the free chain outward; the
    # x-bounds must stop the ends from crossing xmin/xmax.
    N = 8
    xs = range(-2.0, 2.0; length = N + 1)
    pos = [SA[x, 0.0] for x in xs]
    params = ModelParams(law = Hookean(1.0), a_springs = fill(1.0, N), η = 1.0,
                         left = FREE, right = FREE,
                         bounds = XBounds(-2.0, 2.0))
    sol = simulate(pos, (0.0, 30.0), params; saveat = 1.0, reltol = 1e-7, abstol = 1e-7)
    for u in sol.u
        for p in node_positions(u)
            @test p[1] > -2.0 - 1e-3
            @test p[1] <  2.0 + 1e-3
        end
    end
    # the ends are driven into the walls and stay there
    final = node_positions(sol.u[end])
    @test isapprox(final[1][1], -2.0; atol = 1e-3)
    @test isapprox(final[end][1], 2.0; atol = 1e-3)

    # without bounds the same chain expands past the limits
    p_free = ModelParams(law = Hookean(1.0), a_springs = fill(1.0, N), η = 1.0,
                         left = FREE, right = FREE)
    sol2 = simulate(pos, (0.0, 30.0), p_free; saveat = 30.0)
    f2 = node_positions(sol2.u[end])
    @test f2[1][1] < -2.0          # left end escaped past xmin
    @test f2[end][1] > 2.0         # right end escaped past xmax
end

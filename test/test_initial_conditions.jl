@testset "flat initial condition" begin
    s = SineSubstrate(0.4, 1.0, 0.0, 0.0)   # heights in [-0.4, 0.4]

    # arclength method: equal x spacing, constant height, above the substrate
    nodes = flat_initial_condition(s, 10; arclength = 6.0, clearance = 0.5, x_start = 0.0)
    @test length(nodes) == 11
    @test all(p -> p[2] ≈ nodes[1][2], nodes)                 # constant height
    @test nodes[1][1] ≈ 0.0 && nodes[end][1] ≈ 6.0            # spans the arclength
    @test nodes[1][2] ≈ 0.4 + 0.5 atol = 1e-3                 # max height + clearance
    dx = diff([p[1] for p in nodes])
    @test all(≈(dx[1]), dx)                                    # equal x spacing
    @test minimum(signed_distance(s, p)[1] for p in nodes) > 0  # all above

    # xspan method
    nodes2 = flat_initial_condition(s, 8; xspan = (1.0, 5.0), clearance = 0.3)
    @test length(nodes2) == 9
    @test nodes2[1][1] ≈ 1.0 && nodes2[end][1] ≈ 5.0
    @test minimum(signed_distance(s, p)[1] for p in nodes2) > 0

    # explicit height
    nodes3 = flat_initial_condition(s, 5; arclength = 3.0, height = 2.0)
    @test all(p -> p[2] ≈ 2.0, nodes3)

    # NoSubstrate: flat at clearance height, no validation needed
    nodes4 = flat_initial_condition(NoSubstrate(), 4; arclength = 2.0, clearance = 1.5)
    @test all(p -> p[2] ≈ 1.5, nodes4)

    # a height below the substrate must be rejected
    @test_throws ErrorException flat_initial_condition(s, 5; arclength = 3.0, height = -1.0)
    # must give exactly one of arclength / xspan
    @test_throws ArgumentError flat_initial_condition(s, 5)
    @test_throws ArgumentError flat_initial_condition(s, 5; arclength = 3.0, xspan = (0, 3))
end

@testset "conforming initial condition" begin
    s = SineSubstrate(0.3, 1.2, 0.5, 0.0)
    gap = 0.15

    # arclength method: follows the substrate offset by `gap`, equal arclength
    nsprings = 40
    L = 8.0
    nodes = conforming_initial_condition(s, nsprings; arclength = L, gap = gap, x_start = 0.0)
    @test length(nodes) == nsprings + 1

    # each node sits a vertical `gap` above the substrate (same form)
    for p in nodes
        @test p[2] ≈ substrate_height(s, p[1]) + gap atol = 1e-6
    end
    # strictly above the surface
    @test minimum(signed_distance(s, p)[1] for p in nodes) > 0

    # equal-arclength spacing -> near-equal segment chord lengths summing to ~L
    segs = segment_lengths(nodes)
    @test all(isapprox(segs[1]; rtol = 1e-2), segs)
    @test isapprox(sum(segs), L; rtol = 1e-2)

    # xspan method: equal x spacing, still conforming
    nodes2 = conforming_initial_condition(s, 12; xspan = (0.0, 6.0), gap = gap)
    @test length(nodes2) == 13
    dx = diff([p[1] for p in nodes2])
    @test all(≈(dx[1]), dx)
    for p in nodes2
        @test p[2] ≈ substrate_height(s, p[1]) + gap atol = 1e-6
    end

    # over a flat substrate, conforming reduces to a flat chain at y0 + gap
    fs = FlatSubstrate(0.5)
    nodesf = conforming_initial_condition(fs, 6; arclength = 3.0, gap = 0.2)
    @test all(p -> p[2] ≈ 0.7, nodesf)

    # guards
    @test_throws ArgumentError conforming_initial_condition(s, 5; arclength = 3.0, gap = 0.0)
    @test_throws ArgumentError conforming_initial_condition(NoSubstrate(), 5; arclength = 3.0)
end

@testset "initial conditions integrate without penetration" begin
    s = SineSubstrate(0.3, 1.0, 0.0, 0.0)
    nodes = conforming_initial_condition(s, 16; arclength = 6.0, gap = 0.2)
    a = segment_lengths(nodes)                         # stress-free start
    params = ModelParams(law = Hookean(1.0), a_springs = a, η = 1.0,
                         substrate = s, β = 3.0, dmax = 1.0)
    sol = simulate(nodes, (0.0, 5.0), params; saveat = 1.0, reltol = 1e-7, abstol = 1e-7)
    for u in sol.u
        @test min_signed_distance(u, s) > -1.0e-3
    end
end

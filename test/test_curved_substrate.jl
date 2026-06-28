# Brute-force closest point on a graph y=g(x), for validating the 1D search.
function brute_closest(g, p; lo, hi, n = 200_000)
    bx, bd2 = lo, Inf
    for i in 0:n
        x = lo + (hi - lo) * (i / n)
        d2 = (p[1] - x)^2 + (p[2] - g(x))^2
        if d2 < bd2
            bd2 = d2
            bx = x
        end
    end
    return SA[bx, g(bx)]
end

@testset "sine substrate signed_distance" begin
    A, k, ph, y0 = 0.4, 1.3, 0.7, 0.5
    s = SineSubstrate(A, k, ph, y0)
    g(x) = y0 + A * sin(k * x + ph)

    pts = [SA[0.2, 2.0], SA[-1.1, 1.3], SA[3.4, 0.9], SA[2.0, 1.7], SA[5.0, 1.1]]
    for p in pts
        φ, n̂, c = signed_distance(s, p)

        # closest point matches brute force over a few wavelengths
        cb = brute_closest(g, p; lo = p[1] - 2π/k - 1, hi = p[1] + 2π/k + 1)
        @test isapprox(c, cb; atol = 1e-4)

        # |φ| equals the Euclidean distance to the closest point
        @test isapprox(abs(φ), norm(p - c); atol = 1e-6)

        # orthogonality: (p - c) ⟂ tangent (1, g′)
        gp = A * k * cos(k * c[1] + ph)
        t = SA[1.0, gp]
        @test isapprox(dot(p - c, t), 0.0; atol = 1e-5)

        # outward normal: unit length, points upward
        @test isapprox(norm(n̂), 1.0; atol = 1e-12)
        @test n̂[2] > 0

        # these test points are all above the curve
        @test φ > 0
    end

    # a point below the curve has negative signed distance
    φb, _, _ = signed_distance(s, SA[0.0, y0 + A * sin(ph) - 0.3])
    @test φb < 0
end

@testset "FunctionSubstrate matches SineSubstrate" begin
    A, k, ph, y0 = 0.3, 1.0, 0.0, 0.0
    s1 = SineSubstrate(A, k, ph, y0)
    s2 = FunctionSubstrate(x -> y0 + A * sin(k * x + ph),
                           x -> A * k * cos(k * x + ph); search_halfwidth = 2π)
    for p in (SA[0.3, 1.0], SA[2.1, 0.6], SA[-0.5, 0.9])
        φ1, n1, c1 = signed_distance(s1, p)
        φ2, n2, c2 = signed_distance(s2, p)
        @test isapprox(φ1, φ2; atol = 1e-6)
        @test isapprox(c1, c2; atol = 1e-5)
        @test isapprox(n1, n2; atol = 1e-6)
    end
end

@testset "polyline substrate signed_distance" begin
    # Horizontal polyline y=0: vertical distance, upward normal.
    sflat = PolylineSubstrate([0.0, 2.0, 4.0], [0.0, 0.0, 0.0])
    φ, n̂, c = signed_distance(sflat, SA[2.0, 0.5])
    @test isapprox(c, SA[2.0, 0.0]; atol = 1e-12)
    @test isapprox(φ, 0.5; atol = 1e-12)            # above -> positive
    @test isapprox(n̂, SA[0.0, 1.0]; atol = 1e-12)
    φb, _, _ = signed_distance(sflat, SA[1.0, -0.3])
    @test isapprox(φb, -0.3; atol = 1e-12)          # below -> negative

    # 45° segment from (0,0) to (2,2) (line y = x). Distance from (0,1) is
    # |0-1|/√2 = 1/√2, with closest point the projection (0.5,0.5).
    sslope = PolylineSubstrate([0.0, 2.0], [0.0, 2.0])
    φ2, n̂2, c2 = signed_distance(sslope, SA[0.0, 1.0])
    @test isapprox(c2, SA[0.5, 0.5]; atol = 1e-12)
    @test isapprox(abs(φ2), 1 / sqrt(2); atol = 1e-12)
    @test φ2 > 0                                     # (0,1) is above y=x
    @test isapprox(norm(n̂2), 1.0; atol = 1e-12)
    @test n̂2[2] > 0                                  # outward normal points up

    # Endpoint clamping: a point beyond the right end projects onto the vertex.
    φ3, _, c3 = signed_distance(sflat, SA[5.0, 1.0])
    @test isapprox(c3, SA[4.0, 0.0]; atol = 1e-12)   # clamped to last vertex
    @test isapprox(abs(φ3), hypot(1.0, 1.0); atol = 1e-12)
end

@testset "chain conformance to sine substrate" begin
    # A soft chain above a low-amplitude sine, strong adhesion: it should sink
    # onto the substrate and conform, without penetrating.
    s = SineSubstrate(0.2, 1.0, 0.0, 0.0)
    N = 12
    xs = range(0, 6; length = N + 1)
    pos = [SA[x, 0.8] for x in xs]                  # flat, within adhesion range
    params = ModelParams(law = Hookean(0.2), a_springs = fill(0.5, N), η = 1.0,
                         substrate = s, β = 5.0, dmax = 1.5)
    sol = simulate(pos, (0.0, 60.0), params; reltol = 1e-8, abstol = 1e-8,
                   saveat = 2.0)

    # never penetrates the surface (contact constraint)
    for u in sol.u
        @test min_signed_distance(u, s) > -1.0e-3
    end

    # at the end every node sits essentially on the substrate (conformed)
    uf = sol.u[end]
    nodes = node_positions(uf)
    for r in nodes
        φ, _, _ = signed_distance(s, r)
        @test abs(φ) < 1.0e-3
    end
    @test force_residual(uf, params) < 1.0e-2
end

# Brute-force closest point on the half-circle-dip surface (flat ∪ arc ∪ flat).
function _dip_brute_closest(s, p; L = 5.0, n = 400_000)
    best = SA[0.0, 0.0]
    bestd2 = Inf
    # arc: lower semicircle, θ ∈ [π, 2π]
    for k in 0:n
        θ = π + π * (k / n)
        c = SA[s.cx + s.R * cos(θ), s.cy + s.R * sin(θ)]
        d2 = sum(abs2, p - c)
        d2 < bestd2 && (bestd2 = d2; best = c)
    end
    # flats
    for k in 0:n
        xl = s.cx - s.R - L * (k / n)
        xr = s.cx + s.R + L * (k / n)
        for c in (SA[xl, s.cy], SA[xr, s.cy])
            d2 = sum(abs2, p - c)
            d2 < bestd2 && (bestd2 = d2; best = c)
        end
    end
    return best, sqrt(bestd2)
end

@testset "half-circle dip geometry" begin
    s = HalfCircleDipSubstrate(1.0)            # centre (0,0), R=1

    # height profile
    @test substrate_height(s, 0.0) ≈ -1.0      # bottom of the dip
    @test substrate_height(s, 1.0) ≈ 0.0       # rim
    @test substrate_height(s, 2.0) ≈ 0.0       # flat
    @test substrate_height(s, -3.0) ≈ 0.0

    # specific signed distances
    φ0, n0, c0 = signed_distance(s, SA[0.0, 0.0])     # centre: in the open notch
    @test φ0 ≈ 1.0                                     # nearest surface point 1 away
    @test φ0 > 0

    φ1, n1, c1 = signed_distance(s, SA[0.0, -0.5])     # inside the dip, above the arc
    @test c1 ≈ SA[0.0, -1.0]
    @test φ1 ≈ 0.5
    @test n1 ≈ SA[0.0, 1.0]

    φ2, n2, c2 = signed_distance(s, SA[2.0, 0.3])      # above the flat
    @test c2 ≈ SA[2.0, 0.0]
    @test φ2 ≈ 0.3
    @test n2 ≈ SA[0.0, 1.0]

    # penetration: below the arc (inside the solid)
    φ3, _, c3 = signed_distance(s, SA[0.0, -1.2])
    @test c3 ≈ SA[0.0, -1.0]
    @test φ3 ≈ -0.2

    # penetration: below the flat
    φ4, _, _ = signed_distance(s, SA[2.0, -0.2])
    @test φ4 ≈ -0.2

    # normals are unit length everywhere we sample
    for p in (SA[0.3, -0.4], SA[-0.8, 0.5], SA[1.5, 0.2], SA[-2.0, 0.1])
        _, n, _ = signed_distance(s, p)
        @test norm(n) ≈ 1.0
    end

    # match brute force (closest point + distance) for assorted points, incl. an
    # offset centre. Offsets are relative to each dip's centre for good coverage.
    for (sub, base) in ((HalfCircleDipSubstrate(1.0), SA[0.0, 0.0]),
                        (HalfCircleDipSubstrate(0.7; center = (2.0, 1.0)), SA[2.0, 1.0]))
        for off in (SA[0.2, 0.6], SA[0.9, 0.05], SA[1.3, -0.1], SA[-0.5, -0.3],
                    SA[0.0, -0.2], SA[1.6, 0.5], SA[-0.95, 0.2])
            p = base + off
            φ, n, c = signed_distance(sub, p)
            cb, db = _dip_brute_closest(sub, p)
            @test isapprox(abs(φ), db; atol = 2e-3)
            @test isapprox(c, cb; atol = 5e-3)
            @test norm(n) ≈ 1.0
        end
    end
end

@testset "half-circle dip: chain settles into the dip" begin
    s = HalfCircleDipSubstrate(1.0)
    # a flat chain spanning the dip, released above the rim. The sharp rim makes
    # the RHS non-smooth, so we use a moderate tolerance (see the substrate docs).
    ic = flat_initial_condition(s, 30; arclength = 4.0, x_start = -2.0, height = 0.6)
    params = ModelParams(law = Hookean(0.5), a_springs = fill(4.0/30, 30), η = 1.0,
                         substrate = s, β = 3.0, dmax = 1.0, left = FREE, right = FREE)
    sol = simulate(ic, (0.0, 20.0), params; saveat = 2.0, reltol = 1e-6, abstol = 1e-6)
    @test sol.t[end] ≈ 20.0                          # completes the full span (no stall)
    for u in sol.u
        @test min_signed_distance(u, s) > -1e-2      # non-penetration held throughout
    end
end

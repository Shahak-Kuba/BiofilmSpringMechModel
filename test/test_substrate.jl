using BiofilmSpringModel: substrate_force

@testset "flat substrate geometry" begin
    s = FlatSubstrate(0.0)
    φ, n̂, closest = signed_distance(s, SA[1.3, 0.5])
    @test φ ≈ 0.5                      # positive above
    @test n̂ == SA[0.0, 1.0]            # outward normal points up
    @test closest == SA[1.3, 0.0]      # straight down to the surface

    φ2, _, _ = signed_distance(s, SA[2.0, -0.4])
    @test φ2 ≈ -0.4                     # negative below -> penetration

    # non-zero substrate height
    s2 = FlatSubstrate(1.5)
    φ3, _, c3 = signed_distance(s2, SA[0.0, 2.0])
    @test φ3 ≈ 0.5
    @test c3 == SA[0.0, 1.5]
end

@testset "substrate force (normal + adhesion)" begin
    s = FlatSubstrate(0.0)
    p = ModelParams(law = Hookean(1.0), a_springs = [1.0],
                    substrate = s, β = 2.0, dmax = 1.0)
    z = zero(SVector{2,Float64})

    # Above, within range: no reaction; adhesion pulls down (toward substrate).
    # φ=0.5 -> A = 2*(1-0.5) = 1.0, Fa = (0,-1).
    @test isapprox(substrate_force(s, SA[0.0, 0.5], z, p), SA[0.0, -1.0]; atol = 1e-12)

    # Beyond range: no force at all (A=0, above the surface).
    @test isapprox(substrate_force(s, SA[0.0, 1.5], z, p), z; atol = 1e-12)

    # In contact, no other force: adhesion (0,-2) is cancelled by the reaction
    # (the surface holds the node) -> net substrate force zero.
    @test isapprox(substrate_force(s, SA[0.0, 0.0], z, p), z; atol = 1e-12)

    # In contact, springs push the node DOWN (0,-5): reaction cancels the total
    # inward normal force. Substrate contribution = adhesion + reaction = (0,5),
    # so the net nodal force (0,-5)+(0,5) = 0 (held on surface).
    @test isapprox(substrate_force(s, SA[0.0, 0.0], SA[0.0, -5.0], p),
                   SA[0.0, 5.0]; atol = 1e-12)

    # In contact, springs pull the node UP (0,3) harder than adhesion: reaction
    # is unilateral (does not pull down), so only adhesion acts -> node lifts off.
    @test isapprox(substrate_force(s, SA[0.0, 0.0], SA[0.0, 3.0], p),
                   SA[0.0, -2.0]; atol = 1e-12)

    # In contact, purely tangential spring force: reaction cancels the adhesion's
    # normal component -> substrate contribution (0,0), node slides tangentially.
    @test isapprox(substrate_force(s, SA[0.0, 0.0], SA[3.0, 0.0], p), z; atol = 1e-12)

    # No adhesion (β=0), above the surface -> zero.
    p0 = ModelParams(law = Hookean(1.0), a_springs = [1.0],
                     substrate = s, β = 0.0, dmax = 1.0)
    @test isapprox(substrate_force(s, SA[0.0, 0.5], z, p0), z; atol = 1e-12)
end

@testset "adhesion settling onto flat substrate" begin
    # Two uncoupled nodes (k=0) above a flat substrate, within adhesion range.
    # Each is pulled down and settles exactly on the surface (φ ≈ 0); the contact
    # constraint prevents penetration.
    s = FlatSubstrate(0.0)
    pos = [SA[0.0, 0.6], SA[1.0, 0.4]]
    params = ModelParams(law = Hookean(0.0), a_springs = [1.0], η = 1.0,
                         substrate = s, β = 1.0, dmax = 1.0)
    sol = simulate(pos, (0.0, 50.0), params; reltol = 1e-8, abstol = 1e-8,
                   saveat = 1.0)

    # Never penetrates beyond solver tolerance at any saved time.
    for u in sol.u
        @test min_signed_distance(u, s) > -1.0e-4
    end

    # Both nodes end on the surface and below their start (they descended).
    final = node_positions(sol.u[end])
    @test isapprox(final[1][2], 0.0; atol = 1.0e-4)
    @test isapprox(final[2][2], 0.0; atol = 1.0e-4)
    @test final[1][2] < 0.6
    @test final[2][2] < 0.4
    # x unchanged (forces are purely vertical for a flat substrate)
    @test isapprox(final[1][1], 0.0; atol = 1e-9)
    @test isapprox(final[2][1], 1.0; atol = 1e-9)
end

@testset "non-penetration of a driven chain" begin
    # A free chain starting just above the substrate, pulled down by adhesion.
    # The contact constraint keeps it from sinking below the surface.
    s = FlatSubstrate(0.0)
    N = 5
    xs = range(0, 5; length = N + 1)
    pos = [SA[x, 0.3] for x in xs]
    params = ModelParams(law = Hookean(1.0), a_springs = fill(1.0, N), η = 1.0,
                         substrate = s, β = 5.0, dmax = 1.0)
    sol = simulate(pos, (0.0, 30.0), params; reltol = 1e-8, abstol = 1e-8,
                   saveat = 0.5)

    for u in sol.u
        @test min_signed_distance(u, s) > -1.0e-3
    end
end

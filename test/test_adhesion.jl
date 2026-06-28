using BiofilmSpringModel: substrate_force

# a custom adhesion law (any callable AdhesionLaw works) — quadratic falloff
struct QuadraticAdhesion <: AdhesionLaw
    β::Float64
    dmax::Float64
end
(l::QuadraticAdhesion)(d) = d ≤ l.dmax ? l.β * (1 - d / l.dmax)^2 : 0.0

@testset "adhesion laws" begin
    lin = LinearAdhesion(2.0, 1.0)
    @test lin(0.0) == 2.0          # strength at contact
    @test lin(0.5) == 1.0          # linear ramp
    @test lin(1.0) == 0.0          # zero at range
    @test lin(1.5) == 0.0          # clamped beyond range

    inc = LinearIncreasingAdhesion(2.0, 1.0)
    @test inc(0.0) == 0.0          # weakest at contact
    @test inc(0.5) == 1.0          # slope β=2
    @test inc(1.0) == 2.0          # strongest at the edge of range (β·dmax)
    @test inc(1.0001) == 0.0       # off beyond range

    inc2 = LinearIncreasingAdhesion(2.0, 1.0; βmin = 0.5)   # with offset
    @test inc2(0.0) == 0.5         # offset at contact
    @test inc2(0.5) == 1.5         # βmin + β·d
    @test inc2(1.0) == 2.5         # βmin + β·dmax
    @test inc2(1.0001) == 0.0      # still cuts off beyond range

    con = ConstantAdhesion(2.0, 1.0)
    @test con(0.0) == 2.0
    @test con(1.0) == 2.0          # constant within range
    @test con(1.0001) == 0.0       # off beyond range

    ex = ExponentialAdhesion(2.0, 1.0)
    @test ex(0.0) == 2.0
    @test ex(1.0) ≈ 2.0 / ℯ

    @test NoAdhesion()(0.0) == 0.0

    # constructor validation
    @test_throws ArgumentError LinearAdhesion(-1.0, 1.0)
    @test_throws ArgumentError LinearAdhesion(1.0, 0.0)
    @test_throws ArgumentError LinearIncreasingAdhesion(-1.0, 1.0)
    @test_throws ArgumentError LinearIncreasingAdhesion(1.0, 0.0)
    @test_throws ArgumentError LinearIncreasingAdhesion(1.0, 1.0; βmin = -0.1)
    @test_throws ArgumentError ExponentialAdhesion(1.0, 0.0)
end

@testset "pluggable adhesion in the model" begin
    s = FlatSubstrate(0.0)
    z = zero(SVector{2,Float64})

    # β / dmax convenience builds a LinearAdhesion (backward compatible)
    p_lin = ModelParams(law = Hookean(1.0), a_springs = [1.0],
                        substrate = s, β = 2.0, dmax = 1.0)
    @test p_lin.adhesion isa LinearAdhesion
    # above, within range: φ=0.5 -> A=1 -> Fa = (0,-1)
    @test isapprox(substrate_force(s, SA[0.0, 0.5], z, p_lin), SA[0.0, -1.0]; atol = 1e-12)

    # passing an explicit law: ConstantAdhesion gives a flat pull within range
    p_con = ModelParams(law = Hookean(1.0), a_springs = [1.0],
                        substrate = s, adhesion = ConstantAdhesion(2.0, 1.0))
    @test p_con.adhesion isa ConstantAdhesion
    @test isapprox(substrate_force(s, SA[0.0, 0.5], z, p_con), SA[0.0, -2.0]; atol = 1e-12)
    @test isapprox(substrate_force(s, SA[0.0, 0.9], z, p_con), SA[0.0, -2.0]; atol = 1e-12)
    @test isapprox(substrate_force(s, SA[0.0, 1.5], z, p_con), z; atol = 1e-12)   # out of range

    # LinearIncreasingAdhesion: φ=0.5 -> A = β·d = 2·0.5 = 1 -> Fa = (0,-1)
    p_inc = ModelParams(law = Hookean(1.0), a_springs = [1.0],
                        substrate = s, adhesion = LinearIncreasingAdhesion(2.0, 1.0))
    @test isapprox(substrate_force(s, SA[0.0, 0.5], z, p_inc), SA[0.0, -1.0]; atol = 1e-12)
    @test isapprox(substrate_force(s, SA[0.0, 1.5], z, p_inc), z; atol = 1e-12)   # out of range

    # NoAdhesion -> no adhesion force above the surface
    p_no = ModelParams(law = Hookean(1.0), a_springs = [1.0],
                       substrate = s, adhesion = NoAdhesion())
    @test isapprox(substrate_force(s, SA[0.0, 0.3], z, p_no), z; atol = 1e-12)

    # a custom law (defined at top of this file) plugs in unchanged
    p_q = ModelParams(law = Hookean(1.0), a_springs = [1.0],
                      substrate = s, adhesion = QuadraticAdhesion(4.0, 1.0))
    @test isapprox(substrate_force(s, SA[0.0, 0.5], z, p_q), SA[0.0, -1.0]; atol = 1e-12)  # 4*(0.5)^2 = 1
end

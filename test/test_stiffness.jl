using BiofilmSpringModel: spring_rhs!, spring_force_magnitude, force_shape

@testset "stiffness profile law" begin
    p = LinearStiffnessProfile(2.0, 0.5, 2.0)
    @test p(0.0) == 2.0           # kmax at the middle
    @test p(1.0) == 1.0           # 2*(1 - 0.5) = 1
    @test p(2.0) == 0.5           # 2*(1 - 1) = 0 -> floor kmin
    @test p(3.0) == 0.5           # beyond smax -> kmin

    @test_throws ArgumentError LinearStiffnessProfile(2.0, 0.5, 0.0)   # smax > 0
    @test_throws ArgumentError LinearStiffnessProfile(2.0, -1.0, 2.0)  # kmin ≥ 0
    @test_throws ArgumentError LinearStiffnessProfile(0.5, 1.0, 2.0)   # kmax ≥ kmin

    # force shape and magnitude
    @test force_shape(Hookean(3.0), 2.0, 1.0) == 1.0                  # ℓ - a

    # force_shape must equal the law divided by its stiffness, sign included, so
    # that k·shape reproduces the law (a sign-flipped shape would invert the
    # force when combined with a stiffness profile).
    @test force_shape(Nonlinear(5.0), 2.0, 1.0) ≈ 1.0 / 1.0 - 1.0 / 2.0   # 1/a - 1/ℓ
    @test 5.0 * force_shape(Nonlinear(5.0), 2.0, 1.0) ≈ Nonlinear(5.0)(2.0, 1.0)
    @test force_shape(Nonlinear(5.0), 2.0, 1.0) > 0                       # stretched -> restoring
    # a flat profile must reproduce the nonlinear law exactly (right sign)
    pn = LinearStiffnessProfile(5.0, 5.0, 1.0)
    @test spring_force_magnitude(pn, Nonlinear(5.0), 0.7, 2.0, 1.0) ≈ Nonlinear(5.0)(2.0, 1.0)

    # uniform: the law as-is, s ignored
    @test spring_force_magnitude(UniformStiffness(), Hookean(3.0), 99.0, 2.0, 1.0) == 3.0
    # profile: k(s)·shape, the law's own stiffness is overridden
    @test spring_force_magnitude(p, Hookean(99.0), 0.0, 2.0, 1.0) == 2.0   # k(0)*(2-1) = 2
    @test spring_force_magnitude(p, Hookean(99.0), 1.0, 2.0, 1.0) == 1.0   # k(1)*(2-1) = 1
end

@testset "stiffness varies symmetrically along the chain" begin
    # 4 springs, uniform rest length 1: midpoint arclengths 0.5,1.5,2.5,3.5;
    # middle at 2.0 -> s = 1.5,0.5,0.5,1.5 (symmetric).
    # profile kmax=2,kmin=0.5,smax=2 -> inner springs k=1.5, outer springs k=0.5.
    N = 4
    a = fill(1.0, N)
    prof = LinearStiffnessProfile(2.0, 0.5, 2.0)
    params = ModelParams(law = Hookean(1.0), a_springs = a, η = 1.0, stiffness = prof)

    # stretch every spring uniformly to length 1.2 (Δ = 0.2) along x
    pos = [SA[1.2 * (i - 1), 0.0] for i in 1:N+1]
    u = collect(reinterpret(Float64, pos)); du = similar(u)
    spring_rhs!(du, u, params, 0.0)
    dn = reinterpret(SVector{2,Float64}, du)

    # end nodes feel one outer spring (k=0.5): |F| = 0.5*0.2 = 0.1
    @test isapprox(dn[1],   SA[ 0.1, 0.0]; atol = 1e-12)
    @test isapprox(dn[end], SA[-0.1, 0.0]; atol = 1e-12)
    # node 2: spring1 (k=0.5) pulls left, spring2 (k=1.5) pulls right -> +0.3-0.1 = +0.2
    @test isapprox(dn[2],   SA[ 0.2, 0.0]; atol = 1e-12)
    @test isapprox(dn[4],   SA[-0.2, 0.0]; atol = 1e-12)   # mirror of node 2
    # middle node 3: two equal inner springs (k=1.5) cancel
    @test isapprox(dn[3],   SA[ 0.0, 0.0]; atol = 1e-12)
end

@testset "uniform default matches the plain force law" begin
    # default (UniformStiffness) must reproduce law(ℓ,a) exactly
    N = 5
    pos = [SA[1.3 * (i - 1), 0.0] for i in 1:N+1]
    u = collect(reinterpret(Float64, pos)); du = similar(u); du2 = similar(u)
    p_default = ModelParams(law = Hookean(2.0), a_springs = fill(1.0, N), η = 1.0)
    spring_rhs!(du, u, p_default, 0.0)
    # a flat profile (kmax=kmin) over the whole chain == constant stiffness 2.0
    p_flat = ModelParams(law = Hookean(2.0), a_springs = fill(1.0, N), η = 1.0,
                         stiffness = LinearStiffnessProfile(2.0, 2.0, 1.0))
    spring_rhs!(du2, u, p_flat, 0.0)
    @test du ≈ du2
end

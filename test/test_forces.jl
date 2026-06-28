@testset "force laws" begin
    law = Hookean(2.0)
    @test law(1.0, 1.0) == 0.0     # at rest length -> no force
    @test law(3.0, 1.0) == 4.0     # stretched -> positive, k*(ℓ-a)
    @test law(0.5, 1.0) == -1.0    # compressed -> negative
end

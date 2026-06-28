using BiofilmSpringModel
using Test
using StaticArrays
using LinearAlgebra
using OrdinaryDiffEq

@testset "BiofilmSpringModel" begin
    include("test_forces.jl")
    include("test_adhesion.jl")
    include("test_bounds.jl")
    include("test_stiffness.jl")
    include("test_bending.jl")
    include("test_rhs.jl")
    include("test_substrate.jl")
    include("test_curved_substrate.jl")
    include("test_halfcircle.jl")
    include("test_initial_conditions.jl")
    include("test_integration.jl")
end

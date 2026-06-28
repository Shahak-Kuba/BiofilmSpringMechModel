# Building an ODEProblem from an initial chain, plus state <-> position helpers.

"""
    build_problem(positions, tspan, params) -> ODEProblem

`positions` is a vector of node coordinates (`SVector{2}` or 2-tuples/vectors).
The number of springs must equal `length(positions) - 1 == length(a_springs)`.
"""
function build_problem(positions, tspan, params::ModelParams)
    pos = SVector{2,Float64}.(positions)
    length(pos) ≥ 2 || throw(ArgumentError("need at least 2 nodes"))
    length(pos) - 1 == length(params.a_springs) ||
        throw(ArgumentError("a_springs must have length (#nodes - 1) = $(length(pos)-1)"))
    u0 = collect(reinterpret(Float64, pos))
    return ODEProblem(spring_rhs!, u0, tspan, params)
end

"""
    node_positions(u) -> Vector{SVector{2,Float64}}

Recover node coordinates from a flat state vector `u`.
"""
node_positions(u::AbstractVector{<:Real}) =
    collect(reinterpret(SVector{2,Float64}, u))

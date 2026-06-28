# Optional hard limits on where boundary nodes may travel. Implemented as
# unilateral constraints (like the substrate contact): a node sitting at a wall
# has the *outward* component of its velocity cancelled, so it cannot cross the
# wall but can still slide along it or move back inward. Toggle the feature by the
# type you pass to `ModelParams(; bounds = ...)`: `NoBounds()` (off, the default)
# or `XBounds(xmin, xmax)` (on).

abstract type PositionBounds end

"""No position bounds (default)."""
struct NoBounds <: PositionBounds end

"""
    XBounds(xmin, xmax)

Confine every boundary node to `xmin ≤ x ≤ xmax`. Acts as a pair of vertical
walls: a node that reaches a wall cannot move past it (its outward x-velocity is
cancelled), but may still slide vertically or move back inward.
"""
struct XBounds <: PositionBounds
    xmin::Float64
    xmax::Float64
    function XBounds(xmin, xmax)
        xmax > xmin || throw(ArgumentError("XBounds needs xmax > xmin"))
        new(Float64(xmin), Float64(xmax))
    end
end

# Apply the constraint to the nodal velocities `dnodes` (no-op when bounds off).
@inline apply_bounds!(dnodes, nodes, ::NoBounds) = nothing

function apply_bounds!(dnodes, nodes, b::XBounds)
    @inbounds for i in eachindex(nodes)
        x  = nodes[i][1]
        vx = dnodes[i][1]
        if (x ≤ b.xmin && vx < 0.0) || (x ≥ b.xmax && vx > 0.0)
            dnodes[i] = SA[0.0, dnodes[i][2]]   # cancel the wall-crossing x-velocity
        end
    end
    return nothing
end

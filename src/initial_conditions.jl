# Initial-condition generators. Two shapes are provided:
#
#   * flat        — a horizontal chain at constant height, sitting above the
#                   substrate;
#   * conforming  — a chain that follows the substrate's shape, offset a small
#                   vertical `gap` above it ("just above, same form").
#
# Nodes are distributed either by total **arclength** (preferred — gives equal
# segment lengths, ideal for uniform spring rest lengths) starting at `x_start`,
# or across an `xspan = (xmin, xmax)` (equal x spacing). Every generator verifies
# that no node starts below the substrate.

# Largest substrate height over [xlo, xhi] (0 for NoSubstrate).
function _max_height(substrate, xlo, xhi; n = 4001)
    substrate isa NoSubstrate && return 0.0
    m = -Inf
    for x in range(xlo, xhi; length = n)
        m = max(m, substrate_height(substrate, x))
    end
    return m
end

# Place `nsprings+1` nodes equally spaced in arclength along the curve
# `y = height(x)`, starting at `x_start`, for a total arclength `L`.
function _arclength_nodes(height, x_start::Real, L::Real, nsprings::Int; nsamp::Int = 20_000)
    # arclength ≥ horizontal extent, so sampling x over [x_start, x_start+L] is
    # guaranteed to cover a curve-arclength of at least L.
    xs = range(x_start, x_start + L; length = nsamp)
    s = Vector{Float64}(undef, nsamp)
    s[1] = 0.0
    yprev = height(xs[1])
    @inbounds for i in 2:nsamp
        yi = height(xs[i])
        s[i] = s[i-1] + hypot(xs[i] - xs[i-1], yi - yprev)
        yprev = yi
    end

    Δs = L / nsprings
    nodes = Vector{SVector{2,Float64}}(undef, nsprings + 1)
    for k in 0:nsprings
        target = min(k * Δs, s[end])
        j = searchsortedfirst(s, target)
        xq = if j <= 1
            xs[1]
        elseif j > nsamp
            xs[end]
        else
            s0, s1 = s[j-1], s[j]
            t = s1 == s0 ? 0.0 : (target - s0) / (s1 - s0)
            xs[j-1] + t * (xs[j] - xs[j-1])
        end
        nodes[k+1] = SA[xq, height(xq)]
    end
    return nodes
end

# Assert every node sits strictly above the substrate.
function _validate_above(substrate, nodes)
    substrate isa NoSubstrate && return nodes
    for (i, p) in enumerate(nodes)
        φ, _, _ = signed_distance(substrate, p)
        φ > 0 || error(
            "initial node $i at ($(p[1]), $(p[2])) is not above the substrate " *
            "(signed distance φ = $φ ≤ 0); increase `clearance`/`gap`.")
    end
    return nodes
end

# Resolve the x-interval [xlo, xhi] from either `arclength` (+ x_start) or `xspan`.
function _resolve_xspan(arclength, xspan, x_start)
    (arclength === nothing) ⊻ (xspan === nothing) ||
        throw(ArgumentError("provide exactly one of `arclength` or `xspan`"))
    if xspan !== nothing
        xlo, xhi = float(xspan[1]), float(xspan[2])
        xhi > xlo || throw(ArgumentError("xspan must have xmax > xmin"))
        return xlo, xhi
    else
        L = float(arclength)
        L > 0 || throw(ArgumentError("arclength must be positive"))
        return float(x_start), float(x_start) + L
    end
end

"""
    flat_initial_condition(substrate, nsprings; arclength=nothing, xspan=nothing,
                           height=nothing, clearance=1.0, x_start=0.0)

A horizontal chain of `nsprings+1` nodes at constant height, sitting above
`substrate`. The x-positions span a total `arclength` (preferred; equal to the
horizontal length for a flat chain) starting at `x_start`, **or** the interval
`xspan = (xmin, xmax)`. The height is `height` if given, otherwise the maximum
substrate height over the chain's x-range plus `clearance`.

Returns `Vector{SVector{2,Float64}}`, ready for [`simulate`](@ref) /
[`build_problem`](@ref).
"""
function flat_initial_condition(substrate, nsprings::Integer;
                                arclength = nothing, xspan = nothing,
                                height = nothing, clearance::Real = 1.0,
                                x_start::Real = 0.0)
    nsprings ≥ 1 || throw(ArgumentError("nsprings must be ≥ 1"))
    xlo, xhi = _resolve_xspan(arclength, xspan, x_start)
    h = height === nothing ? _max_height(substrate, xlo, xhi) + clearance : float(height)
    xs = range(xlo, xhi; length = nsprings + 1)
    nodes = [SA[x, h] for x in xs]
    return _validate_above(substrate, nodes)
end

"""
    conforming_initial_condition(substrate, nsprings; arclength=nothing,
                                 xspan=nothing, gap=0.1, x_start=0.0)

A chain that follows the shape of `substrate`, offset a vertical `gap` above it
(so it "sits just above" and takes the same form). Nodes are equally spaced in
**arclength** along the offset curve (preferred) for a total `arclength` starting
at `x_start`, **or** equally spaced in x across `xspan = (xmin, xmax)`.

Returns `Vector{SVector{2,Float64}}`.
"""
function conforming_initial_condition(substrate, nsprings::Integer;
                                      arclength = nothing, xspan = nothing,
                                      gap::Real = 0.1, x_start::Real = 0.0)
    substrate isa NoSubstrate &&
        throw(ArgumentError("conforming_initial_condition needs a real substrate"))
    nsprings ≥ 1 || throw(ArgumentError("nsprings must be ≥ 1"))
    gap > 0 || throw(ArgumentError("gap must be positive to stay above the substrate"))
    height(x) = substrate_height(substrate, x) + gap

    if xspan !== nothing
        xlo, xhi = _resolve_xspan(arclength, xspan, x_start)
        xs = range(xlo, xhi; length = nsprings + 1)
        nodes = [SA[x, height(x)] for x in xs]
    else
        arclength === nothing &&
            throw(ArgumentError("provide exactly one of `arclength` or `xspan`"))
        L = float(arclength)
        L > 0 || throw(ArgumentError("arclength must be positive"))
        nodes = _arclength_nodes(height, float(x_start), L, Int(nsprings))
    end
    return _validate_above(substrate, nodes)
end

"""
    segment_lengths(nodes) -> Vector{Float64}

Chord lengths of each spring in a chain of node positions. Pass these as
`a_springs` to start a chain stress-free at its initial geometry.
"""
function segment_lengths(nodes)
    pts = SVector{2,Float64}.(nodes)
    return [norm(pts[i+1] - pts[i]) for i in 1:length(pts)-1]
end

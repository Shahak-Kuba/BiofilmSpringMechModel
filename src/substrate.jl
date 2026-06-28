# Substrate interaction.
#
# A concrete `Substrate` provides `signed_distance(s, p) -> (φ, n̂, closest)`:
#   φ       : signed distance to the substrate, **positive above** (penetration
#             when φ < 0);
#   n̂       : outward unit normal at the closest point (points away from the
#             substrate, toward the chain);
#   closest : the closest point on the substrate to `p`.
#
# The generic `substrate_force` then assembles the normal-reaction penalty and
# the adhesion force from that triple, so new substrates (sine, piecewise, point
# cloud in M3) only need to implement `signed_distance`.

abstract type Substrate end

# ---------------------------------------------------------------------------
# No substrate
# ---------------------------------------------------------------------------

"""
    NoSubstrate()

Placeholder substrate that exerts no force. Used for spring-only simulations.
"""
struct NoSubstrate <: Substrate end

# ---------------------------------------------------------------------------
# Flat substrate  y = y0
# ---------------------------------------------------------------------------

"""
    FlatSubstrate(y0)

Horizontal substrate at height `y0`. The region `y > y0` is above (free).
"""
struct FlatSubstrate <: Substrate
    y0::Float64
end

@inline function signed_distance(s::FlatSubstrate, p::SVector{2,Float64})
    φ = p[2] - s.y0
    n̂ = SA[0.0, 1.0]
    closest = SA[p[1], s.y0]
    return (φ, n̂, closest)
end

# ---------------------------------------------------------------------------
# Function-graph substrates  y = g(x)  (closest point by 1D search)
# ---------------------------------------------------------------------------
#
# For a single-valued graph the exact signed distance is φ = (p - c)·n̂, where c
# is the closest point and n̂ the outward unit normal there (the upward normal of
# the graph). We locate c by a coarse global search over a window x ∈ px ± xspan
# followed by Newton refinement of the orthogonality condition
#   F(x) = (x - px) + (g(x) - py) g′(x) = 0   ⇔   (p - c) ⟂ tangent.

function _closest_on_graph(g, g′, p::SVector{2,Float64}, xspan::Float64;
                           nseed::Int = 64, newton_iters::Int = 40)
    px, py = p[1], p[2]
    lo, hi = px - xspan, px + xspan

    # Coarse global search to land in the basin of the global minimum.
    best_x = px
    best_D = Inf
    @inbounds for i in 0:nseed
        x = lo + (hi - lo) * (i / nseed)
        D = (px - x)^2 + (py - g(x))^2
        if D < best_D
            best_D = D
            best_x = x
        end
    end

    # Newton refinement of F(x) = 0 (g″ by central difference).
    x = best_x
    h = 1e-6
    @inbounds for _ in 1:newton_iters
        gx, gpx = g(x), g′(x)
        F = (x - px) + (gx - py) * gpx
        g″ = (g′(x + h) - g′(x - h)) / (2h)
        Fp = 1 + gpx^2 + (gx - py) * g″
        Fp == 0 && break
        xnew = clamp(x - F / Fp, lo, hi)
        Δ = abs(xnew - x)
        x = xnew
        Δ < 1e-14 && break
    end

    cx = x
    c = SA[cx, g(cx)]
    n = SA[-g′(cx), 1.0]
    n̂ = n / norm(n)
    φ = dot(p - c, n̂)          # exact signed distance: + above, - below
    return (φ, n̂, c)
end

"""
    SineSubstrate(A, k, phase, y0)

Sinusoidal substrate `y = y0 + A·sin(k·x + phase)`.
"""
struct SineSubstrate <: Substrate
    A::Float64
    k::Float64
    phase::Float64
    y0::Float64
    function SineSubstrate(A, k, phase, y0)
        k != 0 || throw(ArgumentError("SineSubstrate needs k ≠ 0 (use FlatSubstrate for k=0)"))
        new(Float64(A), Float64(k), Float64(phase), Float64(y0))
    end
end

@inline function signed_distance(s::SineSubstrate, p::SVector{2,Float64})
    g(x)  = s.y0 + s.A * sin(s.k * x + s.phase)
    g′(x) = s.A * s.k * cos(s.k * x + s.phase)
    xspan = 2π / abs(s.k)          # one wavelength either side
    return _closest_on_graph(g, g′, p, xspan)
end

"""
    FunctionSubstrate(g, g′; search_halfwidth=5.0)

Generic graph substrate `y = g(x)` with derivative `g′`. `search_halfwidth` must
exceed the largest expected horizontal offset between a node and its closest
substrate point. Useful for piecewise-smooth functions.
"""
struct FunctionSubstrate{G,GP} <: Substrate
    g::G
    g′::GP
    search_halfwidth::Float64
end
FunctionSubstrate(g, g′; search_halfwidth = 5.0) =
    FunctionSubstrate(g, g′, Float64(search_halfwidth))

@inline signed_distance(s::FunctionSubstrate, p::SVector{2,Float64}) =
    _closest_on_graph(s.g, s.g′, p, s.search_halfwidth)

# ---------------------------------------------------------------------------
# Polyline substrate  (array of discrete points / piecewise linear)
# ---------------------------------------------------------------------------

"""
    PolylineSubstrate(xs, ys)

Substrate defined by a polyline through the discrete points `(xs, ys)` (a
"piecewise linear" graph or a point cloud). `xs` should be increasing. The
closest point is found exactly per segment; the outward normal points upward.
"""
struct PolylineSubstrate <: Substrate
    xs::Vector{Float64}
    ys::Vector{Float64}
    function PolylineSubstrate(xs, ys)
        length(xs) == length(ys) || throw(ArgumentError("xs and ys must match in length"))
        length(xs) ≥ 2 || throw(ArgumentError("need ≥ 2 points to form a polyline"))
        new(collect(Float64, xs), collect(Float64, ys))
    end
end

@inline function _closest_on_segment(a::SVector{2,Float64}, b::SVector{2,Float64},
                                     p::SVector{2,Float64})
    ab = b - a
    denom = dot(ab, ab)
    t = denom > 0 ? clamp(dot(p - a, ab) / denom, 0.0, 1.0) : 0.0
    return a + t * ab
end

function signed_distance(s::PolylineSubstrate, p::SVector{2,Float64})
    best_c = SA[s.xs[1], s.ys[1]]
    best_d2 = Inf
    best_a = best_c
    best_b = best_c
    @inbounds for j in 1:length(s.xs)-1
        a = SA[s.xs[j], s.ys[j]]
        b = SA[s.xs[j+1], s.ys[j+1]]
        c = _closest_on_segment(a, b, p)
        d2 = dot(p - c, p - c)
        if d2 < best_d2
            best_d2 = d2
            best_c = c
            best_a = a
            best_b = b
        end
    end
    ab = best_b - best_a
    n = SA[-ab[2], ab[1]]
    n[2] < 0 && (n = -n)                 # make it point upward (outward)
    n̂ = n / norm(n)
    # Euclidean signed distance: magnitude is the true distance to the closest
    # point (exact even when it is a vertex), sign from which side of the
    # outward normal `p` lies on.
    Δ = p - best_c
    d = norm(Δ)
    φ = d * sign(dot(Δ, n̂))
    return (φ, n̂, best_c)
end

# ---------------------------------------------------------------------------
# Half-circle dip  (a semicircular notch of radius R, flat on either side)
# ---------------------------------------------------------------------------

"""
    HalfCircleDipSubstrate(R; center=(0.0, 0.0))

A flat surface at height `center[2]` containing a semicircular dip of radius `R`
centred horizontally at `center[1]`. The surface is

    y = center_y                              for |x - center_x| ≥ R   (flat),
    y = center_y - sqrt(R² - (x-center_x)²)   for |x - center_x| < R    (dip).

The dip is the lower semicircle of the circle centred at `center`; the solid lies
below this profile, and the open notch above it. The closest point is computed
geometrically (radial for the arc, clamped projection for the flats), which is
exact even though the arc has vertical tangents at its rim.

Note: the rim is a sharp corner, so the substrate force is non-smooth there. The
adaptive solver copes well at a moderate tolerance (`reltol = abstol ≈ 1e-6`);
substantially tighter tolerances can stall the stepper trying to resolve the
corner. The contact constraint itself keeps penetration small (~`1e-3` here).
"""
struct HalfCircleDipSubstrate <: Substrate
    R::Float64
    cx::Float64
    cy::Float64
    function HalfCircleDipSubstrate(R; center = (0.0, 0.0))
        R > 0 || throw(ArgumentError("radius R must be positive"))
        new(Float64(R), Float64(center[1]), Float64(center[2]))
    end
end

function signed_distance(s::HalfCircleDipSubstrate, p::SVector{2,Float64})
    O = SA[s.cx, s.cy]
    q = p - O                                    # work relative to the circle centre
    R = s.R

    best_c = SA[0.0, 0.0]
    best_d2 = Inf
    best_n = SA[0.0, 1.0]

    # Arc (lower semicircle): closest circle point is radial; valid only if it
    # lands on the lower half (y ≤ 0).
    nq = hypot(q[1], q[2])
    cand = nq > 0 ? (R / nq) * q : SA[0.0, -R]
    if cand[2] ≤ 0
        d2 = (q[1] - cand[1])^2 + (q[2] - cand[2])^2
        if d2 < best_d2
            best_d2 = d2
            best_c = cand
            best_n = nq > 0 ? -cand / R : SA[0.0, 1.0]   # points into the notch
        end
    end

    # Left flat ray (x ≤ -R) and right flat ray (x ≥ R): clamp the projection.
    for cx in (min(q[1], -R), max(q[1], R))
        c = SA[cx, 0.0]
        d2 = (q[1] - c[1])^2 + (q[2] - c[2])^2
        if d2 < best_d2
            best_d2 = d2
            best_c = c
            best_n = SA[0.0, 1.0]
        end
    end

    # If the closest point is a rim corner (±R, 0), the distance gradient is the
    # radial direction from that corner, not a face normal. Using it keeps n̂
    # continuous as a node passes over the sharp rim (otherwise the normal flips
    # between the flat and the wall, causing force chatter and solver stalls).
    Δq = q - best_c
    if abs(best_c[2]) < 1e-12 && abs(abs(best_c[1]) - R) < 1e-12
        dq = hypot(Δq[1], Δq[2])
        dq > 1e-12 && (best_n = Δq / dq)
    end

    c = best_c + O
    d = sqrt(best_d2)
    φ = d * (dot(Δq, best_n) ≥ 0 ? 1.0 : -1.0)
    return (φ, best_n, c)
end

# ---------------------------------------------------------------------------
# Generic substrate force (normal reaction + adhesion) from signed_distance
# ---------------------------------------------------------------------------

"""
    substrate_force(s, p, F_other, params) -> SVector{2,Float64}

Substrate contribution (adhesion + normal reaction) on a node at `p`, given the
sum `F_other` of all other forces on that node (springs).

Adhesion is `Fₐ = -A(d)·n̂` (toward the substrate; the nearest point lies along
the normal), where `A` is `params.adhesion` (an `AdhesionLaw`) and `d = max(φ,0)`
is the gap above the surface.

The normal reaction is a **contact constraint**, not a penalty:

  * above the surface (`φ > 0`): zero;
  * in contact (`φ ≤ 0`): the force that cancels the **inward** normal component
    of the total force `F_other + Fₐ`, i.e. `Fₙ = -min(0, (F_other+Fₐ)·n̂)·n̂`.

The reaction is unilateral — it only opposes motion *into* the surface, so a node
held by springs that pull it outward simply lifts off. While in contact the net
normal force is zero, so the node slides tangentially along the surface without
penetrating (no penalty stiffness, no penetration depth to tune).
"""
function substrate_force(s::Substrate, p::SVector{2,Float64},
                         F_other::SVector{2,Float64}, params)
    φ, n̂, _ = signed_distance(s, p)
    A = params.adhesion(max(φ, 0.0))                 # pluggable adhesion magnitude
    Fa = -A * n̂                                      # adhesion toward substrate
    if φ ≤ 0.0                                        # in contact
        fn = dot(F_other + Fa, n̂)                    # normal component of other forces
        fn < 0.0 && return Fa - fn * n̂               # cancel inward part (reaction)
    end
    return Fa
end

# No substrate: no contribution regardless of the other forces.
@inline substrate_force(::NoSubstrate, ::SVector{2,Float64},
                        ::SVector{2,Float64}, params) = zero(SVector{2,Float64})

# ---------------------------------------------------------------------------
# Substrate height y(x) — for plotting only (all substrates are graphs)
# ---------------------------------------------------------------------------

"""
    substrate_height(s, x) -> y

Height of the substrate graph at horizontal coordinate `x`. Defined for every
substrate except `NoSubstrate`; used to draw the surface.
"""
substrate_height(s::FlatSubstrate, x::Real) = s.y0
substrate_height(s::SineSubstrate, x::Real) = s.y0 + s.A * sin(s.k * x + s.phase)
substrate_height(s::FunctionSubstrate, x::Real) = s.g(x)

function substrate_height(s::HalfCircleDipSubstrate, x::Real)
    dx = x - s.cx
    abs(dx) ≥ s.R ? s.cy : s.cy - sqrt(s.R^2 - dx^2)
end

function substrate_height(s::PolylineSubstrate, x::Real)
    xs, ys = s.xs, s.ys
    x ≤ xs[1] && return ys[1]
    x ≥ xs[end] && return ys[end]
    j = searchsortedlast(xs, x)
    j ≥ length(xs) && return ys[end]
    t = (x - xs[j]) / (xs[j+1] - xs[j])
    return ys[j] * (1 - t) + ys[j+1] * t
end

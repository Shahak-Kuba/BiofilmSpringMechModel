# CairoMakie plotting for BiofilmSpringModel. All text and tick labels are
# rendered with the LaTeX engine (Computer Modern fonts via `theme_latexfonts`,
# LaTeX strings for labels/titles, and LaTeX-formatted tick labels).

# ---------------------------------------------------------------------------
# small helpers
# ---------------------------------------------------------------------------

# numbers -> LaTeX (math-mode) tick labels. Uses significant digits so closely
# spaced ticks stay distinct, and renders whole numbers without a trailing ".0".
function _fmtnum(v)
    abs(v) < 1e-12 && return "0"
    r = round(v; sigdigits = 3)
    (isinteger(r) && abs(r) < 1e6) ? string(Int(r)) : string(r)
end
_latexticks(vals) = [latexstring(_fmtnum(v)) for v in vals]

# plain text -> LaTeX (text-mode); pass LaTeXStrings through untouched.
# Empty -> plain "" (an empty LaTeXString trips a Makie font bug under the
# latexfonts theme).
_lstr(s::LaTeXString) = s
_lstr(s::AbstractString) = isempty(s) ? "" : latexstring("\\text{", s, "}")

_xcoords(nodes) = [p[1] for p in nodes]
_ycoords(nodes) = [p[2] for p in nodes]

# bounding box of all node positions over a whole solution
function _bounds(sol)
    xlo = ylo = Inf
    xhi = yhi = -Inf
    for u in sol.u
        for p in node_positions(u)
            xlo = min(xlo, p[1]); xhi = max(xhi, p[1])
            ylo = min(ylo, p[2]); yhi = max(yhi, p[2])
        end
    end
    return xlo, xhi, ylo, yhi
end

# draw the substrate surface (+ a translucent fill below) onto an axis
function _draw_substrate!(ax, substrate, xlo, xhi, yfloor; n = 400)
    substrate isa NoSubstrate && return
    xs = collect(range(xlo, xhi; length = n))
    ys = [substrate_height(substrate, x) for x in xs]
    band!(ax, xs, fill(yfloor, n), ys; color = (:saddlebrown, 0.12))
    lines!(ax, xs, ys; color = :saddlebrown, linewidth = 2,
           label = L"\text{substrate}")
    return
end

# overlay one chain configuration; highlight pinned (FIXED) ends
function _draw_chain!(ax, u, params; color = :steelblue, markersize = 8,
                     linewidth = 2.5, nodecolor = :black)
    nodes = node_positions(u)
    xs, ys = _xcoords(nodes), _ycoords(nodes)
    lines!(ax, xs, ys; color = color, linewidth = linewidth)
    scatter!(ax, xs, ys; color = nodecolor, markersize = markersize)
    params.left == FIXED &&
        scatter!(ax, [xs[1]], [ys[1]]; color = :firebrick, marker = :rect,
                 markersize = markersize + 4)
    params.right == FIXED &&
        scatter!(ax, [xs[end]], [ys[end]]; color = :firebrick, marker = :rect,
                 markersize = markersize + 4)
    return
end

# Tick locations at multiples of `step` covering [lo, hi] (so e.g. step 5 gives
# ..., -5, 0, 5, ...). Returns `nothing` when fewer than two ticks would land in
# range, so the caller can leave Makie's automatic ticks in place.
function _stepticks(lo, hi, step)
    t = (step * ceil(lo / step)):step:(step * floor(hi / step))
    length(t) ≥ 2 ? collect(float.(t)) : nothing
end

# drop tick values coinciding (within tolerance) with either limit
function _drop_limit_ticks(t, lo, hi)
    tol = 1e-9 * max(1.0, abs(lo), abs(hi))
    filter(v -> abs(v - lo) > tol && abs(v - hi) > tol, t)
end

# Set fixed-step ticks on an axis for the given limits; `:auto`/`nothing` (or a
# range too small for two ticks) leaves the automatic ticks untouched.
# `drop_x_limit_ticks` removes x-ticks that land exactly on the axis limits (they
# would sit on the shared edge of a horizontal stack and collide with the
# neighbour), e.g. the ±15 ticks when the limits are ±15.
function _apply_ticks!(ax, xmin, xmax, ymin, ymax, step;
                       drop_x_limit_ticks = false)
    (step === :auto || step === nothing) && return
    xt = _stepticks(xmin, xmax, step)
    if xt !== nothing
        drop_x_limit_ticks && (xt = _drop_limit_ticks(xt, xmin, xmax))
        !isempty(xt) && (ax.xticks = xt)
    end
    yt = _stepticks(ymin, ymax, step); yt !== nothing && (ax.yticks = yt)
    return
end

_check_tickstep(step) =
    (step === :auto || step === nothing || step > 0) ||
        throw(ArgumentError("tick_step must be a positive number or :auto"))

# common axis with LaTeX labels / ticks
function _axis(fig, pos; title = "", xlabel = L"x", ylabel = L"y")
    Axis(fig[pos...];
         title = _lstr(title), xlabel = xlabel, ylabel = ylabel,
         xtickformat = _latexticks, ytickformat = _latexticks,
         titlesize = 20, xlabelsize = 18, ylabelsize = 18)
end

# ---------------------------------------------------------------------------
# public functions
# ---------------------------------------------------------------------------

"""
    plot_chain(u, params; title="", size=(700,360), tick_step=5) -> Figure

Single snapshot of the chain (state vector `u`) and the substrate.

`tick_step` controls the axis ticks: a number (default `5`) places ticks at
multiples of that step (symmetric through 0), while `tick_step = :auto` uses
Makie's automatic ticks. A step too large for the plotted range falls back to
automatic.
"""
function plot_chain(u::AbstractVector{<:Real}, params::ModelParams;
                    title = "", size = (700, 360), tick_step = 5)
    _check_tickstep(tick_step)
    with_theme(theme_latexfonts()) do
        nodes = node_positions(u)
        xs, ys = _xcoords(nodes), _ycoords(nodes)
        xlo, xhi = extrema(xs); ylo, yhi = extrema(ys)
        padx = 0.05 * (xhi - xlo + 1); pady = 0.15 * (yhi - ylo + 1)
        yfloor = ylo - pady
        fig = Figure(; size = size)
        ax = _axis(fig, (1, 1); title = title)
        _draw_substrate!(ax, params.substrate, xlo - padx, xhi + padx, yfloor)
        _draw_chain!(ax, u, params)
        limits!(ax, xlo - padx, xhi + padx, yfloor, yhi + pady)
        _apply_ticks!(ax, xlo - padx, xhi + padx, yfloor, yhi + pady, tick_step)
        ax.aspect = DataAspect()
        fig
    end
end

"""
    plot_chain_stack(sol, params, indices; title="", layout=:vertical, size=nothing,
                     xLim=nothing, yLim=nothing, tick_step=5) -> Figure

Stacked snapshots of the chain at the given time `indices` into `sol` (one panel
per index), all sharing common axis limits so the panels are directly comparable.
Each panel is titled with its time `t`; the substrate is drawn in every panel.
`indices` is any iterable of integer indices into `sol.u`.

`layout = :vertical` (default) stacks the panels top-to-bottom with a shared
x-axis; `layout = :horizontal` places them side-by-side with a shared y-axis.
(With wide/shallow chains a horizontal stack becomes very wide — best for a few
panels or taller configurations; pass `size = (w, h)` to fix the size.)

By default the axis limits are set automatically from the data (and substrate).
`xLim` and `yLim` override them with a **symmetric** range built from a single
number: e.g. `xLim = 5` sets the x-limits to `[-5, 5]`, `yLim = 2` sets the
y-limits to `[-2, 2]`. They are independent — set either, both, or neither. The
override also drives the substrate extent and the panel aspect ratio, so the
geometry stays consistent.

`tick_step` controls the axis ticks: a number (default `5`) places ticks at
multiples of that step (symmetric through 0), while `tick_step = :auto` uses
Makie's automatic ticks. A step too large for the plotted range falls back to
automatic.

In a `:horizontal` stack the panels touch edge-to-edge, so an x-tick sitting
exactly on a panel's limit overlaps with the neighbouring panel's tick across the
shared boundary. `trim_edge_ticks = true` (default) drops the x-ticks that land on
the limits, uniformly on every panel — e.g. with `xLim = 15` and `tick_step = 5`
the `±15` ticks are removed, leaving `[-10, -5, 0, 5, 10]` on each panel. Set it
to `false` to keep all ticks. It has no effect on `:vertical` stacks (whose x-axis
is drawn only once) or when `tick_step = :auto`.
"""
function plot_chain_stack(sol, params::ModelParams, indices; title = "",
                          layout::Symbol = :vertical, size = nothing,
                          xLim = nothing, yLim = nothing, tick_step = 5,
                          trim_edge_ticks = true)
    layout in (:vertical, :horizontal) ||
        throw(ArgumentError("layout must be :vertical or :horizontal"))
    (xLim === nothing || xLim > 0) ||
        throw(ArgumentError("xLim must be a positive number (limits become [-xLim, xLim])"))
    (yLim === nothing || yLim > 0) ||
        throw(ArgumentError("yLim must be a positive number (limits become [-yLim, yLim])"))
    _check_tickstep(tick_step)
    with_theme(theme_latexfonts()) do
        idxs = collect(indices)
        m = length(idxs)
        m ≥ 1 || throw(ArgumentError("need at least one time index"))
        vertical = layout === :vertical

        # Common bounds over the selected frames, widened to include the
        # substrate profile so it is visible in every panel.
        xlo = ylo = Inf
        xhi = yhi = -Inf
        for i in idxs
            for p in node_positions(sol.u[i])
                xlo = min(xlo, p[1]); xhi = max(xhi, p[1])
                ylo = min(ylo, p[2]); yhi = max(yhi, p[2])
            end
        end
        if !(params.substrate isa NoSubstrate)
            for x in range(xlo, xhi; length = 200)
                h = substrate_height(params.substrate, x)
                ylo = min(ylo, h); yhi = max(yhi, h)
            end
        end
        padx = 0.05 * (xhi - xlo + 1); pady = 0.12 * (yhi - ylo + 1)

        # Final axis limits: a symmetric override [-lim, lim] when xLim / yLim are
        # given, otherwise the padded data bounds (the previous behaviour). The
        # x/y overrides are independent.
        xmin = xLim === nothing ? xlo - padx : -float(xLim)
        xmax = xLim === nothing ? xhi + padx :  float(xLim)
        ymin = yLim === nothing ? ylo - pady : -float(yLim)
        ymax = yLim === nothing ? yhi + pady :  float(yLim)
        ar = (xmax - xmin) / (ymax - ymin)               # displayed width:height

        # Placeholder size; `resize_to_layout!` sets the free dimension to fit.
        fig = Figure(; size = something(size, vertical ? (720, 400) : (720, 260)))
        if title != ""
            vertical ? Label(fig[0, 1], _lstr(title); fontsize = 20) :
                       Label(fig[0, 1:m], _lstr(title); fontsize = 20)
        end

        axes = Axis[]
        for (k, i) in enumerate(idxs)
            pos = vertical ? (k, 1) : (1, k)
            ax = _axis(fig, pos;
                       title = latexstring("t = ", _fmtnum(sol.t[i])),
                       xlabel = vertical ? (k == m ? L"x" : "") : L"x",
                       ylabel = vertical ? L"y" : (k == 1 ? L"y" : ""))
            _draw_substrate!(ax, params.substrate, xmin, xmax, ymin)
            _draw_chain!(ax, sol.u[i], params)
            limits!(ax, xmin, xmax, ymin, ymax)
            # In a horizontal stack, drop x-ticks sitting on the panel limits so
            # they don't collide with the neighbour across the shared edge.
            _apply_ticks!(ax, xmin, xmax, ymin, ymax, tick_step;
                          drop_x_limit_ticks = !vertical && trim_edge_ticks)
            ax.aspect = DataAspect()
            if vertical
                k < m && hidexdecorations!(ax; grid = false)
            else
                k > 1 && hideydecorations!(ax; grid = false)
            end
            push!(axes, ax)
        end

        # Size each panel to the data aspect, then shrink the figure to fit so the
        # panels stack snugly (rows for vertical, columns for horizontal).
        if vertical
            linkxaxes!(axes...)
            rowgap!(fig.layout, 6)
            for r in 1:m
                rowsize!(fig.layout, r, Aspect(1, 1 / ar))
            end
        else
            linkyaxes!(axes...)
            colgap!(fig.layout, 6)
            for c in 1:m
                colsize!(fig.layout, c, Aspect(1, ar))
            end
        end
        size === nothing && resize_to_layout!(fig)
        fig
    end
end

"""
    plot_evolution(sol, params; nframes=8, title="", size=(760,380)) -> Figure

Static overlay of `nframes` configurations sampled from the solution, coloured
from early (dark) to late (bright) time, with a time colour bar.
"""
function plot_evolution(sol, params::ModelParams; nframes = 8, title = "",
                        size = (760, 380))
    with_theme(theme_latexfonts()) do
        idxs = unique(round.(Int, range(1, length(sol.u);
                                        length = min(nframes, length(sol.u)))))
        xlo, xhi, ylo, yhi = _bounds(sol)
        padx = 0.05 * (xhi - xlo + 1); pady = 0.15 * (yhi - ylo + 1)
        yfloor = ylo - pady
        fig = Figure(; size = size)
        ax = _axis(fig, (1, 1); title = title)
        _draw_substrate!(ax, params.substrate, xlo - padx, xhi + padx, yfloor)
        cmap = cgrad(:viridis)
        for (k, i) in enumerate(idxs)
            frac = length(idxs) == 1 ? 1.0 : (k - 1) / (length(idxs) - 1)
            nodes = node_positions(sol.u[i])
            lines!(ax, _xcoords(nodes), _ycoords(nodes); color = cmap[frac],
                   linewidth = 2)
            scatter!(ax, _xcoords(nodes), _ycoords(nodes); color = cmap[frac],
                     markersize = 5)
        end
        limits!(ax, xlo - padx, xhi + padx, yfloor, yhi + pady)
        ax.aspect = DataAspect()
        Colorbar(fig[1, 2]; colormap = :viridis,
                 limits = (sol.t[1], sol.t[end]), label = L"t",
                 tickformat = _latexticks, labelsize = 18)
        fig
    end
end

"""
    animate_evolution(sol, params, filename; fps=20, nframes=120, title="",
                      size=(700,360)) -> filename

Write a GIF of the time evolution to `filename`. Axis limits are fixed across
the animation; the title shows the current time `t`.
"""
function animate_evolution(sol, params::ModelParams, filename::AbstractString;
                           fps = 20, nframes = 120, title = "", size = (700, 360))
    with_theme(theme_latexfonts()) do
        frames = unique(round.(Int, range(1, length(sol.u);
                                          length = min(nframes, length(sol.u)))))
        xlo, xhi, ylo, yhi = _bounds(sol)
        padx = 0.05 * (xhi - xlo + 1); pady = 0.15 * (yhi - ylo + 1)
        yfloor = ylo - pady
        fig = Figure(; size = size)
        ax = _axis(fig, (1, 1))
        _draw_substrate!(ax, params.substrate, xlo - padx, xhi + padx, yfloor)
        limits!(ax, xlo - padx, xhi + padx, yfloor, yhi + pady)
        ax.aspect = DataAspect()

        nodes0 = node_positions(sol.u[frames[1]])
        px = Observable(_xcoords(nodes0))
        py = Observable(_ycoords(nodes0))
        lines!(ax, px, py; color = :steelblue, linewidth = 2.5)
        scatter!(ax, px, py; color = :black, markersize = 8)
        pre = title == "" ? "" : string(title, ",\\ ")

        record(fig, filename, frames; framerate = fps) do i
            nodes = node_positions(sol.u[i])
            px[] = _xcoords(nodes); py[] = _ycoords(nodes)
            ax.title = latexstring("\\text{", pre, "} t = ", _fmtnum(sol.t[i]))
        end
        filename
    end
end

"""
    plot_diagnostics(sol, params; title="", size=(700,560)) -> Figure

Three stacked panels vs. time: spring energy, chain length, and the force
residual `max_i ‖dr_i/dt‖` (log scale).
"""
function plot_diagnostics(sol, params::ModelParams; title = "", size = (700, 560))
    with_theme(theme_latexfonts()) do
        ts = sol.t
        E = [spring_energy(u, params) for u in sol.u]
        L = [chain_length(u) for u in sol.u]
        R = [max(force_residual(u, params), 1e-16) for u in sol.u]

        fig = Figure(; size = size)
        ax1 = _axis(fig, (1, 1); title = title, xlabel = "", ylabel = L"E_{\mathrm{spring}}")
        ax2 = _axis(fig, (2, 1); xlabel = "", ylabel = L"L_{\mathrm{chain}}")
        ax3 = Axis(fig[3, 1]; xlabel = L"t",
                   ylabel = L"\max_i \, |\dot{r}_i|",
                   yscale = log10, xtickformat = _latexticks,
                   ytickformat = _latexticks, xlabelsize = 18, ylabelsize = 18)
        lines!(ax1, ts, E; color = :seagreen, linewidth = 2)
        lines!(ax2, ts, L; color = :darkorange, linewidth = 2)
        lines!(ax3, ts, R; color = :firebrick, linewidth = 2)
        linkxaxes!(ax1, ax2, ax3)
        hidexdecorations!(ax1; grid = false)
        hidexdecorations!(ax2; grid = false)
        fig
    end
end

using JLD2, DataFrames, CairoMakie, Printf

"""
    scan_and_save_orbits(Es, p; nmax=3, file=..., kwargs...)

Runs the existing `scan_periodic_orbits` over the energy shells `Es`, integrates every
periodic orbit found for exactly one period T, stores the (x, y) path in a new column
`xy`, and saves the table with `jldsave`. kwargs go to `scan_periodic_orbits`.
"""
function scan_and_save_orbits(Es, p; nmax=3,
                              file=joinpath(DATA_DIR, "po_one_period.jld2"), kwargs...)
    scan   = scan_periodic_orbits(Es, p; nmax, kwargs...)
    orbits = scan.orbits
    orbits.xy = map(eachrow(orbits)) do o
        u0 = lift(o.v, o.E, p)
        u0 === nothing && return Point2f[]
        traj, _, _ = get_traj(u0, o.T; p)
        Point2f.(getindex.(traj, 1), getindex.(traj, 2))
    end
    mkpath(dirname(file))
    jldsave(file; orbits, Es, p)
    return orbits
end


"""
    config_shells(orbits; by=:prime, groups=[1,2,3], nE=10, ...)

Three square panels side by side (one per value in `groups` of column `by`), each showing
the saved one-period orbits at `nE` energy shells, coloured by E (shared colour bar).
"""
function config_shells(orbits; by=:prime, groups=[1, 2, 3], nE=10,
                       style=:presentation, size=(1600, 560), cmap=:viridis,
                       linewidth=2.2, fontsize=26, save_fig=false,
                       file=joinpath(FIG_DIR, "config_shells"))   # no extension
    set_style!(style)
    Erange = extrema(orbits.E)

    f = Figure(; size, fontsize)
    axs = Axis[]
    for (j, g) in enumerate(groups)
        sub = filter(r -> r[by] == g && !isempty(r.xy), orbits)
        ax  = Axis(f[1, j]; title="$by = $g", xlabel=L"x", ylabel=L"y",
                   aspect=AxisAspect(1))
        push!(axs, ax)
        nrow(sub) == 0 && continue

        Es   = sort(unique(sub.E))                                   # shells with orbits
        Esel = Es[unique(round.(Int, range(1, length(Es), length=min(nE, length(Es)))))]
        for o in eachrow(sub)
            o.E in Esel || continue
            lines!(ax, o.xy; color=fill(o.E, length(o.xy)), colormap=cmap,
                   colorrange=Erange, linewidth)
        end
    end
    linkaxes!(axs...)
    Colorbar(f[1, length(groups) + 1]; colormap=cmap, limits=Erange, label=L"E")
    resize_to_layout!(f)

    if save_fig
        mkpath(dirname(file))
        save(file * ".pdf", f)                    # vector: LaTeX/Beamer
        save(file * ".svg", f)                    # vector: LibreOffice Impress
        save(file * ".png", f; px_per_unit=3)     # raster fallback, ~4800 px wide
    end
    return (; f, axs)
end

# ---------------------------------------------------------------------------
# usage
# ---------------------------------------------------------------------------
Es     = collect(range(0.5, -0.166, length=10))         # the 10 shells
orbits = scan_and_save_orbits(Es, (1.0,1.0,1.0); nmax=3, nx=10, np=10)

#later, without recomputing:
# orbits = JLD2.load(joinpath(DATA_DIR, "po_one_period.jld2"), "orbits")

cs = config_shells(orbits; by=:prime, groups=[1, 2, 3], save_fig=true)
display(cs.f)
#
# Beamer:  \includegraphics[width=\textwidth]{config_shells.pdf}

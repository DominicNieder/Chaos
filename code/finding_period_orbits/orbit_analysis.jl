include("monodromy_method.jl")


# ==========================================================================================
#    perparing presentation: Understanding the study of phase space ->  section scan
# ==========================================================================================
const SAVE_DATA_DIR_MONODROMY  = joinpath(@__DIR__, "../../data/henon-heiles/presentation/monodromy/")

mkpath(SAVE_DATA_DIR_MONODROMY)


# ==================================================
#   surface of section: Scan through the energies 
# ==================================================


sol = ABC_energy_trace(;nup=5000,ndown=1000)
orb  = sol.all_ABC


orb.v[obr.E in [0.05, 0.08, 0.1, 0.13, 0.15]]



orbits = append_monodrome(orb)

# I need to get the data of graphs



function save_eigenvalue_data_as_json(orbits, save_dir)
    mkpath(save_dir)
    graphs_data = graphs(orbits; save_as_svg=false)

    for (label, graph) in zip(
        ("A", "B", "C"),
        (graphs_data.A, graphs_data.B, graphs_data.C),
    )
        # ---------------- eigenvalues (unchanged) ----------------
        data = graph.data
        eigs = data.eigs
        d = Dict(
            "meta" => Dict("title" => "orbit $label"),
            "plot" => Dict(
                "type" => "scatter",
                "xlabel" => "E",
                "ylabel" => "Re(λ) and Im(λ)",
                "title" => "orbit $label",
            ),
            "series" => [
                Dict("label" => "real1", "x" => data.Es, "y" => real.(first.(eigs))),
                Dict("label" => "imag1", "x" => data.Es, "y" => imag.(first.(eigs))),
                Dict("label" => "real2", "x" => data.Es, "y" => real.(last.(eigs))),
                Dict("label" => "imag2", "x" => data.Es, "y" => imag.(last.(eigs))),
            ],
        )
        open(joinpath(save_dir, "orbit_$(label)_eigs.json"), "w") do io
            JSON3.pretty(io, d)
        end

        # ---------------- Lyapunov exponent ----------------
        sub = sort(filter(o -> o.str == label && o.check, orbits), :E)
        Es  = sub.E
        αT  = [get_lyapunov(eigvals(M), T) for (M, T) in zip(sub.M, sub.T)]  # |α|T = log max|λ|
        λ   = αT ./ sub.T                                                   # per unit time

        dly = Dict(
            "meta" => Dict("title" => "orbit $label — Lyapunov exponent"),
            "plot" => Dict(
                "type" => "scatter",
                "xlabel" => "E",
                "ylabel" => "λ",
                "title" => "orbit $label",
            ),
            "series" => [
                Dict("label" => "alphaT", "x" => Es, "y" => αT),
                Dict("label" => "lambda", "x" => Es, "y" => λ),
            ],
        )
        open(joinpath(save_dir, "orbit_$(label)_lyapunov.json"), "w") do io
            JSON3.pretty(io, dly)
        end
    end
end

function plot_lyapunov_stacked(orbits; labels = ("A", "B", "C"),
                               colors = Dict("A" => "#e07a7a", "B" => "#3f86c6", "C" => "#d4ad55"),
                               per_time = true, fsize = (1000, 1100), save_path = nothing)
    fig  = Figure(size = fsize)
    axes = Axis[]

    for (i, label) in enumerate(labels)
        sub = sort(filter(o -> o.str == label && o.check, orbits), :E)
        αT  = [get_lyapunov(eigvals(M), T) for (M, T) in zip(sub.M, sub.T)]
        y   = per_time ? αT ./ sub.T : αT
        ok  = isfinite.(sub.E) .& isfinite.(y)

        ax = Axis(fig[i, 1];
                  title  = "orbit $label",
                  ylabel = per_time ? L"\alpha" : L"|\alpha|T",
                  xlabel = i == length(labels) ? "E" : "")
        hlines!(ax, [0.0]; color = :gray, linestyle = :dash)
        lines!(ax, sub.E[ok], y[ok]; color = colors[label], linewidth = 2)
        i < length(labels) && hidexdecorations!(ax; grid = false)
        push!(axes, ax)
    end

    linkxaxes!(axes...)
    rowgap!(fig.layout, 10)
    save_path === nothing || save(save_path, fig)
    return fig
end

fig = plot_lyapunov_stacked(orbits;
        save_path = joinpath(SAVE_DATA_DIR_MONODROMY, "lyapunov_ABC.png"))
display(fig)

save_eigenvalue_data_as_json(orbits, SAVE_DATA_DIR_MONODROMY)
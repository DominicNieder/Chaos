include("monodromy_method.jl")


# ==========================================================================================
#    perparing presentation: Understanding the study of phase space ->  section scan
# ==========================================================================================
const SAVE_DATA_DIR_MONODROMY  = joinpath(@__DIR__, "../../data/henon-heiles/presentation/monodromy/")

mkpath(SAVE_DATA_DIR_MONODROMY)


# ==================================================
#   surface of section: Scan through the energies 
# ==================================================

D_3_SET = {
    
}

sol = ABC_energy_trace(;nup=5000,ndown=1000)
orb  = sol.all_ABC

orbits = append_monodrome(orb)

# I need to get the data of graphs
display(g.A.fλ)


function save_eigenvalue_data_as_json(orbits, save_dir)
    mkpath(save_dir)
    graphs_data = graphs(orbits; save_as_svg=false)

    for (label, graph) in zip(
        ("A", "B", "C"),
        (graphs_data.A, graphs_data.B, graphs_data.C),
    )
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

        path = joinpath(save_dir, "orbit_$(label)_eigs.json")
        open(path, "w") do io
            JSON3.pretty(io, d)
        end
    end
end

save_eigenvalue_data_as_json(orbits, SAVE_DATA_DIR_MONODROMY)
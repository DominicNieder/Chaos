include("monodromy_method.jl")


# ==========================================================================================
#    perparing presentation: Understanding the study of phase space ->  section scan
# ==========================================================================================
const SAVE_DATA_DIR_MONODROMY  = joinpath(@__DIR__, "../../data/henon-heiles/presentation/monodromy/")

mkpath(SAVE_DATA_DIR_MONODROMY)


# ==================================================
#   surface of section: Scan through the energies 
# ==================================================


sol = ABC_energy_trace(;nup=1000,ndown=1000)
orb  = sol.all_ABC

orbits = append_monodrome(orb)

# I need to get the data of graphs

G = graphs(orbits, save_as_svg = true)
display(G.fC.fΘ)


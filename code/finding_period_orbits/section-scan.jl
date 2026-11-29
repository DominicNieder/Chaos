include("monodromy_method.jl")


# ==========================================================================================
#    perparing presentation: Understanding the study of phase space ->  section scan
# ==========================================================================================
const SAVE_DATA_DIR_SCAN  = joinpath(@__DIR__, "../../data/henon-heiles/presentation/poincare-scan/")

mkpath(SAVE_DATA_DIR_SCAN)


# ==================================================
#   surface of section: Scan through the energies 
# ==================================================

nup = 4000
ndown = 1000
sol = ABC_energy_trace(;nup=nup,ndown=ndown)
orb  = sol.all_ABC
orbits = append_monodrome(orb)

G = graphs(orbits, save_as_svg = false)
display(G.fC.fTr)




Es = unique(orb.E)[1:20:end]     # orb is already sorted by E
println(length(Es))
bg = background_trajectories(orbits, Es, nseeds=8, ncross= 1000)

scan_dir = joinpath(@__DIR__, "../../data/henon-heiles/presentation/poincare-scan/scan1/")
mkpath(scan_dir)
save_orbits_json(orbits, joinpath(scan_dir, "scan.json"))
save_background_chunks(bg, joinpath(scan_dir, "background"); format = :bin, box = (-0.51, 1.01, -0.58, 0.58))

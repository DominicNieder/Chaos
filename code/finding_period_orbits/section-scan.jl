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

nhigh  = Int(nup/400)
nlow   = Int(ndown/100)
Es = vcat(unique(orb.E)[1:nhigh:nup+nhigh], unique(orb.E)[nup+nhigh:nlow:end])      # orb is already sorted by E
bg = background_trajectories(orb, Es, nseeds=5, ncross= 1000)
path  = joinpath(SAVE_DATA_DIR_SCAN, "bg1")

save_background_chunks(bg, path; format = :bin, box = nothing)
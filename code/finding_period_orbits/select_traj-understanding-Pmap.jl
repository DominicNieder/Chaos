include("monodromy_method.jl")


# ==========================================================================================
#    perparing presentation: Understanding the study of phase space ->  surface of section
# ==========================================================================================
const SAVE_DATA_DIR_TRAJ   = joinpath(@__DIR__, "../../data/henon-heiles/presentation/poincare-map/traj/")
const SAVE_DATA_DIR_SEC   = joinpath(@__DIR__, "../../data/henon-heiles/presentation/poincare-map/map/")




# E= 0.1342
# trajectories chosen: chaotic, regular
E= 0.1342
p= (1.0,1.0,1.0)
sec_bound = boundary(E,p)



const SAVE_DATA_DIR_TRAJ   = joinpath(@__DIR__, "../../data/henon-heiles/presentation/1trajectory/")
const SAVE_DATA_DIR_SEC   = joinpath(@__DIR__, "../../data/henon-heiles/presentation/poincare-map/map/")




# E= 0.1342
E= 0.1342
p= (1.0,1.0,1.0)
sec_bound = boundary(E,p)


# ===========================
#    first two trajectories chosen: chaotic, regular
# ===========================

# save data @
save_dir_2traj      = joinpath(@__DIR__, "../../data/henon-heiles/presentation/1trajectory/")
pathchaotic         = joinpath(save_dir_2traj, "chaotic_short")
pathreg             = joinpath(save_dir_2traj, "regular_short")

# chaotic
vchaotic = [-0.1, 0.0]
uchaotic = lift(vchaotic,E,p)
tchaotic = 500
# regular
vreg = [0.312, 0.0]
ureg = lift(vreg,E,p)
treg = 500

# trajectories
solchaotic = get_traj_and_map(uchaotic, tchaotic; dt=0.01)
solreg = get_traj_and_map(ureg, treg; dt=0.01)

#saving
save_trajectory_data(solchaotic, pathchaotic; format=:json)
save_trajectory_data(solreg, pathreg; format=:json)



# ======================================================
#    3D trajectories  -  complexity  -  to poincare map
# ======================================================

# Note: ti = 500 (if not chaotic && not poincaré section) 
# chaotic
v1 = [-0.1, 0.0]
u1 = lift(v1,E,p)
t1 = 100000
# regular
v2 = [0.312, 0.0]
u2 = lift(v2,E,p)
t2 = 500

# others for surface of section and showing complexity of trajectory space
v3 = [-0.025, 0.25]
u3 = lift(v3,E,p)
t3 = 500

v4 = [-0.13, 0.22]
u4 = lift(v4,E,p)
t4 = 500

v5 = [0.36, -0.16]
u5 = lift(v5,E,p)
t5 = 500

v6 = [0.1, 0.0]
u6 = lift(v6,E,p)
t6 = 500

v7 = [0.01, -0.25]
u7 = lift(v7,E,p)
t7 = 500

v8 = [-0.38, 0.1]
u8 = lift(v8,E,p)
t8 = 500


sol1 = get_traj_and_map(u1, t1; dt=0.01)
sol2 = get_traj_and_map(u2, t2; dt=0.01)
sol3 = get_traj_and_map(u3, t4; dt=0.01)
sol4 = get_traj_and_map(u4, t4; dt=0.01)
sol5 = get_traj_and_map(u5, t5; dt=0.01)
sol6 = get_traj_and_map(u6, t6; dt=0.01)
sol7 = get_traj_and_map(u7, t7; dt=0.01)
sol8 = get_traj_and_map(u8, t8; dt=0.01)


# chaecking section trajectory
py1  = sol1.sec_py
y1   = sol1.sec_y
py2  = sol2.sec_py
y2   = sol2.sec_y
py3  = sol3.sec_py
y3   = sol3.sec_y
py4  = sol4.sec_py
y4   = sol4.sec_y
py5  = sol5.sec_py
y5   = sol5.sec_y
py6  = sol6.sec_py
y6   = sol6.sec_y
py7  = sol7.sec_py
y7   = sol7.sec_y
py8  = sol8.sec_py
y8   = sol8.sec_y


set_style!(:dark)
fsec = Figure(size=(700,700))
axsec= Axis(fsec[1,1])
scatter!(axsec,sec_bound, color=INK)
# scatter!(axsec, y1, py1, label="chaotic", color=pick_color(1))
# scatter!(axsec, y2, py2, label="regular", color=pick_color(2))
# scatter!(axsec, y3, py3, label="-", color=pick_color(3))
scatter!(axsec, y4, py4, label="-", color=pick_color(4))
# scatter!(axsec, y5, py5, label="-", color=pick_color(5))
# scatter!(axsec, y6, py6, label="-", color=pick_color(6))
# scatter!(axsec, y7, py7, label="-", color=pick_color(7))
# scatter!(axsec, y8, py8, label="-", color=pick_color(8))

display(fsec)


# trajectories
path1 = joinpath(SAVE_DATA_DIR_TRAJ, "1")
path2 = joinpath(SAVE_DATA_DIR_TRAJ, "2")
path3 = joinpath(SAVE_DATA_DIR_TRAJ, "3")
path4 = joinpath(SAVE_DATA_DIR_TRAJ, "4")
path5 = joinpath(SAVE_DATA_DIR_TRAJ, "5")
path6 = joinpath(SAVE_DATA_DIR_TRAJ, "6")
path7 = joinpath(SAVE_DATA_DIR_TRAJ, "7")
path8 = joinpath(SAVE_DATA_DIR_TRAJ, "8")

save_trajectory_data(sol1, path1; format=:json)
save_trajectory_data(sol2, path2; format=:json)
save_trajectory_data(sol3, path3; format=:json)
save_trajectory_data(sol4, path4; format=:json)
save_trajectory_data(sol5, path5; format=:json)
save_trajectory_data(sol6, path6; format=:json)
save_trajectory_data(sol7, path7; format=:json)
save_trajectory_data(sol8, path8; format=:json)

sec_path1 = joinpath(SAVE_DATA_DIR_SEC, "1")
sec_path2 = joinpath(SAVE_DATA_DIR_SEC, "2")
sec_path3 = joinpath(SAVE_DATA_DIR_SEC, "3")
sec_path4 = joinpath(SAVE_DATA_DIR_SEC, "4")
sec_path5 = joinpath(SAVE_DATA_DIR_SEC, "5")
sec_path6 = joinpath(SAVE_DATA_DIR_SEC, "6")
sec_path7 = joinpath(SAVE_DATA_DIR_SEC, "7")
sec_path8 = joinpath(SAVE_DATA_DIR_SEC, "8")

save_section_trajectory_data(sol1, sec_path1; format=:json)
save_section_trajectory_data(sol2, sec_path2; format=:json)
save_section_trajectory_data(sol3, sec_path3; format=:json)
save_section_trajectory_data(sol4, sec_path4; format=:json)
save_section_trajectory_data(sol5, sec_path5; format=:json)
save_section_trajectory_data(sol6, sec_path6; format=:json)
save_section_trajectory_data(sol7, sec_path7; format=:json)
save_section_trajectory_data(sol8, sec_path8; format=:json)



# one 3D trajectory, that x, y, px -> Pmap (show up to intersection 3) for all 

save_data_pmap_sec   = joinpath(@__DIR__, "../../data/henon-heiles/presentation/poincare-map/detail/sec/")
save_data_pmap_traj   = joinpath(@__DIR__, "../../data/henon-heiles/presentation/poincare-map/detail/map/")


tmax1 = sol1.sec_t[4]
tmax2 = sol2.sec_t[4]
tmax3 = sol3.sec_t[4]
tmax4 = sol4.sec_t[4]
tmax5 = sol5.sec_t[4]
tmax6 = sol6.sec_t[4]
tmax7 = sol7.sec_t[4]
tmax8 = sol8.sec_t[4]

get_int_time(t;fraction=2/7)  = t+ fraction*t

phi1 = get_traj_and_map(u1, get_int_time(tmax1); dt=0.01)
phi2 = get_traj_and_map(u2, get_int_time(tmax2); dt=0.01)
phi3 = get_traj_and_map(u3, get_int_time(tmax3); dt=0.01)
phi4 = get_traj_and_map(u4, get_int_time(tmax4); dt=0.01)
phi5 = get_traj_and_map(u5, get_int_time(tmax5); dt=0.01)
phi6 = get_traj_and_map(u6, get_int_time(tmax6); dt=0.01)
phi7 = get_traj_and_map(u7, get_int_time(tmax7); dt=0.01)
phi8 = get_traj_and_map(u8, get_int_time(tmax8); dt=0.01)



traj_path1 = joinpath(save_data_pmap_traj, "1")
traj_path2 = joinpath(save_data_pmap_traj, "2")
traj_path3 = joinpath(save_data_pmap_traj, "3")
traj_path4 = joinpath(save_data_pmap_traj, "4")
traj_path5 = joinpath(save_data_pmap_traj, "5")
traj_path6 = joinpath(save_data_pmap_traj, "6")
traj_path7 = joinpath(save_data_pmap_traj, "7")
traj_path8 = joinpath(save_data_pmap_traj, "8")

save_trajectory_data(phi1, traj_path1; format=:json)
save_trajectory_data(phi2, traj_path2; format=:json)
save_trajectory_data(phi3, traj_path3; format=:json)
save_trajectory_data(phi4, traj_path4; format=:json)
save_trajectory_data(phi5, traj_path5; format=:json)
save_trajectory_data(phi6, traj_path6; format=:json)
save_trajectory_data(phi7, traj_path7; format=:json)
save_trajectory_data(phi8, traj_path8; format=:json)

sec_path1 = joinpath(save_data_pmap_sec, "1")
sec_path2 = joinpath(save_data_pmap_sec, "2")
sec_path3 = joinpath(save_data_pmap_sec, "3")
sec_path4 = joinpath(save_data_pmap_sec, "4")
sec_path5 = joinpath(save_data_pmap_sec, "5")
sec_path6 = joinpath(save_data_pmap_sec, "6")
sec_path7 = joinpath(save_data_pmap_sec, "7")
sec_path8 = joinpath(save_data_pmap_sec, "8")

save_section_trajectory_data(sol1, sec_path1; format=:json)
save_section_trajectory_data(sol2, sec_path2; format=:json)
save_section_trajectory_data(sol3, sec_path3; format=:json)
save_section_trajectory_data(sol4, sec_path4; format=:json)
save_section_trajectory_data(sol5, sec_path5; format=:json)
save_section_trajectory_data(sol6, sec_path6; format=:json)
save_section_trajectory_data(sol7, sec_path7; format=:json)
save_section_trajectory_data(sol8, sec_path8; format=:json)


# ==================================================
#   obtain periodic orbits from 1, 2, 3
# ==================================================

prm = SectionParams(E, p, :both; 
          tmax = 20_000.0, nfast = 1, ndense=1, 
          cc_tol = CC_TOL, int_tol = INT_TOL, save_everystep = false, save_start = false)
unstable = find_orbit(v1, 1, prm)
phi_unstable = get_traj_and_map(lift(unstable.v, E, p), 7; dt=0.01)


Cstable = find_orbit(v2, 1, prm)
phi_Cstable = get_traj_and_map(lift(Cstable.v, E, p), 6.1; dt=0.01)

prm5 = SectionParams(E, p, :both; 
          tmax = 20_000.0, nfast = 5, ndense=5, 
          cc_tol = CC_TOL, int_tol = INT_TOL, save_everystep = false, save_start = false)

Cstable5 = solve_orbit([0.017,-0.09], 5, prm5)
phi_Cstable5 = get_traj_and_map(lift(Cstable5.v, E, p), 33; dt=0.01)
println(phi_Cstable5.sec_t[5])

Astable = find_orbit(v4, 1, prm)
phi_Astable = get_traj_and_map(lift(Astable.v, E, p), 8; dt=0.01)


prm3 = SectionParams(E, p, :both; 
          tmax = 20_000.0, nfast = 3, ndense=3, 
          cc_tol = CC_TOL, int_tol = INT_TOL, save_everystep = false, save_start = false)
Astable3 = find_orbit([-0.118,0.218], 3, prm3)
phi_Astable3 = get_traj_and_map(lift(Astable3.v, E, p), 23; dt=0.01)

println(phi_Astable3.sec_t[3])



fsecP = Figure(size=(700,700))
axsecP = Axis(fsecP[1,1])
scatter!(axsecP,sec_bound, color=INK)
scatter!(axsecP, y1, py1, label="chaotic", color=pick_color(1))
scatter!(axsecP, y2, py2, label="regular", color=pick_color(2))
#scatter!(axsecP, y3, py3, label="-", color=pick_color(3))
scatter!(axsecP, y4, py4, label="-", color=pick_color(4))
scatter!(axsecP, y5, py5, label="-", color=pick_color(5))
scatter!(axsecP, y6, py6, label="-", color=pick_color(6))
scatter!(axsecP, y7, py7, label="-", color=pick_color(7))
# scatter!(axsec, y8, py8, label="-", color=pick_color(8))
scatter!(axsecP, Point2f(unstable.v), color= INK)
scatter!(axsecP, phi_Astable.sec_y, phi_Astable.sec_py, color=INK)
scatter!(axsecP, phi_Astable3.sec_y, phi_Astable3.sec_py, color=INK)
scatter!(axsecP, phi_Cstable.sec_y, phi_Cstable.sec_py, color=INK)
scatter!(axsecP, phi_Cstable5.sec_y, phi_Cstable5.sec_py, color=INK)
scatter!(axsecP, phi_Astable3.sec_y, phi_Astable3.sec_py, color=INK)
display(fsecP)


# save Cstable5, Cstable, Astable, unstable
save_data_periodic   = joinpath(@__DIR__, "../../data/henon-heiles/presentation/poincare-map/periodicABC/")
# path directory and names
unstable_path = joinpath(save_data_periodic, "unstable")
Cstable_path = joinpath(save_data_periodic, "Cstable")
Cstable5_path = joinpath(save_data_periodic, "Cstable5")
Astable_path = joinpath(save_data_periodic, "Astable")
Astable3_path = joinpath(save_data_periodic, "Astable3")

save_section_trajectory_data(phi_unstable, unstable_path; format=:json)
save_section_trajectory_data(phi_Cstable, Cstable_path; format=:json)
save_section_trajectory_data(phi_Cstable5, Cstable5_path; format=:json)
save_section_trajectory_data(phi_Astable, Astable_path; format=:json)
save_section_trajectory_data(phi_Astable, Astable3_path; format=:json)


# ==================================================
#   surface of section: Scan through the energies 
# ==================================================

Emin, Emax = 0.001, 1/6
Es  = range(Emin,Emax, 256)

section_scan  = orbit_table()

# initial guess
Amin, Bmin, Cmin = [-0.01, 0.025], [-0.02, 0.0], [0.001, 0.0] 
prmABC = SectionParams(Emin, p, :both; 
          tmax = 20_000.0, nfast = 1, ndense=1, 
          cc_tol = CC_TOL, int_tol = INT_TOL, save_everystep = false, save_start = false)


# 
section_scan  = orbit_table()

solA = analyse_seed(Amin, 1, prmABC, str="A")
solB = analyse_seed(Bmin, 1, prmABC, str="B")
solC = analyse_seed(Cmin, 1, prmABC, str="C")

solA === nothing || push!(section_scan, solA)
solB === nothing || push!(section_scan, solB)
solC === nothing || push!(section_scan, solC)

# get initial seeds of A, B, C -> ffigure help to dispaly
boundarymin = boundary(Emin,p)
fsecmin = Figure(size=(700,700))
axsecmin = Axis(fsecmin[1,1])
scatter!(axsecmin,boundarymin, color=INK)
scatter!(axsecmin, Point2f(section_scan.v[section_scan.str .== "A"][1]), color=pick_color(1))
scatter!(axsecmin, Point2f(section_scan.v[section_scan.str .== "B"][1]), color=pick_color(2))
scatter!(axsecmin, Point2f(section_scan.v[section_scan.str .== "C"][1]), color=pick_color(3))
display(fsecmin)


follow_ABC!(section_scan, Es)

r(x) = round.(x; sigdigits = 8)               # smaller file; removes the 1e-14 noise

sorted = sort(orb, :E)
families = Dict(
    string(key.str) => (
        E  = r(g.E),
        y  = r(first.(g.v)),
        py = r(last.(g.v)),
        T  = r(g.T),
    )
    for (key, g) in pairs(groupby(sorted, :str))
)

out = (
    meta = (
        description = "Periodic orbits on Σ = {x = 0, p_x > 0} versus energy",
        columns = ["E", "y", "py", "T"],
        Eescape = 1/6,
    ),
    families = families,
)

data_scan = joinpath(@__DIR__, "")
("data/henon-heiles/presentation/poincare-scan")
open("data/henon-heiles/presentation/poincare-scan/scan.json", "w") do io
    JSON3.write(io, out)
end


# select orbits to get good understanding of phase-spcace


# energy range range(E0, 1/8, 1000)

# A, B, C trajectory at E0

# find bifurcating preriodic orbits for A, B, C theta=1/7, 1/6, 1/5, 1/4, 1/3,  

# find trajectories between A, B, C as funcitons of the poincare-map positions at E0
# i.e. range(abs(vA-vB),3), range(abs(vA-vC),3), range(abs(vB-vC),3)

# perform symmetry transformation to all periodic orbits




# ============================
#   finding periodic orbits
# ============================

# one 3D trajectory, that x, y, px -> Pmap
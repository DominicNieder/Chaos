include("two_electron_boxed_apply_monodromy.jl")
include("analysis.jl")
include("save_data.jl")
BLAS.set_num_threads(1)         


# ============================================================================================
#                       Save and data directories
# ============================================================================================

const DATA_DIR   = joinpath(@__DIR__, "../../data/two-boxed-charges/presentation/")

const section_scan_dir = joinpath(DATA_DIR, "section_scan/")

mkpath(section_scan_dir)


# ============================================================================================
#                       constants for precission of the simulations
# ============================================================================================


const CC_TOL  = 1e-13
const INT_TOL = 1e-14          # how precise the integrator should be for sattisfactory convergance
const PMAP_ROOT_TOL = 1e-11    # poincare returnmap precission to find periodic orbit, i.e. the root
const PMAP_PRIME_TOL = 1e-9    # tollerace for saying that two roots belong to the same orbit
const DEL_BOX = 1e-8          # offset between the two boxes that breaks the symmetry of the charged point particles





p =(;C=-1, m1=1.0, m2=1.0, L1=1.0, L2=1.0, del= DEL_BOX)

E = -0.1




porbit = find_periodic_orbits(E, p; nmax=23, nx=5, np=5, tmax=100_000.0,
                              dup_tol=1e-7, verbose=false, show_progress=true)




                
traj_seeds = [Float64[y, py] for orbit in eachrow(porbit)
              for (y, py) in zip(orbit.sec_y, orbit.sec_py)]



v_sticky = traj_seeds[150]
v_non_sticky = [0.12,0.0]
v_non_sticky2 = traj_seeds[149]



# looking at sticky and non sticky trajectory

traj_obs150 = observe_trajectory(E, p, [v_sticky, v_non_sticky2, v_non_sticky]; 
                            tint_traj=10000, tint_bg=2000, bg_seeds=nothing, parallel=false, show_progress=true,background=true, bg_nx=4, bg_np=3, size=(1300, 900), viz=:dark
                            )




# obtaining trajectories
display(traj_obs150.fig)
# bg = traj_obs150.background_points   # bg-data
# bg_data = DataFrame(E = [E], pair = ["all"],
#                     y = [getindex.(bg, 1)], py = [getindex.(bg, 2)])

const sticky_traj_dir = joinpath(DATA_DIR, "sticky_traj/")
#  saving

u_sticky = lift(v_sticky, E, p)
u_non_sticky = lift(v_non_sticky, E, p)
u_non_sticky2=lift(v_non_sticky2, E, p)

phi_sticky     = get_traj_and_map(u_sticky,     3200; dt=0.5, p=p, cc_tol=CC_TOL, abstol=INT_TOL, reltol=INT_TOL)
phi_non_sticky = get_traj_and_map(u_non_sticky, 1690; dt=0.5, p=p, cc_tol=CC_TOL, abstol=INT_TOL, reltol=INT_TOL)
phi_non_sticky2 = get_traj_and_map(u_non_sticky2, 1820; dt=0.5, p=p, cc_tol=CC_TOL, abstol=INT_TOL, reltol=INT_TOL)

save_sticky_json(phi_sticky,     joinpath(sticky_traj_dir, "sticky.json"))
save_sticky_json(phi_non_sticky, joinpath(sticky_traj_dir, "non_sticky.json"))
save_sticky_json(phi_non_sticky2, joinpath(sticky_traj_dir, "non_sticky2.json"))
# save_background_chunks(bg_data, joinpath(sticky_traj_dir, "background"); format = :bin)   # as you have it

# Es = collect(range(-1.5,-0.3,length= 256))
# secs = interactive_section_maps(Es, p; 
#                                    nx=20, np=20,              tint=1_000,           seeds=:relative,
#                                   plims=(-5,5), follow_limits=true, vis=:dark,
#                                   markersize=4, parallel=true, show_progress=true,
#                                   folder=joinpath(FIG_DIR, "section_maps/scan1/section_scan.mp4"))
# display(secs.fig)
# mkpath(joinpath(FIG_DIR, "section_maps/scan1"))
# record(secs.fig, joinpath(FIG_DIR, "section_maps/scan1/section_scan.mp4"), eachindex(secs.energies); framerate = 10) do i
#     set_close_to!(secs.slider, i)
# end

# ========================================
#  following specific periodic orbits
# ========================================
# defining 'following' parameters
EsA1 = collect(range(-12,-0.3, length=2000))
labelA1, seedA1, periodA1 = "A1", [0.032,0.0], 1
secA1 = section_map(EsA1[1],p, tint=500)
scatter!(secA1.sec.ax, Point2f(seedA1), markersize=9, color=INK)
display(secA1.sec.f)

EsA31 = sort!(collect(range(-0.5, -0.6, length=1000)), rev=true)
labelA3, seedA3, periodA3 = "A3.1", [0.118, 0.57], 3

# following specified parameters
# A1
orbsA1 = follow!(EsA1, p, periodA1; 
       seed= seedA1, 
       str= labelA1)
# A3.1
orbsA31 = follow!(EsA31, p, periodA3; 
       seed= seedA3, 
       str= labelA3)


println(orbsA1[1,:].v)

# pmap= section_map(e, p; nx=20, np=20, tint=1_000)

# mkpath(joinpath(FIG_DIR, "section_maps/A3.1"))
# save(joinpath(FIG_DIR, "section_maps/A3.1/E-$(round(e,5)).png"), pmap.sec.f)

# emax  = maximum(orbitA31_plot.orbits.E[orbitA31_plot.orbits.jump]) + 0.001
# emin  = minimum(orbitA31_plot.orbits.E[orbitA31_plot.orbits.jump])- 0.001
# es = collect(range(emin, emax, 64))
# int_pmap = interactive_section_maps(es, p; nx=20, np=20, tint=1_000, seeds=:relative,
#                                   plims=nothing, follow_limits=true, vis=:dark,
#                                   markersize=3, parallel=true, show_progress=true,
#                                   folder=joinpath(FIG_DIR, "section_maps/A3.1"))

# record(int_pmap.fig, joinpath(FIG_DIR, "section_maps/A3.1/creation_zoom.mp4"), eachindex(int_pmap.energies); framerate = 10) do i
#     set_close_to!(int_pmap.slider, i)
#     limits!(int_pmap.ax, 0.0, 0.2, 0, 1)          # (xmin, xmax, ymin, ymax), fixed for all frames
# end
# on(int_pmap.slider.value) do i
#     limits!(int_pmap.ax, 0.0, 1, -5, 5)              # fixed frame
# end
# notify(int_pmap.slider.value)                          # apply now, not only on the next step
# display(int_pmap.fig)

orb = maps.orbits
display(maps.maps[1].f)



orbitA1_plot = analyse_followed_traj(orbsA1, p; trajectory_every=50, d=1e-8, kind=:standard,flow_to_periodic_frac=7)
display(orbitA1_plot.f)
display(orbitA1_plot.config_f)
display(getproperty(orbitA1_plot.monodrome, Symbol("f", first(orbsA1.str))).fλ)

orbitA31_plot = analyse_followed_traj(orbsA31, p; trajectory_every=50,d=1e-9, kind=:standard,flow_to_periodic_frac=4)
display(orbitA31_plot.f)
display(orbitA31_plot.config_f)
display(getproperty(orbitA31_plot.monodrome, Symbol("f", first(orbsA31.str))).fλ)


# studying the orbit at creation

orbits = orbitA31_plot.orbits

jump_indices = findall(orbits.jump)
jump_orb= orbits[jump_indices,:]
idx = jump_indices[argmin(orbits.E[jump_indices])]
println(jump_orb)
orbit = orbits[idx, :]
println("Index: ", idx)
println("Energy: ", orbit.E)
println("Initial condition: ", orbit.v)
println("Initial theta: ", orbit.theta)
emin  = minimum(orbitA31_plot.orbits.E[orbitA31_plot.orbits.jump])
emax  = maximum(orbitA31_plot.orbits.E[orbitA31_plot.orbits.jump])
println(emin, emax)
es = collect(range(emin, emax, 128))

s = section_map(jump_orb.E[end-3], p; nx=15, np=15, tint=20, plims=(-5,5), set_xmin=0.02, set_xmax=0.1, set_pmin=0.2, set_pmax= 1.6)
display(s.seed.f)
mkpath(joinpath(FIG_DIR, "section_maps_attractive/detailE-051"))
save(joinpath(FIG_DIR, "section_maps_attractive/detailE-051/sec.png"),s.sec.f)



A31_detail = follow!(es,p,3, seed=orbit.v)


num = 3
seed = orbsA31.v[num]
EN1 = orbsA31.E[num]/abs(p.C/p.L1)

u, t, pts = get_traj(lift(seed,EN1,p), orbsA31.T[num];p=p)
set_style!(:dark)
f = Figure(size=(900, 900))
ax = Axis(f[1, 1], xlabel="x1", ylabel="x2", aspect=DataAspect())

lines!(ax, Point2f.(getindex.(u, 1).* sign.(getindex.(u,4)), getindex.(u, 2)) .* sign.(getindex.(u,4));
       color=INK, label="Unperturbed")
display(f)

seed = orbsA1[1,:].v
EN1= orbsA1[1,:].E
prm = SectionParams(EN1, p; 
          tmax = 2_000.0, nfast = 1, ndense=40, 
          cc_tol = CC_TOL, int_tol = INT_TOL, save_everystep = false, save_start = false)
orb = analyse_seed(seed, 1, prm; str = "seed")
println(orb.v)
Es = collect(range(-20.0, 100.0, length=50000))

traj, _, _ = get_traj(lift(seed, EN1, p), orb.T; p=p)
delta = 1e-4
dtraj1, _, _ = get_traj(lift(orb.v, EN1, p) + [-delta, 0, 0, 0], orb.T; p=p)
dtraj2, _, _ = get_traj(lift(orb.v, EN1, p) + [0, delta, 0, 0], orb.T; p=p)
dtraj3, _, _ = get_traj(lift(orb.v, EN1, p) + [0, 0, delta, 0], orb.T; p=p)
dtraj4, _, _ = get_traj(lift(orb.v, EN1, p) + [0, 0, 0, delta], orb.T; p=p)

dtraj2p, _, _ = get_traj(lift(orb.v, EN1, p) + [0, -delta, 0, 0], orb.T; p=p)
dtraj3p, _, _ = get_traj(lift(orb.v, EN1, p) + [0, 0, -delta, 0], orb.T; p=p)
dtraj4p, _, _ = get_traj(lift(orb.v, EN1, p) + [0, 0, 0, -delta], orb.T; p=p)


uT = traj[end]
M = hcat(
    (dtraj1[end] .- uT) ./ (-delta),
    (dtraj2[end] .- dtraj2p[end]) ./ 2delta,
    (dtraj3[end] .- dtraj3p[end]) ./ 2delta,
    (dtraj4[end] .- dtraj4p[end]) ./ 2delta,
)
@show M det(M)
@show eigvals(M)

uen1 = flow(lift(orb.v, EN1, p) + [1e-8, 0, 0, 0], orb.T; p=p)

set_style!(:dark)
f = Figure(size=(900, 900))
ax = Axis(f[1, 1], xlabel="x1", ylabel="x2", aspect=DataAspect())
lines!(ax, Point2f.(getindex.(traj, 1), getindex.(traj, 2));
       color=INK, label="Unperturbed")
lines!(ax, Point2f.(getindex.(dtraj1, 1), getindex.(dtraj1, 2));
       color=pick_color(1), label="δx₁ = -1e-8")
scatter!(ax, [uen1[1]], [uen1[2]];
         markersize=8, color=pick_color(1), label="Endpoint (δx₁)")
lines!(ax, Point2f.(getindex.(dtraj2, 1), getindex.(dtraj2, 2));
       color=pick_color(2), label="δx₂ = 1e-8")
lines!(ax, Point2f.(getindex.(dtraj3, 1), getindex.(dtraj3, 2));
       color=pick_color(3), label="δp₁ = 1e-8")
lines!(ax, Point2f.(getindex.(dtraj4, 1), getindex.(dtraj4, 2));
       color=pick_color(4), label="δp₂ = 1e-8")
axislegend(ax; position=:rt)

display(f)



i = 120
seed = orbsA1[end-i,:].v
EN1= orbsA1[end-i,:].E

surf = section_map(EN1,p, nx=10, np=10, tint=400)

prm = SectionParams(EN1, p; 
          tmax = 2_000.0, nfast = 1, ndense=40, 
          cc_tol = CC_TOL, int_tol = INT_TOL, save_everystep = false, save_start = false)
orb = analyse_seed(seed, 1, prm; str = "seed")
println(orb.v)
Es = collect(range(-20.0, 100.0, length=50000))

traj, _, _ = get_traj(lift(seed, EN1, p), orb.T; p=p)
u_pert = lift(seed,EN1,p) .+ [0.0,1e-6,0.0,0.0]
println(u_pert)

pert, _, _ = get_traj(u_pert, 20)
println()
println(length(pert[1]))
set_style!(:dark)
f = Figure(size=(900, 900))
ax = Axis(f[1, 1], xlabel="x1", ylabel="x2", aspect=DataAspect())
lines!(ax, Point2f.(getindex.(traj, 1), getindex.(traj, 2));
       color=INK, label="last")


lines!(ax, Point2f.(getindex.(pert, 1), getindex.(pert, 2));
       color=pick_color(2), label="proximity")
scatter!(ax, pert[1][1], pert[1][2], markersize=8,color=pick_color(3))
axislegend(ax; position=:rt)

display(f)



# so I want to find the periodic orbit 

# ================================
# for scanning the section maps
# ================================
# scan = scan_section_maps(Es ./ abs(p.C/p.L1), p; nx=6, np=2, tint=5_000, save_fig=true, plims=(-40,40))

# display(scan[1].sec.f)
# display(scan[2].sec.f)
# display(scan[3].sec.f)
# display(scan[4].sec.f)
# display(scan[5].sec.f)
# display(scan[6].sec.f)
# display(scan[7].sec.f)
# display(scan[8].sec.f)
# display(scan[9].sec.f)
# display(scan[10].sec.f)
# diplay(sca)
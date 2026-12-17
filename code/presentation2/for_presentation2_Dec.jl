include("../finding_period_orbits/monodromy_method.jl")

p_H = (1.0,1.0,1.0)
# Henon Heiles - periodic orbits + perturbation
const RGRID  = range(-2.0, 2.0, length = 840)
const EPOT   = [HenonHeiles.potential(x, y, (1.0,1.0,1.0)) for x in RGRID, y in RGRID]
const LEVELS = [0.001, 0.01, 0.05,  0.1,  0.166666,0.24,  0.6, 1.0, 1.5,2.3]# collect(logrange(5.0*0.009, 6.9*0.089, 10))



energy_sweep = ABC_energy_trace()
orbits = append_monodrome(energy_sweep.all_ABC)

energies = unique(orbits.E)

select_energy  = energies[1000]  # ~0.1101

v_C = orbits.v[(orbits.E .== select_energy) .&& (orbits.str .== "C")][1]
t_C = orbits.T[(orbits.E .== select_energy) .&& (orbits.str .== "C")][1]

v_A = orbits.v[(orbits.E .== select_energy) .&& (orbits.str .== "A")][1]
t_A = orbits.T[(orbits.E .== select_energy) .&& (orbits.str .== "A")][1]

v_B = orbits.v[(orbits.E .== select_energy) .&& (orbits.str .== "B")][1]
t_B = orbits.T[(orbits.E .== select_energy) .&& (orbits.str .== "B")][1]


traj_A = get_traj(lift(v_A, select_energy, p_H), 2*t_C)

traj_C = get_traj(lift(v_C, select_energy, p_H), 2*t_C)
#peturbed_C = get_traj(lift(v_C .+ delta, select_energy, p_H),t_C)

traj_B = get_traj(lift(v_B, select_energy, p_H), 2*t_C)
#peturbed_C = get_traj(lift(v_B .+ delta, select_energy, p_H),t_C)

set_style!(:print)
f_po = Figure(size=set_fig_size(1.0))

ax = Axis(f_po[1,1], xlabel=L"x", ylabel="y")
crange = extrema(LEVELS)

contour!(ax, RGRID, RGRID, EPOT; levels = LEVELS[1:1],   labels = false,
             colormap = CMAP_SEQ, colorrange = crange)
contour!(ax, RGRID, RGRID, EPOT; levels = LEVELS[2:end], labels = true,
             colormap = CMAP_SEQ, colorrange = crange)

lines!(ax, getindex.(traj_A,1), getindex.(traj_A,2), color=pick_color(1))
lines!(ax, getindex.(traj_B,1), getindex.(traj_B,2), color=pick_color(2))
lines!(ax, getindex.(traj_C,1), getindex.(traj_C,2), color=pick_color(3))
# scatter!(ax, getindex.(traj_A,1)[1], getindex.(traj_A,2)[1], color=pick_color(1))
# scatter!(ax, getindex.(traj_B,1)[1], getindex.(traj_B,2)[1], color=pick_color(2))
# scatter!(ax, getindex.(traj_C,1)[1], getindex.(traj_C,2)[1], color=pick_color(3))

d = 1.2
xlims!(-d/2,d/2)
ylims!(-d/2,d/2)
display(f_po)
# Henon Heiles contur map

# Hénon heiles - chaotic

traj_ch = get_traj(lift(v_B, select_energy, p_H), 1000*t_C)


set_style!(:print)
f_po = Figure(size=set_fig_size(1.0))

ax = Axis(f_po[1,1], xlabel=L"x", ylabel="y")
crange = extrema(LEVELS)

contour!(ax, RGRID, RGRID, EPOT; levels = LEVELS[1:1],   labels = false,
             colormap = CMAP_SEQ, colorrange = crange)
contour!(ax, RGRID, RGRID, EPOT; levels = LEVELS[2:end], labels = true,
             colormap = CMAP_SEQ, colorrange = crange)

lines!(ax, getindex.(traj_ch,1), getindex.(traj_ch,2), color=pick_color(1))



d = 1.2
xlims!(-d/2,d/2)
ylims!(-d/2,d/2)
display(f_po)


# hénon heiles

seeds = [[0.1, -0.06], [0.03, -0.12]]
primes= [5, 8]
prm5 =  SectionParams(select_energy, p_H, :both, nfast=primes[1])
res5 = analyse_seed(seeds[1], primes[1], prm5)
prm8 =  SectionParams(select_energy, p_H, :both,  nfast=primes[2])
res8 = analyse_seed(seeds[2], primes[2], prm8)

traj_5 = get_traj(lift(res5.v, select_energy,p_H), res5.T)
traj_8 = get_traj(lift(res8.v, select_energy,p_H), res8.T)
set_style!(:print)
f_res = Figure(size=set_fig_size(1.0))

ax_res = Axis(f_res[1,1], xlabel=L"x", ylabel="y")
crange = extrema(LEVELS)

contour!(ax_res, RGRID, RGRID, EPOT; levels = LEVELS[1:1],   labels = false,
             colormap = CMAP_SEQ, colorrange = crange)
contour!(ax_res, RGRID, RGRID, EPOT; levels = LEVELS[2:end], labels = false,
             colormap = CMAP_SEQ, colorrange = crange)
# lines!(ax_res, getindex.(traj_5,1), getindex.(traj_5,2), color=pick_color(3))
lines!(ax_res, getindex.(traj_ch,1)[idxs], getindex.(traj_ch,2)[idxs], color=pick_color(3))
xlims!(-d/2,d/2)
ylims!(-d/2,d/2)
display(f_res)


# explaining surface of section

idx = 5000
t=400
u_suf = traj_ch[idx]
sol_suf = get_traj_and_map(u_suf, 9; p=p_H, dt=0.01)

traj_suf = sol_suf.phi
t_max = sol_suf.sec_t[2]

set_style!(:print)
f_suf = Figure(size=set_fig_size(1.0))

ax_suf = Axis(f_suf[1,1], xlabel=L"x", ylabel="y")
crange = extrema(LEVELS)

contour!(ax_suf, RGRID, RGRID, EPOT; levels = LEVELS[1:1],   labels = false,
             colormap = CMAP_SEQ, colorrange = crange)
contour!(ax_suf, RGRID, RGRID, EPOT; levels = LEVELS[2:end], labels = false,
             colormap = CMAP_SEQ, colorrange = crange)
vlines!(ax_suf, [0]; color=:black, linestyle=:dash)

lines!(ax_suf, getindex.(traj_suf, 1), getindex.(traj_suf, 2); color=pick_color(3))
scatter!(ax_suf, [u_suf[1]], [u_suf[2]];
         color=:green, marker=:cross, markersize=14)
scatter!(ax_suf, zeros(2), sol_suf.sec_y[1:2];
         color=pick_color(1), markersize=8)
d_sec = 1.6
xlims!(-d_sec/2,d_sec/2)
ylims!(-d_sec/2,d_sec/2)
display(f_suf)



# phase space section
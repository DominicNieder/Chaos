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
d_sec = 1.9
xlims!(-d_sec/2,d_sec/2)
ylims!(-d_sec/2 +0.2,d_sec/2+0.2)
display(f_suf)



# phase space section

set_style!(:print)

fig_phsp = Figure(size=set_fig_size(2.0))

ax_phsp = Axis3(fig_phsp[1, 1], perspectiveness=0.4)
hidedecorations!(ax_phsp)
hidespines!(ax_phsp)
ax_phsp.xypanelvisible = false
ax_phsp.xzpanelvisible = false
ax_phsp.yzpanelvisible = false
l=35
y_section = range(-0.45, 0.72, length=l)
py_section = range(-0.53, 0.52, length=l)
Y = repeat(collect(y_section), 1, length(py_section))
PY = repeat(reshape(collect(py_section), 1, :), length(y_section), 1)
X = zeros(size(Y))
surface!(ax_phsp, X, Y, PY; color=(:grey, 0.3), transparency=true)
# wireframe!(ax_phsp, X, Y, PY; color=(:grey, 0.7), linewidth=0.7)

traj_x = getindex.(traj_suf, 1)
traj_y = getindex.(traj_suf, 2)
traj_py = getindex.(traj_suf, 4)
x_negative = ifelse.(traj_x .< 0, traj_x, NaN)
y_negative = ifelse.(traj_x .< 0, traj_y, NaN)
py_negative = ifelse.(traj_x .< 0, traj_py, NaN)
x_positive = ifelse.(traj_x .>= 0, traj_x, NaN)
y_positive = ifelse.(traj_x .>= 0, traj_y, NaN)
py_positive = ifelse.(traj_x .>= 0, traj_py, NaN)
lines!(ax_phsp, x_negative, y_negative, py_negative;
       color=pick_color(3), linestyle=:solid)
lines!(ax_phsp, x_positive, y_positive, py_positive;
       color=pick_color(3), linestyle=:dot)

scatter!(ax_phsp, [u_suf[1]], [u_suf[2]], [u_suf[4]];
         color=:green, marker=:cross, markersize=14)

scatter!(ax_phsp, zeros(length(sol_suf.sec_y)), sol_suf.sec_y, sol_suf.sec_py;
         color=pick_color(1), markersize=8)

section_start = Point3f(0, sol_suf.sec_y[1], sol_suf.sec_py[1])
section_direction = Vec3f(0, sol_suf.sec_y[2] - sol_suf.sec_y[1],
                           sol_suf.sec_py[2] - sol_suf.sec_py[1])
arrows!(ax_phsp, [section_start], [section_direction];
        color=:black, markerscale=0.2)

display(fig_phsp)


# Enter seeds as [y, p_y] coordinates read from the matching panel.
scan5_targets = [0.06, 0.11350, 0.14119, 0.16138]

scan5_seed_choices = Dict{Float64,Vector{Vector{Float64}}}(
    0.06    => [[-0.25, 0.0], [0.22, 0.0],
                [0.0, 0.15], [0.0, -0.15],
                [0.175, 0.263], [-0.0846, 0.0], [0.175, -0.263]],
    0.11350 => [[-0.35, 0.0], [0.29, 0.0],
                [0.0, 0.24], [0.0, -0.24],
                [0.278, 0.296], [-0.15, 0.0], [0.278, -0.296]],
    0.14119 => [[-0.4, 0.0], [0.33, 0.0],
                [0.0, 0.284], [0.0, -0.284],
                [0.332, 0.304], [-0.2105, 0.0], [0.332, -0.304]],
    0.16138 => [[-0.425, 0.0], [0.33, 0.0],
                [0.0, 0.33], [0.0, -0.33],
                [0.368, 0.304], [-0.15, 0.0], [0.368, -0.304]],
)

# pick_color index for the i-th seed (same order at every energy)
scan5_seed_colors = [1, 1, 2, 2, 3, 3, 3]


function analyse_scan5_seeds(seed_choices=scan5_seed_choices;
                             colors=scan5_seed_colors, order=1)
    scan_root = joinpath(@__DIR__, "../../data/henon-heiles/presentation/poincare-scan/scan5")
    index = JSON3.read(read(joinpath(scan_root, "background", "index.json"), String))
    results = orbit_table()
    color_col = Int[]

    for target in scan5_targets
        seeds = get(seed_choices, target, Vector{Vector{Float64}}())
        isempty(seeds) && continue
        length(colors) == length(seeds) ||
            throw(ArgumentError("E=$target: $(length(seeds)) seeds but $(length(colors)) colours"))
        j = argmin(abs.(index.E .- target))
        energy = index.E[j]
        prm = SectionParams(energy, p_H, :both; nfast=order)
        for (seed, c) in zip(seeds, colors)
            length(seed) == 2 ||
                throw(ArgumentError("seed for E=$target must be [y, p_y], got $seed"))
            result = analyse_seed(seed, order, prm; str="manual")
            println("seed=$seed, target E=$target, stored E=$energy -> $result")
            result === nothing && continue          # no orbit found: skip, keep colours aligned
            push!(results, result)
            push!(color_col, c)
        end
    end
    results.color = color_col
    return results
end


# Poincaré sections from the precomputed scan5 background data,
# periodic orbits from `periodic_orbits` (e.g. po_s): colour = its `color` index, marker = stability
function plot_scan5_sections(periodic_orbits; Etol=1e-7)
    scan_root = joinpath(@__DIR__, "../../data/henon-heiles/presentation/poincare-scan/scan5")
    background_dir = joinpath(scan_root, "background")
    index = JSON3.read(read(joinpath(background_dir, "index.json"), String))

    function read_chunk(path)
        open(path, "r") do io
            ntraj = Int(ltoh(read(io, UInt32)))
            headers = Vector{Tuple{Int,Int}}(undef, ntraj)
            for i in 1:ntraj
                npoints = Int(ltoh(read(io, UInt32)))
                pair_index = Int(ltoh(read(io, UInt32)))
                headers[i] = (npoints, pair_index)
            end
            total_points = sum(first, headers)
            ys = Vector{Float64}(undef, total_points)
            pys = similar(ys)
            ylo, yhi = Float64(index.box.ylo), Float64(index.box.yhi)
            pylo, pyhi = Float64(index.box.plo), Float64(index.box.phi)
            qmax = Float64(index.qmax)
            k = 1
            for (npoints, _) in headers, _ in 1:npoints
                yq = Float64(ltoh(read(io, UInt16)))
                pyq = Float64(ltoh(read(io, UInt16)))
                ys[k] = ylo + (yq / qmax) * (yhi - ylo)
                pys[k] = pylo + (pyq / qmax) * (pyhi - pylo)
                k += 1
            end
            return ys, pys
        end
    end

    # elliptic ⇔ |tr(M) - 2| < 2 for the 4×4 flow monodromy (two trivial unit multipliers)
    is_stable(o) = o.check && abs(tr(o.M) - 2) < 2
    has_color = hasproperty(periodic_orbits, :color)

    fig = Figure(size=(1000, 800))
    for (i, target) in enumerate(scan5_targets)
        j = argmin(abs.(index.E .- target))
        energy = index.E[j]
        boundary = HenonHeiles.section_boundary(
            HenonHeiles.section_boundary_ranges(energy, p_H, 100)...)
        ys, pys = read_chunk(joinpath(background_dir, index.files[j]))

        rows   = periodic_orbits[abs.(periodic_orbits.E .- energy) .< Etol, :]
        pts    = Point2f[Point2f(o.v[1], o.v[2]) for o in eachrow(rows)]
        stable = Bool[is_stable(o) for o in eachrow(rows)]
        cols   = has_color ? pick_color.(rows.color) : fill(pick_color(1), nrow(rows))

        ax = Axis(fig[(i - 1) ÷ 2 + 1, mod1(i, 2)];
                  xlabel=L"y", ylabel=L"p_y",
                  title="section at E=$(round(energy; digits=5))")
        scatter!(ax, ys, pys; color=(:grey, 0.25), markersize=1.5)
        lines!(ax, boundary; color=:black, linewidth=1)
        any(stable)  && scatter!(ax, pts[stable];   color=cols[stable],   marker=:circle, markersize=9)
        any(.!stable) && scatter!(ax, pts[.!stable]; color=cols[.!stable], marker=:xcross, markersize=10)
    end
    display(fig)
    return fig
end


scan5_seed_results = analyse_scan5_seeds()
po_s = append_monodrome(scan5_seed_results)
scan5_figure = plot_scan5_sections(po_s)


# lyapunov & config to lyapunov

conf = show_orbits_In_Config(po_s)


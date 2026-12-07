# Export trajectories of the two boxed charges for the slide "Regular and chaotic motion".
#
# Needs (load first):
#   include("two_electron_boxed_apply_monodromy.jl")   # lift, eom!, wall_callback, get_boxes, energy
#   INT_TOL, CC_TOL
#
# Writes one JSON per trajectory:
#   { label, E, C, v, tmax, boxes, t, x1, x2 }

using JSON3

"""
    config_trajectory(E, v; p, tmax = 200.0, nmax = 20_000)

Start on the section at `v = [x_R, p_R]` (lifted with `lift`) and integrate to `tmax`
with your integrator (Vern9 + wall callback). Returns `(; t, x1, x2, drift)`.

Samples = a uniform grid of `nmax` times plus all integrator steps, so near-collisions
(where the steps get tiny) and wall bounces stay sharp.
"""
function config_trajectory(E, v; p, tmax = 200.0, nmax = 20_000,
                           abstol = INT_TOL, reltol = INT_TOL, cc_tol = CC_TOL)
    u0 = lift(v, E, p)
    u0 === nothing && error("v = $v is outside the energy boundary at E = $E")

    cb, _ = wall_callback(p; cc_tol = cc_tol)
    prob  = ODEProblem(eom!, u0, (0.0, tmax), p)
    sol   = solve(prob, Vern9(); abstol, reltol, callback = cb)

    ts    = sort!(unique!(vcat(collect(range(0.0, tmax; length = nmax)), sol.t)))
    us    = sol.(ts)
    drift = maximum(abs(energy(u, p) - E) for u in sol.u)
    return (; t = ts, x1 = getindex.(us, 1), x2 = getindex.(us, 2), drift)
end

"""
    export_config_traj(path; E, v, p, label, tmax = 200.0, nmax = 20_000)

Compute the trajectory and write it to `path` (JSON).
"""
function export_config_traj(path; E, v, p, label, tmax = 200.0, nmax = 20_000)
    tr = config_trajectory(E, v; p, tmax, nmax)
    b1, b2 = get_boxes(p)
    mkpath(dirname(path))
    open(path, "w") do io
        JSON3.write(io, (; label, E, C = p.C, v, tmax,
                         boxes = [collect(b1), collect(b2)],
                         t  = round.(tr.t;  digits = 4),
                         x1 = round.(tr.x1; digits = 5),
                         x2 = round.(tr.x2; digits = 5)))
    end
    @printf("%-10s E = %.4f  %6d points  max |ΔE| = %.2e  -> %s\n",
            label, E, length(tr.t), tr.drift, path)
    return path
end

"""
    export_orbit_config(path, orbit; p, label, dt = 0.01)

One period of a periodic orbit (a row of `find_periodic_orbits`) in configuration space.
Integrates from `lift(orbit.v, orbit.E, p)` over `orbit.T` with time step `dt` for the samples
(plus all integrator steps). Also stores the prime period and the stability.
"""
function export_orbit_config(path, orbit; p, label, dt = 0.01)
    nmax = ceil(Int, orbit.T / dt) + 1
    tr   = config_trajectory(orbit.E, orbit.v; p, tmax = orbit.T, nmax)
    k    = hasproperty(orbit, :kind) ? orbit.kind : 0
    stab = k == 1 ? "stable" : k in (2, 3) ? "unstable" : k == 4 ? "parabolic" : "unknown"
    b1, b2 = get_boxes(p)
    mkpath(dirname(path))
    open(path, "w") do io
        JSON3.write(io, (; label, periodic = true, E = orbit.E, C = p.C, v = orbit.v,
                         T = orbit.T, prime = orbit.prime, stability = stab,
                         boxes = [collect(b1), collect(b2)],
                         t  = round.(tr.t;  digits = 4),
                         x1 = round.(tr.x1; digits = 6),
                         x2 = round.(tr.x2; digits = 6)))
    end
    gap = hypot(tr.x1[end] - tr.x1[1], tr.x2[end] - tr.x2[1])
    @printf("%-10s E = %.4f  T = %.4f  N = %d  %s  %6d points  max |ΔE| = %.2e  closure = %.1e -> %s\n",
            label, orbit.E, orbit.T, orbit.prime, stab, length(tr.t), tr.drift, gap, path)
    return path
end


# ---------------------------------------------------------------------------------------
# Usage: periodic orbits for "understanding the configuration plot"
# ---------------------------------------------------------------------------------------
# dir = joinpath(@__DIR__, "../../data/two-boxed-charges/presentation/understanding-config-plot")
# export_orbit_config(joinpath(dir, "orbit_N5_high.json"), periodic_orbits_order5[1, :];
#                     p = orbit_search_parameters, label = "high")
# export_orbit_config(joinpath(dir, "orbit_N5_low.json"),  periodic_orbits_order5_low[1, :];
#                     p = orbit_search_parameters, label = "low")


# ---------------------------------------------------------------------------------------
# Usage: regular / chaotic
# ---------------------------------------------------------------------------------------
p   = (; C = -1.0, m1 = 1.0, m2 = 1.0, L1 = 1.0, L2 = 1.0, del = 1e-8)
dir = joinpath(@__DIR__, "../../data/two-boxed-charges/presentation/config-traj")
#
# # Regular: start slightly off a STABLE periodic orbit (elliptic, |tr M| < 2).
# # `orbits` = your orbit table after append_monodrome; pick one stable row:
o = first(filter(r -> r.check && kind_index(tr(r.M)) == 1, eachrow(orbits)))
export_config_traj(joinpath(dir, "regular.json"); E = o.E, v = o.v .+ [2e-3, 0.0],
                   p, label = "regular")

# # Chaotic: a seed in the chaotic sea of your section plot (check it there!).
export_config_traj(joinpath(dir, "chaotic.json"); E = -0.5, v = [0.3, 0.0],
                   p, label = "chaotic")

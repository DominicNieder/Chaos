include("monodromy_method.jl")
include("symmetry_orbits.jl")

include("higher_order_bifurcations.jl")

                 # λ, Θ, tr M of the new branches
# ==========================================================================================
#    preparing presentation: Understanding the study of phase space ->  section scan
# ==========================================================================================
const SAVE_DATA_DIR_SCAN = joinpath(@__DIR__, "../../data/henon-heiles/presentation/poincare-scan/")
mkpath(SAVE_DATA_DIR_SCAN)


# ==================================================
#   surface of section: scan through the energies
# ==================================================
nup   = 4000
ndown = 1000
sol    = ABC_energy_trace(; nup = nup, ndown = ndown)
orb    = sol.all_ABC
orbits = append_monodrome(orb)

# bif = bifurcation_branches(orbits; labels = ["A","B","C"], qmax = 6,
#                            p = (1.0,1.0,1.0), ΔE = 2e-3)

# display(bif.log)                         # per resonance and side: how many orbits found
# newb = append_monodrome(bif.branches)    # stability of the new orbits
# plot_resonances(orbits, bif; qmax = 6)
# cols       = [:E, :v, :T, :str, :M, :check]
# newb       = append_monodrome(select(bif.branches, :E, :v, :T, :str))
# all_orbits = sort!(vcat(select(orbits, cols), select(newb, cols)), [:E, :str])

G = graphs(orbits, save_as_svg = false)
display(G.C.fTr)


# ---------- all images under D₃ × {1, τ} ----------
img = symmetry_images(orbits; labels = ["A","B","C"],
        rename = Dict("A{r}"  => "A'",  "A{r²}" => "A''",
                      "B{r}"  => "B'",  "B{r²}" => "B''",
                      "C{s}"  => "C'"),
                      dedup=1e-5)
display(symmetry_summary(img))              # stabiliser + number of images per E-range
println(sort(unique(img.str)))              # labels that actually cross the section

# Optional: give the images your own names once you have seen them, then re-run, e.g.
# img = symmetry_images(orbits; labels = ["A", "B", "C"],
#                       rename = Dict("A{r}" => "A'", "A{r²}" => "A''", "C{r}" => "C'"))



"""
    background_trajectories(orbits, Es; pairs, nseeds=5, near=[], ncross=1000, tfactor=3.0,
                            unstable=true, unstable_labels=nothing, ncross_unstable=10ncross,
                            nseeds_unstable=1, δ=1e-6, p=(1.0,1.0,1.0))

Background seeds per energy E ∈ Es, integrated for `ncross` section crossings.

`pairs` — segments between two orbits (labels as in `orbits.str`), interior points only:
    ("A", "B")          → `nseeds` seeds (default)
    ("C'", "A'", 6)     → 6 seeds
    ("C'", "C", 0)      → no seeds (same as leaving the pair out)

`near` — seeds on a small circle around one orbit:
    ("A''", 2, 0.01)    → 2 seeds at distance 0.01 (2 seeds → y ± 0.01)

`unstable_labels` — restrict the δ-seeds around hyperbolic orbits to these labels
(`nothing` = all orbits at that E, including all symmetry images).

Returns DataFrame(E, pair, seed, y, py); `pair` is "a-b", "N<label>" (near), "U<label>" (unstable).
"""
function background_trajectories(orbits, Es; pairs = [("A","B"), ("A","C"), ("C","B")],
                                 nseeds = 5, near = Tuple{String,Int,Float64}[],
                                 ncross = 1000, tfactor = 3.0,
                                 unstable = true, unstable_labels = nothing,
                                 ncross_unstable = 10ncross,
                                 nseeds_unstable = 1, δ = 1e-6,
                                 p = (1.0,1.0,1.0))
    bg = DataFrame(E = Float64[], pair = String[], seed = Vector{Float64}[],
                   y = Vector{Float64}[], py = Vector{Float64}[])
    has_M = "M" ∈ names(orbits)

    # normalise pairs to (a, b, n)
    pairs_n = [length(pr) == 3 ? (pr[1], pr[2], Int(pr[3])) : (pr[1], pr[2], nseeds) for pr in pairs]

    @showprogress desc = "background" for E in Es
        sub = orbits[orbits.E .== E, :]
        nrow(sub) == 0 && continue
        vof(s) = (i = findfirst(==(s), sub.str); i === nothing ? nothing : sub.v[i])
        Tmean  = sum(sub.T) / nrow(sub)

        # (pair, seed, crossings, tmax)
        jobs = Tuple{String, Vector{Float64}, Int, Float64}[]

        # --- seeds on segments between two orbits ---
        for (a, b, n) in pairs_n
            n > 0 || continue
            va, vb = vof(a), vof(b)
            if va === nothing || vb === nothing
                @warn "pair $a-$b missing at E = $E"
                continue
            end
            for s in range(0, 1, n + 2)[2:end-1]               # interior points only
                v = va .+ s .* (vb .- va)
                in_section(v, E, p) && push!(jobs, ("$a-$b", v, ncross, tfactor * ncross * Tmean))
            end
        end

        # --- seeds on a small circle around one orbit ---
        for (a, n, r) in near
            va = vof(a)
            if va === nothing
                @warn "$a missing at E = $E"
                continue
            end
            for k in 0:n-1
                φ = 2π * k / n
                v = va .+ r .* [cos(φ), sin(φ)]
                in_section(v, E, p) && push!(jobs, ("N" * a, v, ncross, tfactor * ncross * Tmean))
            end
        end

        # --- δ-seeds next to hyperbolic orbits ---
        if unstable
            for o in eachrow(sub)
                unstable_labels === nothing || o.str ∈ unstable_labels || continue
                M = has_M ? o.M : monodromy(lift(o.v, E, p), o.T; p)
                all(isfinite, M) || continue
                abs(tr(M) - 2) > 2 || continue                 # hyperbolic (unstable) only
                for k in 0:nseeds_unstable-1
                    φ = π/4 + 2π * k / nseeds_unstable         # generic direction, not along an axis
                    v = o.v .+ δ .* [cos(φ), sin(φ)]
                    in_section(v, E, p) &&
                        push!(jobs, ("U" * o.str, v, ncross_unstable, tfactor * ncross_unstable * o.T))
                end
            end
        end

        res = Vector{Any}(undef, length(jobs))
        Threads.@threads for k in eachindex(jobs)
            pair, v, n, tmax = jobs[k]
            res[k] = (pair, v, crossings(lift(v, E, p), n, tmax; p))
        end
        for (pair, v, c) in res
            push!(bg, (E, pair, v, c.y, c.py))
        end
    end
    return bg
end


"""
    check_section(img, E; pairs, nseeds=5, near=[], nquick=4, ncross_quick=300, px_sign=1)

Final check before `background_trajectories`: surface of section (y, p_y) at one energy E with
  - energy boundary  p_y² + y² − 2y³/3 = 2E
  - a light quick background (nquick × nquick grid, ncross_quick crossings each)
  - all orbits/images in `img` at E (colour = base orbit A/B/C, ● stable, × unstable, labelled)
  - the seeds that `background_trajectories` will use for these `pairs` / `near` (red +)
E is snapped to the nearest energy present in `img`.
Needs `symmetry_orbits.jl` (hh_lift, hh_crossings) and GLMakie.
"""
function check_section(img, E; pairs = [("A","B"), ("A","C"), ("C","B")], nseeds = 5,
                       near = Tuple{String,Int,Float64}[], nquick = 4, ncross_quick = 300,
                       px_sign = 1, size = (1000, 750))
    Es  = unique(img.E)
    E   = Es[argmin(abs.(Es .- E))]
    sub = img[img.E .== E, :]
    vof(s) = (i = findfirst(==(s), sub.str); i === nothing ? nothing : sub.v[i])

    f  = Figure(; size)
    ax = Axis(f[1, 1], xlabel = L"y", ylabel = L"p_y",
              title = "Surface of section x = 0,  E = $(round(E, sigdigits = 5))")

    # energy boundary (p_x = 0)
    ys = range(-1.0, 1.5, 4000)
    a  = 2E .- ys .^ 2 .+ 2ys .^ 3 ./ 3
    ok = a .>= 0
    lines!(ax, ys[ok], sqrt.(a[ok]);  color = :gray40, linewidth = 1)
    lines!(ax, ys[ok], -sqrt.(a[ok]); color = :gray40, linewidth = 1)

    # quick background
    ymin, ymax = extrema(ys[ok])
    pmax = maximum(sqrt.(a[ok]))
    for y in range(ymin, ymax, nquick + 2)[2:end-1], py in range(-pmax, pmax, nquick + 2)[2:end-1]
        u0 = hh_lift([y, py], E; px_sign)
        u0 === nothing && continue
        pts, _ = hh_crossings(u0, 1e5; ncross = ncross_quick, px_sign)
        isempty(pts) || scatter!(ax, Point2f.(pts); markersize = 1.5, color = (:gray60, 0.5))
    end

    # orbits and their images
    bases = sort(unique(first.(split.(sub.str, '{'))))
    for o in eachrow(sub)
        b      = first(split(o.str, '{'))
        stable = "M" ∈ names(sub) && all(isfinite, o.M) ? abs(tr(o.M) - 2) < 2 : true
        scatter!(ax, Point2f(o.v...); markersize = 12, strokewidth = 1.5, strokecolor = :white,
                 marker = stable ? :circle : :xcross, color = pick_color(findfirst(==(b), bases)))
        text!(ax, Point2f(o.v...); text = o.str, offset = (7, 5), fontsize = 13)
    end

    # planned seeds (same rules as background_trajectories)
    seeds = Point2f[]
    for pr in pairs
        a_, b_, n = length(pr) == 3 ? pr : (pr[1], pr[2], nseeds)
        va, vb = vof(a_), vof(b_)
        (n > 0 && va !== nothing && vb !== nothing) || (n > 0 && @warn "pair $a_-$b_ missing"; continue)
        for s in range(0, 1, n + 2)[2:end-1]
            v = va .+ s .* (vb .- va)
            hh_lift(v, E; px_sign) === nothing || push!(seeds, Point2f(v...))
        end
    end
    for (a_, n, r) in near
        va = vof(a_)
        va === nothing && (@warn "$a_ missing"; continue)
        for k in 0:n-1
            v = va .+ r .* [cos(2π * k / n), sin(2π * k / n)]
            hh_lift(v, E; px_sign) === nothing || push!(seeds, Point2f(v...))
        end
    end
    isempty(seeds) || scatter!(ax, seeds; marker = :cross, markersize = 10, color = :red)

    println("E = $E:  $(nrow(sub)) orbit points, $(length(seeds)) planned seeds")
    display(f)
    return (; f, ax, E, seeds)
end


chk = check_section(img, 0.11;
        pairs  = [("A","B"), ("A","C"), ("C","B"), ("C'","A'", 6), ("C'","C", 0)],
        nseeds = 8,
        near   = [("A''", 6, 0.1),("A''", 6, 0.05)])
display(chk.f)
# ---------- energies + background ----------
Es = unique(orb.E)[1:20:end]                # orb is already sorted by E
println(length(Es))
bg = background_trajectories(img, Es;
        pairs = [("A","B"), ("A","C"), ("C","B"),   # default nseeds each
                 ("C'","A'"), ("B'", "A'"),                     # 6 between C' and A'
                ],                     # none
        nseeds = 8,
        near   = [("C'", 3, 0.08)],                 # 2 close to A''
        unstable_labels = nothing,
        ncross = 1000,
        ncross_unstable= 2000)



# ---------- save ----------
scan_dir = joinpath(SAVE_DATA_DIR_SCAN, "scan4/")
mkpath(scan_dir)
save_orbits_json(as_orbit_table(img), joinpath(scan_dir, "scan.json"))   # originals included (g = e)

# Tpar(r) = (s = orbits[(orbits.str .== r.parent), :]; s.T[argmin(abs.(s.E .- r.E))])
# bif_clean = filter(r -> abs(r.T - Tpar(r)) > 1e-3 * r.T, bif.branches)

save_orbits_json(orbits, joinpath(scan_dir, "scan.json"))
save_background_chunks(bg, joinpath(scan_dir, "background"); format = :bin,
                       box = (-0.51, 1.01, -0.58, 0.58))

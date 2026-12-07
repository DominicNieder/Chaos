# ==========================================================================================
#   symmetry_orbits.jl
#
#   All symmetry images of periodic orbits under  G = D₃ × {1, τ}   (|G| = 12)
#
#   Standard Hénon–Heiles
#       H = (px² + py²)/2 + (x² + y²)/2 + x²y − y³/3
#   section x = 0, sign(px) = px_sign, section coordinates v = (y, py).
#
#   Group elements act on u = (q, p) as   g·u = (A q, σ A p)
#       A ∈ D₃ = { rᵏ sʲ },  r = rotation by 2π/3,  s : x → −x   (k = 0,1,2;  j = 0,1)
#       σ = +1  (spatial symmetry)      φ_t(g·u) = g·φ_t(u)
#       σ = −1  (with time reversal τ)  φ_t(g·u) = g·φ_{−t}(u)
#   In both cases g maps the periodic orbit γ onto the periodic orbit through g·u₀
#   (same period T), so the image is found by integrating g·u₀ forward for one period.
#
#   Monodromy of the image:  M' = G M G⁻¹  (σ = +1),   M' = G M⁻¹ G⁻¹  (σ = −1).
#   Same trace and multipliers; base point differs from the stored section point.
#
#   Distinct images: the stabiliser  H = { h : h·u₀ ∈ γ }  is computed per orbit,
#   the images are the cosets gH, so #images = 12 / |H|.
# ==========================================================================================

using OrdinaryDiffEq, LinearAlgebra, DataFrames, JSON3, Base.Threads

const HH_TOL = 1e-12

# ---------------------------------- Hénon–Heiles core ----------------------------------

hh_V(x, y) = (x^2 + y^2) / 2 + x^2 * y - y^3 / 3

function hh_eom!(du, u, _, t)
    x, y, px, py = u
    du[1] = px
    du[2] = py
    du[3] = -x - 2x * y
    du[4] = -y - x^2 + y^2
end
hh_f(u) = (du = similar(u); hh_eom!(du, u, nothing, 0.0); du)

"(y, py) on x = 0  →  full state [x, y, px, py];  `nothing` if outside the energy surface."
function hh_lift(v, E; px_sign = 1)
    a = 2(E - hh_V(0.0, v[1])) - v[2]^2
    a < 0 && return nothing
    return [0.0, v[1], px_sign * sqrt(a), v[2]]
end

"""
    hh_crossings(u0, tmax; ncross, px_sign=1, rmax=5.0)

Section points (y, py) at x = 0 with sign(px) = px_sign. Stops after `ncross`
crossings, at `tmax`, or on escape (r > rmax). Returns `(pts, ts)`.
"""
function hh_crossings(u0, tmax; ncross = typemax(Int), px_sign = 1, rmax = 5.0, tol = HH_TOL)
    pts = Vector{Float64}[]
    ts  = Float64[]
    function hit!(integ)
        push!(pts, [integ.u[2], integ.u[4]])
        push!(ts, integ.t)
        length(pts) >= ncross && terminate!(integ)
    end
    sec = px_sign > 0 ?
          ContinuousCallback((u, t, i) -> u[1], hit!, nothing; save_positions = (false, false)) :
          ContinuousCallback((u, t, i) -> u[1], nothing, hit!; save_positions = (false, false))
    esc = DiscreteCallback((u, t, i) -> u[1]^2 + u[2]^2 > rmax^2, terminate!;
                           save_positions = (false, false))
    solve(ODEProblem(hh_eom!, u0, (0.0, tmax)), Vern9(); abstol = tol, reltol = tol,
          callback = CallbackSet(sec, esc),
          save_everystep = false, save_start = false, save_end = false)
    return pts, ts
end

# ---------------------------------- symmetry group ----------------------------------

"""
    hh_group()

The 12 elements of D₃ × {1, τ} as named tuples (; name, G, σ), G the 4×4 matrix.
Order: e, r, r², s, rs, r²s, τ, τr, τr², τs, τrs, τr²s.
"""
function hh_group()
    c, s = cos(2π / 3), sin(2π / 3)
    R = [c -s; s c]
    S = [-1.0 0.0; 0.0 1.0]                       # x → −x
    rname = ("", "r", "r²")
    els = NamedTuple[]
    for σ in (1, -1), j in 0:1, k in 0:2
        A    = R^k * S^j
        name = (σ < 0 ? "τ" : "") * rname[k+1] * (j == 1 ? "s" : "")
        push!(els, (; name = isempty(name) ? "e" : name,
                      G = [A zeros(2, 2); zeros(2, 2) σ * A], σ))
    end
    return els
end
const HH_GROUP = hh_group()

_index_of(G) = findfirst(g -> isapprox(g.G, G; atol = 1e-12), HH_GROUP)

"""
    on_orbit(sol, T, w; nsample=2000, tol=1e-7)

True if the state `w` lies on the periodic orbit given by the dense solution `sol` on [0, T].
Nearest sample, then Gauss–Newton in t on |u(t) − w|².
"""
function on_orbit(sol, T, w; nsample = 2000, tol = 1e-7)
    ts = range(0, T; length = nsample)
    t  = ts[argmin([norm(sol(t) .- w) for t in ts])]
    for _ in 1:8
        u  = sol(t)
        fu = hh_f(u)
        t  = mod(t - dot(u .- w, fu) / dot(fu, fu), T)
    end
    return norm(sol(t) .- w) < tol
end

"""
    stabilizer(u0, T; tol=1e-7)

BitVector over HH_GROUP: h is set iff h·u₀ lies on the orbit through u₀.
"""
function stabilizer(u0, T; tol = 1e-7)
    sol = solve(ODEProblem(hh_eom!, u0, (0.0, T)), Vern9(); abstol = HH_TOL, reltol = HH_TOL)
    return BitVector([on_orbit(sol, T, g.G * u0; tol) for g in HH_GROUP])
end

"Coset representatives of the stabiliser H (indices into HH_GROUP), in group order."
function coset_reps(stab::BitVector)
    covered = falses(length(HH_GROUP))
    reps = Int[]
    for (i, g) in enumerate(HH_GROUP)
        covered[i] && continue
        push!(reps, i)
        for (h, inH) in enumerate(stab)
            inH || continue
            covered[_index_of(g.G * HH_GROUP[h].G)] = true      # g·h ∈ gH
        end
    end
    return reps
end

# ---------------------------------- images of orbits ----------------------------------

"""
    symmetry_images(orbits; labels=unique(orbits.str), px_sign=1, rename=Dict(), dedup=1e-7)

For every row (E, v, T, str[, M, check]) with `str ∈ labels`:
  1. stabiliser H of the orbit in D₃ × {1, τ},
  2. one image per coset gH (representative g = first element of the coset),
  3. all section crossings of the image in one period.

Returned columns: E, v, T, str, g, k, nimg, stab[, M, check]
  str  = "A{g}" (or `rename["A{g}"]`), with suffix "_k" for the k-th crossing (k ≥ 2);
         the identity image keeps the original label "A".
  g    = name of the representative,  k = crossing index,
  nimg = 12/|H| distinct images,  stab = names of the elements of H joined by ",".
Images that never cross the section with sign(px) = px_sign give no rows
(they are still counted in nimg).
"""
function symmetry_images(orbits; labels = unique(orbits.str), px_sign = 1,
                         rename = Dict{String,String}(), dedup = 1e-7)
    sub  = filter(o -> o.str in labels, orbits)
    hasM = "M" in names(sub) && "check" in names(sub)
    res  = Vector{Vector{Any}}(undef, nrow(sub))

    @threads for i in 1:nrow(sub)
        o   = sub[i, :]
        acc = Any[]
        u0  = hh_lift(o.v, o.E; px_sign)
        if u0 === nothing
            @warn "could not lift orbit" str = o.str E = o.E
            res[i] = acc
            continue
        end
        stab = stabilizer(u0, o.T)
        reps = coset_reps(stab)
        stabnames = join([HH_GROUP[h].name for h in findall(stab)], ",")

        for gi in reps
            g = HH_GROUP[gi]
            # two periods: catches the crossing at t ≈ 0 / T, duplicates removed below
            pts, _ = hh_crossings(g.G * u0, 2o.T; px_sign)
            uniq = Vector{Float64}[]
            for w in pts
                any(q -> norm(q .- w) < dedup, uniq) || push!(uniq, w)
            end
            base = g.name == "e" ? o.str : "$(o.str){$(g.name)}"
            base = get(rename, base, base)
            for (k, w) in enumerate(uniq)
                lab = k == 1 ? base : base * "_$k"
                row = (E = o.E, v = w, T = o.T, str = lab, g = g.name, k = k,
                       nimg = length(reps), stab = stabnames)
                if hasM
                    Gm = g.G
                    Mi = g.σ > 0 ? Gm * o.M * inv(Gm) : Gm * inv(o.M) * inv(Gm)
                    row = merge(row, (M = Mi, check = o.check))
                end
                push!(acc, row)
            end
        end
        res[i] = acc
    end

    df = DataFrame(E = Float64[], v = Vector{Float64}[], T = Float64[], str = String[],
                   g = String[], k = Int[], nimg = Int[], stab = String[])
    hasM && (df.M = Matrix{Float64}[]; df.check = Bool[])
    for acc in res, r in acc
        push!(df, r)
    end
    return sort!(df, [:E, :str])
end

"Columns of the plain orbit table (E, v, T, str[, M, check]), e.g. for save_orbits_json."
as_orbit_table(df) = select(df, intersect(["E", "v", "T", "str", "M", "check"], names(df)))

"""
    symmetry_summary(img)

One line per (original label, E-range with constant symmetry): which stabiliser,
how many images. Changes in `stab` along E mark symmetry-breaking bifurcations.
"""
function symmetry_summary(img)
    base = [first(split(s, '{')) for s in img.str]
    d = unique(DataFrame(orbit = base, E = img.E, nimg = img.nimg, stab = img.stab))
    sort!(d, [:orbit, :E])
    out = DataFrame(orbit = String[], Emin = Float64[], Emax = Float64[], nimg = Int[], stab = String[])
    for gdf in groupby(d, :orbit)
        start = 1
        for j in 2:nrow(gdf)+1
            if j > nrow(gdf) || gdf.stab[j] != gdf.stab[start]
                push!(out, (gdf.orbit[start], gdf.E[start], gdf.E[j-1], gdf.nimg[start], gdf.stab[start]))
                start = j
            end
        end
    end
    return out
end

# ---------------------------------- extra background seeds ----------------------------------

"section point of orbit `s` at energy E (nothing if absent)"
function _point(img, s, E)
    i = findfirst(j -> img.str[j] == s && img.E[j] == E, 1:nrow(img))
    return i === nothing ? nothing : img.v[i]
end

"""
    extra_seeds(img, E; from, to, n_between=6, near, n_near=2, δ=0.01)

`n_between` seeds on the straight segment from→to (endpoints excluded) and `n_near`
seeds on a circle of radius δ around `near`. Seeds outside the energy surface are dropped.
"""
function extra_seeds(img, E; from, to, n_between = 6, near, n_near = 2, δ = 0.01, px_sign = 1)
    seeds = Vector{Float64}[]
    pf, pt = _point(img, from, E), _point(img, to, E)
    if pf !== nothing && pt !== nothing
        for s in range(0, 1; length = n_between + 2)[2:end-1]
            push!(seeds, (1 - s) .* pf .+ s .* pt)
        end
    else
        @warn "segment $from → $to missing at E = $E"
    end
    pn = _point(img, near, E)
    if pn !== nothing
        for j in 0:n_near-1
            θ = 2π * j / n_near
            push!(seeds, pn .+ δ .* [cos(θ), sin(θ)])
        end
    else
        @warn "$near missing at E = $E"
    end
    return filter(s -> hh_lift(s, E; px_sign) !== nothing, seeds)
end

"Integrates `extra_seeds` at every E (threaded). Returns a vector of (; E, seeds, pts)."
function extra_background(img, Es; ncross = 1000, tmax = 1e6, px_sign = 1, kw...)
    out = Vector{Any}(undef, length(Es))
    @threads for i in eachindex(Es)
        E     = Es[i]
        seeds = extra_seeds(img, E; px_sign, kw...)
        pts   = [first(hh_crossings(hh_lift(s, E; px_sign), tmax; ncross, px_sign)) for s in seeds]
        out[i] = (; E, seeds, pts)
    end
    return out
end

"One Float32 file (interleaved y, py) per energy + index.json (E, file, seeds, npts)."
function save_extra_background(extra, dir)
    mkpath(dir)
    index = Any[]
    for (i, x) in enumerate(extra)
        file = "extra_$(lpad(i, 4, '0')).bin"
        open(joinpath(dir, file), "w") do io
            for traj in x.pts, w in traj
                write(io, Float32(w[1]), Float32(w[2]))
            end
        end
        push!(index, (; E = x.E, file, seeds = x.seeds, npts = length.(x.pts)))
    end
    open(io -> JSON3.write(io, index), joinpath(dir, "index.json"), "w")
    return dir
end

# ==========================================================================================
#   higher_order_bifurcations.jl
#
#   Period-q orbits born from the followed period-1 orbits (A, B, C).
#
#   τ = tr(M) − 2  is the trace of the reduced 2×2 section monodromy (the 4×4 M has the
#   trivial pair λ = 1). A period-q orbit can branch off the parent where the transverse
#   multiplier is a q-th root of unity:
#
#        λ = exp(±2πi p/q)   ⇔   τ(E*) = 2 cos(2π p/q),      p/q ∈ {0/1} ∪ (0, 1/2]
#
#     q = 1  (τ =  2)  tangent / pitchfork  → new period-1 orbits
#     q = 2  (τ = −2)  period doubling
#     q = 3, 4         strong resonances
#     q ≥ 5            weak resonances: island chain (elliptic + hyperbolic period-q pair)
#
#   Pipeline
#     1. resonance_energies : E* from sign changes of τ(E) − 2cos(2πp/q), Farey p/q, q ≤ qmax
#     2. resonant_orbits_at : at E* ± ΔE, re-find the parent, seed rings around it, solve
#                             Tᵠ(v) = v with analyse_seed(·, q, ·) (exact period q only),
#                             remove the parent and duplicates (same orbit, other section point)
#     3. follow_branch      : continue each new orbit over the parent's energy grid
#
#   Uses from the H–H pipeline: SectionParams, set_energy!, analyse_seed, minPeriodicity,
#   in_section, orbit_table.
# ==========================================================================================

using LinearAlgebra, DataFrames, Base.Threads


# ------------------------------------------------------------------------------------------
#   The ONLY place a SectionParams is built. Adapt this line to the constructor in
#   monodromy_method.jl (it takes a 3rd positional argument there: SectionParams(E, p, ?; …)).
#   nfast = q  : the fast integrator must reach q crossings,  ndense ≥ q for minPeriodicity.
# ------------------------------------------------------------------------------------------
const PRM_THIRD_ARG = Ref{Any}(:both)       # monodromy_method.jl: SectionParams(E, p, :both; …)

section_params(E, p, q; tmax = 20_000.0) =
    SectionParams(E, p, PRM_THIRD_ARG[]; tmax, nfast = q, ndense = max(2q, 40),
                  save_everystep = false, save_start = false)

"Farey fractions p/q with q ≤ qmax in [0, 1/2]: (0,1), (1,qmax), …, (1,2)."
farey(qmax) = sort!([(p, q) for q in 1:qmax for p in 0:q÷2
                     if (p > 0 || q == 1) && gcd(p, q) == 1]; by = x -> x[1] / x[2])

reduced_trace(M) = tr(M) - 2

"""
    resonance_energies(orbits; labels=["A","B","C"], qmax=6, max_gap=10)

Energies E* where τ(E) of a branch crosses 2cos(2πp/q). Linear interpolation between
neighbouring rows; crossings over gaps > max_gap × median ΔE (failed points) are skipped.
Returns DataFrame(label, E, p, q, τc, i) with i the parent row just below E*.
"""
function resonance_energies(orbits; labels = ["A", "B", "C"], qmax = 6, max_gap = 10)
    out = DataFrame(label = String[], E = Float64[], p = Int[], q = Int[], τc = Float64[], i = Int[])
    for lab in labels
        sub = sort(filter(o -> o.str == lab && o.check, orbits), :E)
        nrow(sub) < 2 && continue
        τ  = reduced_trace.(sub.M)
        dE = _median(diff(sub.E))
        for (p, q) in farey(qmax)
            c = 2cos(2π * p / q)
            for i in 1:nrow(sub)-1
                a, b = τ[i] - c, τ[i+1] - c
                (isfinite(a) && isfinite(b) && a * b < 0) || continue
                sub.E[i+1] - sub.E[i] > max_gap * dE && continue
                E = sub.E[i] + a / (a - b) * (sub.E[i+1] - sub.E[i])
                push!(out, (lab, E, p, q, c, i))
            end
        end
    end
    return sort!(out, [:label, :E])
end
_median(x) = (s = sort(x); n = length(s); isodd(n) ? s[(n+1)÷2] : (s[n÷2] + s[n÷2+1]) / 2)


"""
    resonant_orbits_at(vpar, E, q, p; radii, nang, tmax, dup_tol)

At energy E: re-find the parent (period 1) from `vpar`, put `nang` seeds on circles of
`radii` around it and solve for exact-period-q orbits. Returns (; par, found) with
found = [(; v, T, sec)], sec = 2×q matrix of the orbit's section points.
"""
function resonant_orbits_at(vpar, E, q, p; radii = [0.005, 0.01, 0.02, 0.04], nang = 12,
                            tmax = 20_000.0, dup_tol = 1e-6)
    prm = section_params(E, p, q; tmax)
    par = try analyse_seed(vpar, 1, prm; str = "parent") catch; nothing end
    found = NamedTuple[]
    par === nothing && return (; par, found)

    for r in radii, k in 0:nang-1
        φ = 2π * k / nang
        s = par.v .+ r .* [cos(φ), sin(φ)]
        in_section(s, E, p) || continue
        o = try analyse_seed(s, q, prm; str = "new") catch; nothing end
        o === nothing && continue
        norm(o.v .- par.v) < 1e3 * dup_tol && continue                     # parent again
        any(f -> any(j -> norm(f.sec[:, j] .- o.v) < 1e3 * dup_tol, axes(f.sec, 2)), found) &&
            continue                                                       # same orbit
        mp = minPeriodicity(o.v, prm; search = q)
        mp.Nperiod == q || continue
        push!(found, (; v = o.v, T = o.T, sec = mp.pMap))
    end
    return (; par, found)
end


"""
    follow_branch(v0, T0, q, E0, Egrid, p; str, tmax, maxfail=5, jump_tol=0.05)

Continue a period-q orbit from (E0, v0) over the energies in `Egrid`, both directions.
A step is rejected if no orbit is found or the section point jumps by more than jump_tol;
the direction stops after `maxfail` consecutive rejections (typically: branch merges back
into the parent at the bifurcation, or undergoes its own bifurcation).
"""
function follow_branch(v0, T0, q, E0, Egrid, p; str, tmax = 20_000.0, maxfail = 5, jump_tol = 0.05)
    df  = orbit_table()
    push!(df, (; E = E0, v = v0, T = T0, str))
    prm = section_params(E0, p, q; tmax)
    for dir in (-1, 1)
        Es = dir < 0 ? sort(filter(<(E0), Egrid); rev = true) : sort(filter(>(E0), Egrid))
        v, fails = copy(v0), 0
        for E in Es
            set_energy!(prm, E)
            o = try analyse_seed(v, q, prm; str) catch; nothing end
            if o === nothing || norm(o.v .- v) > jump_tol
                (fails += 1) >= maxfail && break
                continue
            end
            fails = 0
            v = o.v
            push!(df, o)
        end
    end
    return sort!(df, :E)
end


"""
    bifurcation_branches(orbits; labels=["A","B","C"], qmax=6, p, ΔE=2e-3, sides=(-1, 1),
                         radii, nang=12, follow=true, ...)

Full pipeline. Threaded over the resonances.
Returns (; resonances, branches, log):
  resonances  DataFrame(label, E, p, q, τc, i)
  branches    DataFrame(E, v, T, str, parent, p, q, Ebif)
              str = "A_1/5a", "A_1/5b", …  (letters = distinct orbits found at that resonance)
  log         DataFrame(label, p, q, Ebif, side, nfound) — where something was / wasn't found
"""
function bifurcation_branches(orbits; labels = ["A", "B", "C"], qmax = 6,
                              p = (1.0, 1.0, 1.0), ΔE = 2e-3, sides = (-1, 1),
                              radii = [0.005, 0.01, 0.02, 0.04], nang = 12,
                              tmax = 20_000.0, dup_tol = 1e-6, follow = true,
                              maxfail = 5, jump_tol = 0.05, match_tol = 1e-3)
    res = resonance_energies(orbits; labels, qmax)
    println("$(nrow(res)) resonance crossings found")

    out  = Vector{DataFrame}(undef, nrow(res))
    logs = Vector{Vector{Any}}(undef, nrow(res))

    @threads for ir in 1:nrow(res)
        r     = res[ir, :]
        sub   = sort(filter(o -> o.str == r.label && o.check, orbits), :E)
        Egrid = sub.E
        df    = DataFrame(E = Float64[], v = Vector{Float64}[], T = Float64[], str = String[],
                          parent = String[], p = Int[], q = Int[], Ebif = Float64[])
        lg    = Any[]
        nbranch = 0

        for s in sides
            E = r.E + s * ΔE
            (first(Egrid) <= E <= last(Egrid)) || continue
            vpar = sub.v[argmin(abs.(Egrid .- E))]
            at   = resonant_orbits_at(vpar, E, r.q, p; radii, nang, tmax, dup_tol)
            nnew = 0
            for f in at.found
                # already covered by a branch followed from the other side?
                dup = false
                for g in groupby(df, :str)
                    j = argmin(abs.(g.E .- E))
                    abs(g.E[j] - E) < 2ΔE &&
                        any(k -> norm(f.sec[:, k] .- g.v[j]) < match_tol, axes(f.sec, 2)) &&
                        (dup = true; break)
                end
                dup && continue
                nbranch += 1; nnew += 1
                name = "$(r.label)_$(r.p)/$(r.q)$('a' + nbranch - 1)"
                br = follow ?
                     follow_branch(f.v, f.T, r.q, E, Egrid, p; str = name, tmax, maxfail, jump_tol) :
                     DataFrame(E = [E], v = [f.v], T = [f.T], str = [name])
                br.parent = fill(r.label, nrow(br))
                br.p      = fill(r.p, nrow(br))
                br.q      = fill(r.q, nrow(br))
                br.Ebif   = fill(r.E, nrow(br))
                append!(df, br)
            end
            push!(lg, (r.label, r.p, r.q, r.E, s, nnew))
        end
        out[ir]  = df
        logs[ir] = lg
    end

    branches = isempty(out) ? DataFrame() : sort!(reduce(vcat, out), [:str, :E])
    log = DataFrame(label = String[], p = Int[], q = Int[], Ebif = Float64[], side = Int[], nfound = Int[])
    for lg in logs, l in lg
        push!(log, l)
    end
    return (; resonances = res, branches, log)
end


"""
    plot_resonances(orbits, bif; labels=["A","B","C"], qmax=6)

τ(E) of every parent with the resonance levels 2cos(2πp/q) (dashed, labelled p/q),
the crossings E* (dots) and the energy ranges of the branches found (bars above).
"""
function plot_resonances(orbits, bif; labels = ["A", "B", "C"], qmax = 6, size = (1300, 800))
    f  = Figure(; size)
    ax = Axis(f[1, 1], xlabel = L"E", ylabel = L"\tau = \mathrm{tr}\,M - 2",
              title = "Resonances of the period-1 orbits (q ≤ $qmax)")
    for (p, q) in farey(qmax)
        c = 2cos(2π * p / q)
        hlines!(ax, [c]; color = (:gray50, 0.6), linestyle = :dash, linewidth = 1)
        text!(ax, minimum(orbits.E), c; text = "$p/$q", fontsize = 11, offset = (2, 2))
    end
    for (k, lab) in enumerate(labels)
        sub = sort(filter(o -> o.str == lab && o.check, orbits), :E)
        lines!(ax, sub.E, reduced_trace.(sub.M); color = pick_color(k), label = lab, linewidth = 2)
        r = filter(x -> x.label == lab, bif.resonances)
        scatter!(ax, r.E, r.τc; color = pick_color(k), markersize = 9, strokewidth = 1,
                 strokecolor = :white)
    end
    ylims!(ax, -4, 4)
    axislegend(ax; position = :rb)

    # energy ranges of the found branches
    if nrow(bif.branches) > 0
        axb = Axis(f[2, 1], xlabel = L"E", yticks = (1:0, String[]), title = "branches found")
        names_ = unique(bif.branches.str)
        for (j, nm) in enumerate(names_)
            g = filter(o -> o.str == nm, bif.branches)
            k = findfirst(==(g.parent[1]), labels)
            lines!(axb, [minimum(g.E), maximum(g.E)], [j, j]; linewidth = 4,
                   color = pick_color(k === nothing ? 1 : k))
            text!(axb, maximum(g.E), j; text = nm, fontsize = 10, offset = (4, -5))
        end
        linkxaxes!(ax, axb)
        rowsize!(f.layout, 2, Relative(0.3))
    end
    display(f)
    return f
end
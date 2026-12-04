using Base64, Statistics
using JLD2, JSON3

function _write_trajectory_data(path, variable_name, data, format)
    extension = if format === :json
        ".json"
    elseif format === :js
        ".js"
    else
        throw(ArgumentError("format must be :json or :js"))
    end

    _, path_extension = splitext(path)
    output_path = if isempty(path_extension)
        path * extension
    elseif lowercase(path_extension) == extension
        path
    else
        throw(ArgumentError("path extension must match format $format"))
    end

    mkpath(dirname(abspath(output_path)))
    open(output_path, "w") do io
        if format === :js
            print(io, "window.", variable_name, " = ")
        end
        JSON3.write(io, data)
        format === :js && println(io, ";")
    end
    return abspath(output_path)
end

"""
   save_trajectory_data(result, path; format=:json)

Save `result.phi` and `result.t` as JSON or as browser-loadable
`window.trajectoryData` JavaScript.
"""
function save_trajectory_data(result, path; format=:json)
    return _write_trajectory_data(
        path, "trajectoryData", (; t=result.t, phi=result.phi), format)
end

"""
   save_section_trajectory_data(result, path; format=:json)

Save section crossing times and coordinates as JSON or as browser-loadable
`window.sectionTrajectoryData` JavaScript.
"""
function save_section_trajectory_data(result, path; format=:json)
    data = (; t=result.sec_t, y=result.sec_y, py=result.sec_py)
    return _write_trajectory_data(path, "sectionTrajectoryData", data, format)
end

function save_section_boundary_data(result, path; format=:json)
    data = (; y=result.sec_y, py=result.sec_py)
    return _write_trajectory_data(path, "sectionBoundaryData", data, format)
end


save_trajectory_js(result, path) =
    save_trajectory_data(result, path; format=:js)

save_section_trajectory_js(result, path) =
    save_section_trajectory_data(result, path; format=:js)



function save_background_json(bg, path; format = :json, sigdigits = 6)
    r(x) = round.(x; sigdigits)
    data = [(E = row.E, pair = row.pair, y = r(row.y), py = r(row.py)) for row in eachrow(bg)]
    return _write_trajectory_data(path, "backgroundData", data, format)
end



const QMAX = 0xffff
quant(x, lo, hi) = round(UInt16, clamp((x - lo) / (hi - lo), 0, 1) * QMAX)
"p-quantile (0 ≤ p ≤ 1) without Statistics: the value at position p of the sorted data."
qtl(v, p) = partialsort(v, clamp(round(Int, p * (length(v) - 1)) + 1, 1, length(v)))
"""
    save_background_chunks(bg, dir; format=:bin, box=nothing, q=0.001)

One file per energy: header [ntraj::UInt32, (len::UInt32, pair::UInt32) × ntraj],
then interleaved (y, py)::UInt16, little-endian; plus index.json.
`box = (ylo, yhi, plo, phi)`; default: the q … 1−q quantiles of all finite points,
so escaping trajectories (E > 1/6) cannot stretch it. Points outside the box are dropped.
"""
function save_background_chunks(bg, dir; format = :bin, box = nothing, q = 0.001)
    mkpath(dir)
    pairs = sort(unique(bg.pair))
    if box === nothing
        ys  = filter(isfinite, reduce(vcat, bg.y))
        pys = filter(isfinite, reduce(vcat, bg.py))
        box = (qtl(ys, q), qtl(ys, 1 - q), qtl(pys, q), qtl(pys, 1 - q))
    end
    ylo, yhi, plo, phi = box
    (yhi > ylo && phi > plo) || error("degenerate box $box")
    inside(y, p) = isfinite(y) && isfinite(p) && ylo <= y <= yhi && plo <= p <= phi

    Es, files, dropped = sort(unique(bg.E)), String[], 0
    for (k, E) in enumerate(Es)
        sub  = bg[bg.E .== E, :]
        keep = [findall(i -> inside(r.y[i], r.py[i]), eachindex(r.y)) for r in eachrow(sub)]
        dropped += sum(length, sub.y) - sum(length, keep)

        io = IOBuffer()
        write(io, htol(UInt32(nrow(sub))))
        for (r, idx) in zip(eachrow(sub), keep)
            write(io, htol(UInt32(length(idx))), htol(UInt32(findfirst(==(r.pair), pairs) - 1)))
        end
        for (r, idx) in zip(eachrow(sub), keep), i in idx
            write(io, htol(quant(r.y[i], ylo, yhi)), htol(quant(r.py[i], plo, phi)))
        end
        bytes = take!(io)
        name  = @sprintf("%04d", k - 1)
        if format === :bin
            write(joinpath(dir, name * ".bin"), bytes);  push!(files, name * ".bin")
        else
            open(joinpath(dir, name * ".js"), "w") do f
                print(f, "bgChunk(", k - 1, ",\"", base64encode(bytes), "\");")
            end
            push!(files, name * ".js")
        end
    end
    @info "background chunks written" box dropped_points = dropped
    index = (; E = Es, box = (; ylo, yhi, plo, phi), pairs, files, qmax = Int(QMAX), format = string(format))
    return _write_trajectory_data(joinpath(dir, "index"), "bgIndex", index,
                                  format === :bin ? :json : :js)
end


"""
    save_scan_adaptive(scan_dir; qmax = 65535, pquantile = 0.999, max_per_orbit = 2000,
                       max_points = nothing, seed_step = 1, nx = 12)
 
Re-export a section scan saved by `collect_and_save_scan` with ONE BOX PER ENERGY.
Reads  `scan_dir/section_scan.jld2`  and writes  `scan_dir/background/`:
 
  index.json   { E, files, pairs, qmax, boxes: [{ylo, yhi, plo, phi}, …] }   (one box per file)
  0000.bin …   one file per energy, little-endian:
               ntraj::UInt32, (length::UInt32, pairIndex::UInt32) × ntraj,
               then (x_R, p_R)::UInt16 per point, quantised to that energy's box.
 
`encoding` (default :float32): points are written as (x_R, p_R)::Float32 (8 bytes),
exact to Float32 precision – no quantisation steps. :uint16 is the old compact format:
quantised to the box, precision (yhi − ylo)/qmax, which shows as banding in p_R when
the box is much taller than the frame on the slide. index.json records the encoding.
 
`pquantile` (default 0.999): the p_R range of a box is ±(that quantile of |p_R|);
points outside (near-collision spikes) are left out. A single spike would otherwise
stretch the box and put all other points on a few p_R levels. 1.0 keeps every point.
 
`max_per_orbit` (default 2000): keep only the first crossings of each orbit. The
Coulomb time scale shrinks like |E|^(-3/2), so a fixed tint gives deep energies
millions of crossings (slow to load and draw). With the first n crossings every
energy shows the orbits over the same number of returns. `nothing` keeps all.
 
`max_points` (e.g. 100_000): budget per energy. Each kept orbit gets its first
max_points ÷ (number of orbits) crossings (and at most `max_per_orbit`).
 
`seed_step` (e.g. 2): keep every seed_step-th seed of the nx × np seed grid in both
directions (relative_seeds: k = (ix − 1)·np + ip). 12 × 12 with seed_step = 2 → 36 orbits.
Pair names stay "seed-k" with the original k.
"""
function save_scan_adaptive(scan_dir; qmax = 65535, pquantile = 0.999, max_per_orbit = 2000,
                            max_points = nothing, seed_step = 1, nx = 8, encoding = :float32)
    encoding in (:float32, :uint16) || error("encoding must be :float32 or :uint16")
    data     = load(joinpath(scan_dir, "section_scan.jld2"))
    energies = data["energies"]
    sections = data["sections"]           # sections[i][seed] :: Vector{Point2f}
 
    out = joinpath(scan_dir, "background")
    mkpath(out)
    nseeds = maximum(length, sections; init = 0)
    pairs  = ["seed-$k" for k in 1:nseeds]
    files  = String[]
    boxes  = Dict{String,Float64}[]
 
    for (i, secs_all) in enumerate(sections)
        # ── which seeds (orbits) to keep: every seed_step-th in x and in p ──
        np_ = length(secs_all) ÷ nx
        chosen = [k for k in eachindex(secs_all) if isempty(secs_all[k]) == false &&
                  ((k - 1) ÷ np_) % seed_step == 0 && ((k - 1) % np_) % seed_step == 0]
        # ── how many crossings per orbit: first n ──
        cap = max_per_orbit === nothing ? typemax(Int) : max_per_orbit
        if max_points !== nothing && !isempty(chosen)
            cap = min(cap, max_points ÷ length(chosen))
        end
        secs = [k in chosen ? secs_all[k][1:min(end, cap)] : eltype(secs_all)() for k in eachindex(secs_all)]
        # ── box of this energy ──
        xs = Float64[q[1] for s in secs for q in s]
        ps = Float64[q[2] for s in secs for q in s]
        if isempty(xs)
            ylo, yhi, plo, phi = 0.0, 1.0, -1.0, 1.0
        else
            ylo, yhi = extrema(xs)
            if pquantile < 1
                P = quantile(abs.(ps), pquantile)
                plo, phi = -P, P
            else
                plo, phi = extrema(ps)
            end
        end
        # avoid a zero-width box (e.g. a single point)
        yhi - ylo > 0 || (ylo -= 0.5 * max(abs(ylo), 1e-12); yhi += 0.5 * max(abs(yhi), 1e-12))
        phi - plo > 0 || (plo -= 0.5 * max(abs(plo), 1e-12); phi += 0.5 * max(abs(phi), 1e-12))
 
        quant(v, lo, hi) = UInt16(clamp(round(Int, (v - lo) / (hi - lo) * qmax), 0, qmax))
        inside(q) = plo <= q[2] <= phi
 
        # ── trajectories kept at this energy ──
        kept = [(k, filter(inside, s)) for (k, s) in enumerate(secs)]
        kept = filter(t -> !isempty(t[2]), kept)
 
        name = lpad(i - 1, 4, '0') * ".bin"
        open(joinpath(out, name), "w") do io
            write(io, htol(UInt32(length(kept))))
            for (k, s) in kept
                write(io, htol(UInt32(length(s))), htol(UInt32(k - 1)))   # pair index, 0-based
            end
            for (_, s) in kept, q in s
                if encoding === :float32          # full Float32 precision, 8 bytes per point
                    write(io, htol(Float32(q[1])), htol(Float32(q[2])))
                else                              # 16-bit grid over the box, 4 bytes per point
                    write(io, htol(quant(q[1], ylo, yhi)), htol(quant(q[2], plo, phi)))
                end
            end
        end
        push!(files, name)
        push!(boxes, Dict("ylo" => ylo, "yhi" => yhi, "plo" => plo, "phi" => phi))
    end
 
    open(joinpath(out, "index.json"), "w") do io
        JSON3.write(io, Dict("E" => collect(Float64, energies), "files" => files,
                            "pairs" => pairs, "qmax" => qmax, "boxes" => boxes,
                            "encoding" => string(encoding)))
    end
    @info "wrote $(length(files)) sections with per-energy boxes to $out"
    return out
end


"""
    save_orbits_json(orbits, path; sigdigits = 8)

Write the orbit DataFrame (columns E, v, T, str; optionally M) as JSON, grouped by
family (str). If M exists, tr(M) is included. NaN/Inf become null.
"""
function save_orbits_json(orbits::AbstractDataFrame, path; sigdigits = 8)
    r(x) = isfinite(x) ? round(x; sigdigits) : nothing
    sorted = sort(orbits, :E)
    has_M  = "M" ∈ names(sorted)

    families = Dict(
        string(key.str) => merge(
            (E = r.(g.E), y = r.(first.(g.v)), py = r.(last.(g.v)), T = r.(g.T)),
            has_M ? (trM = r.(tr.(g.M)),) : (;))
        for (key, g) in pairs(groupby(sorted, :str)))

    mkpath(dirname(abspath(path)))
    open(path, "w") do io
        JSON3.write(io, (; families))
    end
    return abspath(path)
end


function save_sticky_json(res, path; sigdigits = 6)
    r(x) = round.(x; sigdigits)
    data = (; t  = round.(res.t; sigdigits = 10),
              x1 = r(getindex.(res.phi, 1)),
              x2 = r(getindex.(res.phi, 2)),
              sec = (; t = round.(res.sec_t; sigdigits = 10), y = r(res.sec_y), py = r(res.sec_py)))
    return _write_trajectory_data(path, "stickyData", data, :json)
end
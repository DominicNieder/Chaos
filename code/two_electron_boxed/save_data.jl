using Base64, Statistics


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
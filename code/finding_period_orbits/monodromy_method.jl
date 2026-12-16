import Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
using DynamicalSystems, OrdinaryDiffEq, LinearAlgebra, GLMakie, Random, JSON3, JLD2,
      NonlinearSolve, ADTypes, DataFrames, Dates, ProgressMeter, Printf, ColorSchemes, Base64
include("../styles/makie_theme.jl")
include("../models/henon_heiles.jl")
using .HenonHeiles

BLAS.set_num_threads(1)          # your linear algebra is 2x2; BLAS threads only compete

const CONFIG_DIR = joinpath(@__DIR__, "../sim_config/henon_heiles.json")
const DATA_DIR   = joinpath(@__DIR__, "../../data/henon-heiles/simulation/simn-y256-py0/")
const FIG_DIR    = joinpath(@__DIR__, "../../figures/henon-heiles/sep16-latex/")



const RGRID  = range(-2.0, 2.0, length = 840)
const EPOT   = [HenonHeiles.potential(x, y, (1.0,1.0,1.0)) for x in RGRID, y in RGRID]
const LEVELS = [0.001, 0.01, 0.05,  0.1,  0.166666,0.24,  0.6, 1.0, 1.5,2.3]# collect(logrange(5.0*0.009, 6.9*0.089, 10))


if false
    set_style!(:print)
    save_as = joinpath(FIG_DIR, "pot_contour.png")

    Fpot  = Figure(size = set_fig_size(0.8))
    axpot = Axis(Fpot[1,1], xlabel = "x", ylabel = "y", aspect = DataAspect())

    crange = extrema(LEVELS)
    contour!(axpot, RGRID, RGRID, EPOT; levels = LEVELS[1:1],   labels = false,
             colormap = CMAP_SEQ, colorrange = crange)
    contour!(axpot, RGRID, RGRID, EPOT; levels = LEVELS[2:end], labels = true,
             colormap = CMAP_SEQ, colorrange = crange)

    limits!(axpot, -1.25, 1.25, -1.25, 1.25)
    save(save_as, Fpot; pt_per_unit = 2)
end


const CC_TOL  = 1e-13
const INT_TOL = 1e-14
const PMAP_ROOT_TOL = 1e-11
const PMAP_PRIME_TOL = 1e-9
const OFFSET_X_SURFACESEC = 1e-13

mutable struct SectionParams1{IF, P}
    integ_fast  :: IF
    yf          :: Vector{Float64}
    pyf         :: Vector{Float64}
    tsf         :: Vector{Float64}
    nmax_fast   :: Ref{Int}
 
    E           :: Float64
    p           :: P
    tmax        :: Float64
end

mutable struct SectionParams{IF, ID, P}
    integ_fast  :: IF
    yf          :: Vector{Float64}
    pyf         :: Vector{Float64}
    tsf         :: Vector{Float64}
    nmax_fast   :: Ref{Int}
 
    integ_dense :: ID
    yd          :: Vector{Float64}
    pyd         :: Vector{Float64}
    tsd         :: Vector{Float64}
    nmax_dense  :: Ref{Int}

    E           :: Float64
    p           :: P
    tmax        :: Float64
end

set_energy!(prm::SectionParams, E) =(prm.E = E) 



const Row = @NamedTuple begin
    E::Float64 
    v::Vector{Float64}
    T::Float64
    str:: String
end
 
""" 
    E::Float64
    v::Vector{Float64}
    T::Float64
    str:: String
"""
orbit_table() = DataFrame(Row[])




"returns -> 1 := elliptic, 2 := hyperbollic (stable), 3 := hyperbollic (unstable), 4 := parabolic,"
function kind_index(τ; ε = 1e-6)
    abs(abs(τ) - 2) < ε && return 4   # parabolic
    abs(τ) < 2 && return 1            # elliptic
    τ > 0 ? 2 : 3                     # hyperbollic (unstable, stable)
end

const KIND_LS    = [:solid, :dash, :dashdot, :dot]
const KIND_MS    = [:circle, :xcross, :diamond, :utriangle]
const KIND_LABEL = ["elliptic", "hyperbolic", "inverse hyperbolic", "parabolic"]




px2(y, py, E, p)    = 2p[2] * (E - HenonHeiles.potential(0.0, y, p)) - py^2
in_section(v, E, p) = px2(v[1], v[2], E, p) > 0
pymax(y, E, p) = sqrt(max(0.0, 2 * p[2] * (E - HenonHeiles.potential(0.0, y, p))))



boundary(E,p) = HenonHeiles.section_boundary(HenonHeiles.section_boundary_ranges(E, p, 100)...)

"Lift (y, py) to a 4D state. Offset follows sign(px) -> no phantom t=0 crossing."
function lift(v, E, p; sgn = +1)
    a = px2(v[1], v[2], E, p)
    a <= 0 && return nothing
    return [OFFSET_X_SURFACESEC, v[1], sgn * sqrt(a), v[2]]
end




"""
    return sol.u
"""
function get_traj(u0, t;p=(1.0,1.0,1.0), abstol=INT_TOL, reltol=INT_TOL)
    prob = ODEProblem(HenonHeiles.equations!, u0, (0.0, t), p)
    sol  = solve(prob, Vern9(); abstol=abstol, reltol=reltol, dt=0.01)
    return sol.u
end

"""
    flow ϕₜ takes u(0) to u(t)
The equations are defined in HenonHeiles.equations!
p = (1,1,1) i.e. 
    α = 1
    m = 1
    w = 1
"""
function flow(u0, t; p=(1.0,1.0,1.0), abstol = INT_TOL, reltol = INT_TOL)
    return get_traj(u0, t; p=p, abstol = abstol, reltol = reltol)[end]
end

function monodromy(u0, t; p=(1.0,1.0,1.0), d=1e-7, abstol = INT_TOL, reltol = INT_TOL)

    M   = zeros(4, 4)
    for j in 1:4
        e = zeros(4); e[j] = d
        M[:, j] = (flow(u0 .+ e, t; p=p, abstol=abstol, reltol=reltol) .-
                   flow(u0 .- e, t; p=p, abstol=abstol, reltol=reltol)) ./ (2d)
    end
    return M
end

"return sol, pMap, tsd"
function section_trj(v, prm)
    u0 = lift(v, prm.E, prm.p)
    u0 === nothing && error("point $v outside energy boundary")

    empty!(prm.yd); empty!(prm.pyd); empty!(prm.tsd)
    reinit!(prm.integ_dense, u0)
    solve!(prm.integ_dense)
    sol = prm.integ_dense.sol
    return sol, permutedims([prm.yd prm.pyd]), copy(prm.tsd)
end

"""
    return (; phi=sol.u, t=sol.t, sec_y=y, sec_py=py, sec_t=ts)

calculates section trajectory as well as the trjactory
"""
function get_traj_and_map(u0, t; p=(1.0,1.0,1.0), abstol=INT_TOL, reltol=INT_TOL,
                      cc_tol=CC_TOL, dt=nothing)
    condition(u, t, integ) = u[1]

    y, py, ts = Float64[], Float64[], Float64[]
    affect_f!(integ) = begin
        push!(y, integ.u[2]); push!(py, integ.u[4]); push!(ts, integ.t)
    end
    cont_callback = ContinuousCallback(condition, affect_f!, nothing; abstol=cc_tol)
    prob = ODEProblem(HenonHeiles.equations!, u0, (0.0, t), p)

    sol = if dt === nothing
        solve(prob, Vern9(); abstol=abstol, reltol=reltol, callback=cont_callback)
    else
        solve(prob, Vern9(); abstol=abstol, reltol=reltol,
              callback=cont_callback, saveat=dt)
    end

    return (; phi=sol.u, t=sol.t, sec_y=y, sec_py=py, sec_t=ts)
end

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


"Find the smallest k with |T^k v - v| < tol.

returns named tuple (;traj, pMap, Nperiod, Tperiod)"
function minPeriodicity(v, prm; pmap_prime_tol = PMAP_PRIME_TOL, search = 40)
    prm.nmax_dense[] = search          # dense integrator only — no interference with T

    sol, trace, ts = section_trj(v, prm)

    for i in axes(trace, 2)
        if norm(v .- trace[:, i]) < pmap_prime_tol
            k = searchsortedfirst(sol.t, ts[i])
            return (; traj = sol.u[1:k], pMap = trace[:, 1:i],
                      Nperiod = i, Tperiod = ts[i])
        end
    end

    @warn "no closure within $search crossings" v pmap_prime_tol
    return (; traj = sol.u, pMap = trace, Nperiod = nothing, Tperiod = nothing)
end

"""
Build the fast (residuals) and dense (trajectories) integrators.
 
Returns the nmax Refs as well -- always construct `SectionParams` from these
returned Refs, never from freshly-made ones, or writes to `prm.nmax_*` will be
invisible to the callbacks.
"""
function integrator(p; 
    tmax = 20_000.0, kind=:fast, n = 1, cc_tol = CC_TOL, int_tol=INT_TOL, save_everystep = false, save_start = false)
    nmax = Ref(n)
    condition(u, t, integ) = u[1]
 
    # --- fast: no trajectory saved, terminates as soon as n crossings are in ---
    y, py, ts = Float64[], Float64[], Float64[]
    affect_f!(integ) = begin
        push!(y, integ.u[2]); push!(py, integ.u[4]); push!(ts, integ.t)
        length(y) ≥ n[] && terminate!(integ)
    end
    cont_callback   = ContinuousCallback(condition, affect_f!, nothing;
                                                    abstol = cc_tol)
    prob            = ODEProblem(HenonHeiles.equations!, zeros(4), (0.0, tmax), p)
    if kind == :dense
        integ      = init(prob, Vern9(); 
                            abstol = 1e-14, reltol = int_tol,
                            save_everystep = save_everystep, save_start = save_start,
                            callback = cont_callback)
    elseif kind == :fast
        integ      = init(prob, Vern9();
                            abstol = 1e-14, reltol = int_tol,
                            save_everystep = false, save_start = false,
                            callback = cont_callback)
    else
        error("kind must be :fast or :dense")
    end
    return (; integ, y, py, ts, nmax)
end

"""
Build the fast (residuals) and dense (trajectories) integrators.
 
If you want to look at the orbits in configuration space, set save_everystep = true in the dense integrator, and then use `section_trj` to get the trajectory.
"""
function create_integrators(p; 
             tmax = 20_000.0, nfast = 1, ndense = 40, 
             cc_tol = CC_TOL, int_tol = INT_TOL, 
             save_everystep = save_everystep, save_start = save_start)

    condition(u, t, integ) = u[1]
 
    # --- fast: no trajectory saved, terminates as soon as n crossings are in ---
    i_fast = integrator(p; tmax, kind=:fast, n=nfast, cc_tol, int_tol, save_everystep = false, save_start = false)
 
    # --- dense: saves the trajectory for plotting / period detection ---
    i_dense = integrator(p; tmax, kind=:dense, n=ndense, cc_tol, int_tol, save_everystep = save_everystep, save_start = save_start)
 
    return (; integ_fast = i_fast.integ, yf = i_fast.y, pyf = i_fast.py, tsf = i_fast.ts, nmax_fast = i_fast.nmax, integ_dense = i_dense.integ, yd = i_dense.y, pyd = i_dense.py, tsd = i_dense.ts, nmax_dense = i_dense.nmax)
end


function SectionParams(E, p, num_int; 
          tmax = 20_000.0, nfast = 1, ndense=40, 
          cc_tol = CC_TOL, int_tol = INT_TOL, save_everystep = true, save_start = true)
    # if num_int == :fast
    #     b = root_integrator(p; tmax, nfast, cc_tol = cc_tol, int_tol = int_tol, save_everystep = false, save_start = false)
    #     return SectionParams1(b.integ_fast, b.yf, b.pyf, b.tsf, b.nmax_fast, E, p, tmax)
    # elseif num_int == :dense
    #     b = root_integrator(p; tmax, nfast, cc_tol = cc_tol, int_tol = int_tol, save_everystep = seve_everystep, save_start = save_start)
    #     return SectionParams1(b.integ_fast, b.yf, b.pyf, b.tsf, b.nmax_fast, E, p, tmax)
    if num_int == :both
        b = create_integrators(p; tmax, nfast=nfast, ndense=ndense, cc_tol, int_tol, save_everystep = save_everystep, save_start = save_start)
        return SectionParams(b.integ_fast, b.yf, b.pyf, b.tsf, b.nmax_fast, b.integ_dense, b.yd, b.pyd, b.tsd, b.nmax_dense, E, p, tmax)
    else
        error("num_int must be :both")
    end
end

"n-th crossing of the section, starting from v. This is T^n(v)."
function T(v, n::Int, prm::SectionParams)
    u0 = lift(v, prm.E, prm.p)
    u0 === nothing && error("point $v outside energy boundary")
 
    n > prm.nmax_fast[] && (prm.nmax_fast[] = n)
 
    empty!(prm.yf); empty!(prm.pyf); empty!(prm.tsf)
    reinit!(prm.integ_fast, u0)
    solve!(prm.integ_fast)
 
    length(prm.yf) < n &&
        error("only $(length(prm.yf)) crossings in t < $(prm.tmax) (need $n)")
    return [prm.yf[n], prm.pyf[n]]
end

Fres(v, n, prm) = T(v, n, prm) - v


"Finite everywhere: TrustRegion probes outside the boundary and NaN poisons it."
function Fres_safe(v, n, prm::SectionParams)
    a = px2(v[1], v[2], prm.E, prm.p)
    a <= 0 && return fill(1.0 + 100 * sqrt(-a), 2)
    return Fres(v, n, prm)
end


function jacobian!(J, v, n, prm::SectionParams, d)
    E, p = prm.E, prm.p
    for (j, e) in enumerate(([d, 0.0], [0.0, d]))
        vp, vm = v .+ e, v .- e
        okp, okm = in_section(vp, E, p), in_section(vm, E, p)
        if okp && okm
            J[:, j] = (Fres(vp, n, prm) .- Fres(vm, n, prm)) ./ (2d)
        elseif okp
            J[:, j] = (Fres(vp, n, prm) .- Fres(v, n, prm)) ./ d       # forward
        elseif okm
            J[:, j] = (Fres(v, n, prm) .- Fres(vm, n, prm)) ./ d      # backward
        else
            error("both probes outside boundary at $v -- v is on the edge")
        end
    end
    return J
end

function jacobian(v,n,prm,d)
    J    = zeros(2, 2)
    jacobian!(J,v,n,prm,d)
end

function get_DT(v,n,prm; d=1e-7)
    I+jacobian(v,n,prm, d) 
end




function find_orbit(v0, n, prm;
                    N_max = 100, d = 1e-7, tol = PMAP_ROOT_TOL, 
                    max_backtrack = 30, dmax = 0.05, verbose = false)
 
 
    v    = collect(float.(v0))
    hist = zeros(2, N_max)
    J    = zeros(2, 2)
 
    fail(i, rn, msg) = (v = v, DT = nothing, converged = false,
                        history = hist[:, 1:max(i, 0)], resnorm = rn, comment = msg)
 
    in_section(v, prm.E, prm.p) || return fail(0, Inf, "seed outside energy boundary")
 
    r  = Fres(v, n, prm)
    rn = norm(r)
 
    for i in 1:N_max
        hist[:, i] = v
 
        if rn < tol
            jacobian!(J, v, n, prm, d)          # evaluated AT the root
            DT = J + I
            return (v = v, converged = true,
                    history = hist[:, 1:i], resnorm = rn,
                    comment = "|r| = $rn  det(DT) = $(det(DT))")
        end
 
        jacobian!(J, v, n, prm, d)
        κ = cond(J)
        κ > 1e12 && @warn "ill-conditioned Jacobian" iterate=i cond=κ
 
        step = J \ r
        sn   = norm(step)
        sn > dmax && (step .*= dmax / sn)     # cap: keeps Newton local
 
        λ, accepted = 1.0, false              # MUST start false
        for _ in 1:max_backtrack
            vnew = v .- λ .* step
            rnew = in_section(vnew, prm.E, prm.p) ? Fres(vnew, n, prm) : nothing
            if rnew !== nothing && norm(rnew) < rn
                v, r, rn, accepted = vnew, rnew, norm(rnew), true
                break
            end
            λ /= 2
        end
        verbose && println("  it $i  |r| = $rn  lambda = $λ  cond = $κ")
        accepted || return fail(i, rn, "line search stalled at |r| = $rn")
    end
    fail(N_max, rn, "$N_max iterations exhausted, |r| = $rn")
end


"""
    return (v = sol.u, DT = nothing, converged = true, resnorm = norm(sol.resid),
            history = zeros(2, 0), comment = (sol.retcode)  det(DT) = (det(DT)))

NonlinearSolve variant. AutoFiniteDiff is mandatory: the ODE callback rejects Duals.
"""
function solve_orbit(v0, n, prm; tol = PMAP_ROOT_TOL, maxiters = 300)
    v = collect(float.(v0))
    in_section(v, prm.E, prm.p) ||
        return (v = v, converged = false, resnorm = Inf,
                history = zeros(2, 0), comment = "seed outside boundary")
 
    prob = NonlinearProblem((w, q) -> Fres_safe(w, n, q), v, prm)
    sol  = solve(prob, TrustRegion(autodiff = AutoFiniteDiff(fdtype = Val(:central)));
                 abstol = tol, maxiters)
 
    ok = SciMLBase.successful_retcode(sol) && in_section(sol.u, prm.E, prm.p)
    ok || return (v = sol.u, converged = false,
                  resnorm = norm(sol.resid), history = zeros(2, 0),
                  comment = "$(sol.retcode)")
 
    # DT = get_DT(sol.u, n, prm)
    return (v = sol.u, converged = true, resnorm = norm(sol.resid),
            history = zeros(2, 0), comment = "$(sol.retcode)")
end

"""
    returns a row to the orbit
    return (; E = prm.E, v = res.v, str, T)
"""
function analyse_seed(v0, n, prm; str = "seed",
                      pmap_root_tol = PMAP_ROOT_TOL, pmap_prime_tol= PMAP_PRIME_TOL, maxiters=300)
    res = solve_orbit(v0, n, prm, tol=pmap_root_tol, maxiters=maxiters)
    # println(res.resnorm, res.comment)
    res.converged || return nothing
    
    min_period = minPeriodicity(res.v, prm; pmap_prime_tol = pmap_prime_tol, search = 40)
    min_period.Nperiod === nothing && return nothing
    T = min_period.Tperiod
    return (; E = prm.E, v = res.v, str, T)
end


function get_eigenvals(M)
    c = tr(M)/2 - 1
    δ = sqrt(Complex(c^2 - 1))
    (c + δ, c - δ)
end


"True if v coincides with ANY section point of an already-catalogued orbit."
function already_found(df, v, prime; pmap_prime_tol = PMAP_PRIME_TOL)
    v === nothing && return false
    for o in eachrow(df)
        o.prime == prime || continue
        any(i -> norm([o.sec_y[i], o.sec_py[i]] .- v) < pmap_prime_tol, eachindex(o.sec_y)) &&
            return true
    end
    return false
end




"creating the initial points from where the search starts from"
function section_grid(E, p; ny = 10, npy = 10, margin = 0.03)
    roots = real.(filter(r -> abs(imag(r)) < 1e-10, HenonHeiles.limit_of_initial_y0(E, p)))
    sort!(roots)
    ymin, ymax = roots[1], roots[2]      # the two turning points bounding the well
    dy = margin * (ymax - ymin)
    seeds = Vector{Float64}[]
    for y in range(ymin + dy, ymax - dy, length = ny)
        pm = pymax(y, E, p)
        pm <= 0 && continue
        for s in range(0 + margin, 1 - margin, length = npy)
            push!(seeds, [y, s * pm])
        end
    end
    seeds
end



"""
    Takes a bunch of seed and finds the periodic orbit to each seed. If the orbit is found, it is added to the df. The df is returned at the end.
"""
function sweep!(df::AbstractDataFrame, seeds, n, prm; pmap_root_tol = PMAP_ROOT_TOL, verbose = false)
    @showprogress dt = 1 desc = "E=$(round(prm.E; digits = 4)) n=$n" for v0 in seeds
        orb = try
            analyse_seed(v0, n, prm; str="seed", pmap_root_tol = pmap_root_tol)
        catch e
            verbose && @warn "seed failed" seed = v0 exception = e
            continue
        end
        orb===nothing || push!(df, orb)
    end
    return df
end



 

"""
finding three base orbits at energy
    return
    (;orb=(; df, timing, seeds), fig=(f, ax))
"""
function get_obrits_ABC(;
    p            = (1.0, 1.0, 1.0),
    Emin         = 0.01,
    nfast        = 1,              # crossings the dense integrator may take
    ndense       = 2,
    tmax         = 100_000.0,
    seeds = [[0.0,0.23], [0.2, 0.3], [0.3, 0.0]],
    orbit_str = ["A", "B", "C"],
    cmap      = COLOR_SCHEME,
    display_figure=false,
    show_figure=true
    )
    #seeds =  section_grid(E, p; ny = 3, npy = 3, margin = 0.03)
    any(!,[in_section(vi, Emin, p) for vi in seeds]) && error("some seeds are outside the energy boundary")

    
    prm = SectionParams(Emin, p, :both; tmax, nfast, ndense, save_everystep = false, save_start = false)
    df  = orbit_table()
    timing = DataFrame(E = Float64[], n = Int[], nseeds = Int[],
                       found = Int[], secs = Float64[])

    before = nrow(df)
    secs = @elapsed for i in axes(seeds, 1)
        v0 = seeds[i]

        sol = analyse_seed(v0, nfast, prm;str=orbit_str[i])
        sol !== nothing && push!(df, sol)
    end 
    push!(timing, (Emin, nfast, length(seeds), nrow(df) - before, secs))

    if display_figure  # surface section of the 
        cABC = [pick_color(i,cmap) for i in 1:3]
        der_rand =  boundary(Emin, p)
        f = Figure(size=(1400,900))
        ax = Axis(f[1, 1], xlabel = "y", ylabel = "py", title = "E=$(round(Emin, digits=4)) orbtis A, B, C")
        vs = Point2f.([o.v[1] for o in eachrow(df)], [o.v[2] for o in eachrow(df)])
        scatter!(ax, vs, color = cABC, markersize = 6, alpha = 1)
        annotation = ["$(orbit_str[i]), T=$(round(o.T, digits=3))" for (i, o) in enumerate(eachrow(df))]
        text!(ax, vs, text=annotation, fontsize = 14, color = INK, align = (:left, :bottom), offset = (5, 5))

        scatter!(ax, Point2f.(vs), markersize = 5, color = INK, alpha = 0.7)
        scatter!(ax, der_rand, markersize = 3, color = INK)
        show_figure && display(f)
        return (;orb=(; df, timing, seeds), fig=(f, ax))
    else
        return (;orb=(; df, timing, seeds), fig=nothing)
    end
end


function save_section_scan_figs(orbs, dir, p; style=:dark, fig_size=set_fig_size(0.8))
    set_style!(style)
    colors = Dict("A" => pick_color(1), "B" => pick_color(2), "C" => pick_color(3))
    mkpath(dir)

    for e in sort(unique(orbs.E))
        sub = orbs[orbs.E .== e, :]
        f  = Figure(size=fig_size)
        ax = Axis(f[1, 1], title="Surface of section, E = $(round(e, digits=6))",
                  xlabel=L"x_2", ylabel=L"p_2")

        scatter!(ax, boundary(e, p), color=INK, markersize=2)

        for g in groupby(sub, :str)
            s   = first(g.str)
            pts = Point2f.(first.(g.v), last.(g.v))
            scatter!(ax, pts; color=get(colors, s, :grey),
                     markersize=haskey(colors, s) ? 5 : 2)
        end

        save(joinpath(dir, "$(round(e, digits=7)).svg"), f, backend=CairoMakie)
    end
end


"""
    follow the orbits A, B, C from low energies upward. The goal is to trace the Monodromy matrix as a function of energy. 
    Start at Energy E=0.11
    return orbs0
"""
function follow_ABC!(orbs0, Es; 
                 p=(1.0,1.0,1.0), tmax = 100_000.0, nfast = 1, ndense = 1, verbose = false)
    prm = SectionParams(orbs0.E[1], p, :both; tmax, nfast, ndense, save_everystep = false, save_start = false)

    for o in collect(eachrow(orbs0))
        v0          = o.v
        orbit_label = o.str
        df          = orbit_table()
        misses      = 0
        e_prev      = orbs0.E[1]
        @showprogress dt=1 desc="orbit $orbit_label" for e in Es[2:end]
            set_energy!(prm, e)
            sol = try
                v0 = v0 .* sqrt(e / e_prev)
                analyse_seed(v0, nfast, prm; str = orbit_label)
            catch err
                verbose && @warn "step failed" orbit=orbit_label E=e exception=err
                nothing
            end
            if sol === nothing
                misses += 1
                misses ≥ 3 && (verbose && @info "orbit $orbit_label lost near E=$e"; break)
                continue
            end
            misses = 0
            push!(df, sol)
            v0 = sol.v; e_prev = e 
        end
        append!(orbs0, df)
    end
    return (; orb = orbs0)
end


"""
    return (;M, check)

    This takes care of (NaN or Inf) ∈ M
"""
function monodrome(orbits; p = (1.0,1.0,1.0), verbose=false)
    M    = Vector{Matrix{Float64}}(undef, nrow(orbits))
    check = falses(nrow(orbits))

    @showprogress dt=1 desc="monodromy" for (i, o) in enumerate(eachrow(orbits))
        Mat = try
            monodromy(lift(o.v, o.E, p), o.T; p=p)
        catch err
            verbose && @warn "monodromy failed" E=o.E str=o.str exception=err
            fill(NaN, 4, 4)
        end
        sane     = !(any(isnan, Mat) || any(isinf, Mat)) && abs(det(Mat) - 1.0) < 0.01
        M[i]     = sane ? Mat : fill(NaN, 4, 4)
        check[i] = sane    
    end

    return (; M, check)
end


"
appends .M and .check to orbits

    orbits.mono.M:: Matrix
    orbits.mono.check:: Bool(sensible matrix)
"
function append_monodrome(orbits::DataFrame)
    orb = copy(orbits)
    mono = monodrome(orbits)
    orb.M     = mono.M
    orb.check = mono.check
    return orb
end


function eigen_tr(M)
    τ = tr(M)
    p= (τ-2)
    return p/2 .+ (1,-1) .* sqrt(Complex((p/2)^2-1))
end

"
    M -> Monodromy matrix
    λ -> max(eigenvalues(M))
    T -> period of periodic orbit
    returns |α|T:: lyapunof exponent to λ= exp(|α|T)
"
get_lyapunov(M::Matrix, T)   = get_lyapunov(eigvals(M), T)
get_lyapunov(λs::AbstractVector, T) = log(maximum(abs.(λs))) 

get_phase2(M::Matrix)          = get_phase2(eigen_tr(M))
get_phase2(λs)                 =  abs(angle(λs[1]))

# function get_phase(λs::AbstractVector; trivial_tol = 1e-6)
#     transverse = filter(λ -> abs(λ - 1) > trivial_tol, λs)
#     isempty(transverse) && return 0.0
#     λ = argmax(imag, transverse)
#     return angle(λ)
# end
# get_phase(M::Matrix) = get_phase(eigvals(M))

function ABC_energy_trace(;nup=1000,ndown=1000)
    p            = (1.0, 1.0, 1.0)
    E_fix        = 0.11  # this is the one I fixed
    E_max        = 1/6 +0.001
    Es_up        = collect(range(E_fix, E_max, nup))[2:end]
    E_min        = 0.01
    Es_down      = sort(collect(range(E_min, E_fix, ndown))[1:end-1]; rev=true)
    nfast        = 1              # crossings the dense integrator may take
    ndense       = 2
    tmax         = 100_000.0
    seeds = [[0.0,0.23], [0.2, 0.3], [0.3, 0.0]]
    orbit_str = ["A", "B", "C"]

    # starting point to follow A, B and C orbit
    res = get_obrits_ABC(p = p, 
                        Emin = E_fix,
                        nfast = nfast, 
                        ndense = ndense, 
                        tmax = tmax,
                        seeds = seeds,
                        orbit_str = orbit_str, 
                        display_figure = false)

    orb_ABC_up, orb_ABC_down=copy(res.orb.df), copy(res.orb.df)  # copy for clean split of variables 


    follow_ABC!(orb_ABC_down,   Es_down)  # follow to lower energy
    follow_ABC!(orb_ABC_up,     Es_up)    # follow to higher energy

    all_ABC = vcat(orb_ABC_down,orb_ABC_up)
    sort!(all_ABC,[:E, :T])

    return (; all_ABC)
end


"""
    Show the orbits in configuration space. The orbits are taken from the DataFrame res, which is the result of the energy sweep. The style is a Dict that contains the style of the plots. The function returns a NamedTuple with the figures and axes of the orbits A, B and C.
"""
function show_orbits_In_Config(res::DataFrame; style=:print, n_trajectories=20, save_figs = true)
    df = sort(copy(res), [:E])
    println("="^72)
    n_trajectories > 0 || throw(ArgumentError("n_trajectories must be positive"))
    function showOrbit(label)
        os = sort(filter(o -> o.str == label, df), [:E])
        isempty(os) && error("no orbit found for label $label")

        n_samples = min(n_trajectories, nrow(os))
        target_energies = range(first(os.E), last(os.E), length=n_samples)
        selected_indices = Int[]
        previous_index = 0
        for (sample_index, target_energy) in enumerate(target_energies)
            last_index = nrow(os) - (n_samples - sample_index)
            candidates = (previous_index + 1):last_index
            index = candidates[argmin(abs.(os.E[candidates] .- target_energy))]
            push!(selected_indices, index)
            previous_index = index
        end

        v0s = os.v[selected_indices]
        Es  = os.E[selected_indices]
        Ts  = os.T[selected_indices]
        p   = (1.0, 1.0, 1.0)
        set_style!(style)
        f = Figure(size =set_fig_size(0.8))
        c= label == "A" ? pick_color(1) : label == "B" ? pick_color(2) : pick_color(3)
        ax = Axis(f[1, 1], xlabel = "x", ylabel = "y", title = "orbit $label")
        contour_grid = range(-3.0, 3.0, length = 1260)
        contour_potential = [HenonHeiles.potential(x, y, p) for x in contour_grid, y in contour_grid]
        contour_levels = [LEVELS..., collect(3.0:30.0)...]
        contour!(ax, contour_grid, contour_grid, contour_potential;
            levels=contour_levels, color=:gray40)
        limits!(ax, -3.0, 3.0, -3.0, 3.0)
        for (i, v0) in enumerate(v0s)
            line_alpha =0.8 # 0.2 + 0.8 * (i - 1) / max(length(v0s) - 1, 1)
            get_traj(lift(v0, Es[i], p), Ts[i]; p=p, abstol = INT_TOL, reltol = INT_TOL) |> u -> begin
                xs = [u[j][1] for j in axes(u, 1)]
                ys = [u[j][2] for j in axes(u, 1)]
                lines!(ax, xs, ys; color = c, linewidth = 1.5, alpha = line_alpha)
            end
        
        end
        return (;f, ax)
    end
    A = showOrbit("A"); B = showOrbit("B"); C = showOrbit("C")
    if save_figs
        nameA= joinpath(FIG_DIR, "orbits_A_config_space.svg")
        nameB= joinpath(FIG_DIR, "orbits_B_config_space.svg")
        nameC= joinpath(FIG_DIR, "orbits_C_config_space.svg")
        save(nameA, A.f)
        save(nameB, B.f)
        save(nameC, C.f)
    end
    return (; A, B, C)
end

"""
Creats figures based on the data of the monodromy matrix and the periodic orbits (A, B, C) found in the energy sweep. The figures are saved in the FIG_DIR.
"""
function graphs(res::DataFrame; save_as_svg = true, cmap = COLOR_SCHEME)
    df = sort(copy(res), [:E])
    println("="^72)


    function fig_for(label, df)
        sub        = filter(o -> o.str == label, df)

        Ms, check  = ("M" ∈ names(sub) && "check" ∈ names(sub)) ? (sub.M, sub.check) : monodrome(sub)
        Es         = sub.E[check]
        eigmat     = reduce(hcat, eigvals.(Ms[check]))'   # rows = energy, cols = branch j=1:4
        eigs       = [eigen_tr(M) for M in Ms[check]]
        lyp        = map((λs,T) -> get_lyapunov(collect(λs),T), eigs, sub.T[check])
        traces      = [tr(m) for m in Ms[check]]
        θs         = [get_phase2(collect(λs)) for λs in eigs] ./2pi
        data = (;Es, eigmat, eigs, lyp, traces, theta=θs)
        fλ  = Figure(size = set_fig_size(0.8))        
        fΘ  = Figure(size = set_fig_size(0.8))
        fLy = Figure(size = set_fig_size(0.8))
        fTr = Figure(size = set_fig_size(0.8))      

        # Lyapunov exponents of (monodrome) Map 
        axLy = Axis(fLy[1,1], xlabel = "E", ylabel = L"|α|T", title = "orbit $label")  
        # trace of Monodromy
        axTr = Axis(fTr[1,1], ylabel = "tr(M)")
        hlines!(axLy,[1.0], color=INK, linewidth=5, linestyle = :dash)
        lines!(axLy, Es, lyp)
        lines!(axTr, Es, traces)

        # Θ plot -> for theta = p//q, p,q∈N, bifurcation happens
        pdivq = [0, 1/7, 1/6, 1/5, 1/4, 2/7, 1/3, 2/5, 3/7, 1/2]
        yticks = ["0", L"\frac{1}{7}", L"\frac{1}{6}", L"\frac{1}{5}", L"\frac{1}{4}",
              L"\frac{2}{7}", L"\frac{1}{3}", L"\frac{2}{5}", L"\frac{3}{7}", L"\frac{1}{2}"]
        axΘ = Axis(fΘ[1,1], xlabel = "E", ylabel = L"Θ/2π", title = "orbit $label",
               yticks = (pdivq, yticks), yticklabelcolor = INK,
               yticklabelsize = 9, yaxisposition = :left)
        lines!(axΘ, Es, θs)
        hlines!(axΘ, pdivq[2:end], linestyle=:dot, color=INK)

        
        # eigenvalues λ, 1/λ
        axλ = Axis(fλ[1,1], xlabel = "E", ylabel = "Re(λ) and Im(λ)", title = "orbit $label")


        lines!(axλ, Es, real.(first.(eigs)); color = pick_color(1, cmap), linewidth = 2, linestyle = :solid)
        lines!(axλ, Es, imag.(first.(eigs)); color = pick_color(1, cmap), linewidth = 2, linestyle = :dash)
        lines!(axλ, Es, real.(last.(eigs)); color = pick_color(2, cmap), linewidth = 2, linestyle = :solid)
        lines!(axλ, Es, imag.(last.(eigs)); color = pick_color(2, cmap), linewidth = 2, linestyle = :dash)
            # text!(ax, Es[end], real(eigmat[end, j]); text = "λ$j",
            #       color = pick_color(j, cmap), align = (:left, :center), offset = (6, 0), fontsize = 13)
 

        style_elems  = [LineElement(color = :gray70, linestyle = :solid, linewidth = 2),
                        LineElement(color = :gray70, linestyle = :dash,  linewidth = 2)]
        branch_elems = [LineElement(color = pick_color(j, cmap), linewidth = 2) for j in axes(eigmat, 2)]
        axislegend(axλ,
                   [style_elems, branch_elems],
                   [["Re(λ)", "Im(λ)"], ["λ$j" for j in [1,2]]],
                   ["Component", "Branch"];
                   position = label == "C" ? :lt : :lt,
                   orientation = :horizontal)

        label == "C" && ylims!(axλ, -2, 2.0)
        if save_as_svg 
            namefλ  = joinpath(FIG_DIR, "orbit_$(label)_eigenvalues.svg")
            namefLy = joinpath(FIG_DIR, "orbit_$(label)_lyapunov.svg")
            namefΘ  = joinpath(FIG_DIR, "orbit_$(label)_theta.svg")
            namefTr = joinpath(FIG_DIR, "orbit_$(label)_trace.svg")
            save(namefλ,  fλ,  backend=CairoMakie)
            save(namefLy, fLy, backend=CairoMakie)
            save(namefΘ,  fΘ,  backend=CairoMakie)
            save(namefTr, fTr, backend=CairoMakie)
        end
        (; fλ, axλ, fLy, axLy, fΘ, axΘ, fTr, axTr, data)
    end

    A, B, C = fig_for("A",df), fig_for("B",df), fig_for("C",df)
    return (; A, B, C)
end


"to look inside a 3D plot"
function mask_positive_x(pts::Vector{Point3f})
    out = Point3f[]
    for pt in pts
        if pt[1] <= 0
            push!(out, pt)
        elseif !isempty(out) && !isnan(out[end][1])
            push!(out, Point3f(NaN, NaN, NaN))   # lines! breaks on NaN
        end
    end
    out
end

function halo_lines!(ax, pts; color, linewidth = 3.5, halo_color = (:black,0.5), halo_width = 0.5)
    lines!(ax, pts, color = halo_color, linewidth = linewidth + halo_width)  # dark cover
    lines!(ax, pts, color = color,      linewidth = linewidth)              # colored core
end



"""
    I want a function that generates the the (p,q)-orbits. It is my goal to see or visualize the torus of my preiodic orbits.
"""
function tori(orbits; labels = unique(orbits.str), p = (1.0, 1.0, 1.0),
               n_periods = 1, n_unst_perido = 10, n_per_shell = 4,
               shell_radius = 3e-3, n_shells = 2,
               colors = COLOR_SCHEME, fig_size = (1400, 1000),
               azimuth = 0.0, elevation = 0.05, perspectiveness = 0.0, mask=false)
 
    df = sort(copy(orbits), [:E])
 
    function torus_of(label)
        sub = filter(o -> o.str == label, df)
        isempty(sub) && error("no orbit found for label $label")
        o = sub[5000, :]                        # reference (E, T, v) for this branch
        E, T, v = o.E, o.T, o.v
        println(o.str)
        u0   = lift(v, E, p)
        u0 === nothing && error("orbit $label: seed lies outside the energy boundary")
        core = get_traj(u0, T; p = p, abstol = INT_TOL, reltol = INT_TOL)
 
        shell = Vector{Vector{Float64}}[]
        for k in 0:(n_per_shell - 1), n in 1:n_shells
            θ   = 2π * k / n_per_shell
            δv  = v .+ n .* shell_radius .* [cos(θ), sin(θ)]
            in_section(δv, E, p) || continue
            u0k = lift(δv, E, p)
            u0k === nothing && continue
            if "B" == label
                push!(shell, get_traj(u0k, n_unst_perido * T; p = p, abstol = INT_TOL, reltol = INT_TOL))
            else
                push!(shell, get_traj(u0k, n_periods * T; p = p, abstol = INT_TOL, reltol = INT_TOL))
            end
        end
 
        return (; label, E, T, core, shell)
    end

    results = [torus_of(lbl) for lbl in labels]
 
    fig = Figure(size = set_fig_size(0.8))
    # ax  = Axis3(fig[1, 1], xlabel = L"x", ylabel = L"y", zlabel = L"p_x",
    #             title = "Invariant tori around the periodic orbits")
    ax = Axis3(fig[1, 1], xlabel = L"x", ylabel = L"y", zlabel = L"p_x",
               azimuth = azimuth, elevation = elevation,
               perspectiveness = perspectiveness)
    x_plane = -0.55
    y_plane = -0.55
    px_min = minimum(
        minimum(u[3] for u in traj)
        for r in results for traj in (r.core, r.shell...)
    ) - 0.05
    px_max = maximum(
        maximum(u[3] for u in traj)
        for r in results for traj in (r.core, r.shell...)
    ) + 0.05

    function projected_path(traj, map_point)
        points = Point3f[]
        for state in traj
            if mask && state[1] > 0
                if !isempty(points) && !isnan(points[end][1])
                    push!(points, Point3f(NaN, NaN, NaN))
                end
            else
                push!(points, map_point(state))
            end
        end
        return points
    end

    contour!(ax, RGRID, RGRID, EPOT;
            levels=LEVELS,
            color=:gray40,
            linewidth=5.2,
            transformation=(:xy, px_min))
    for (i, r) in enumerate(results)
        c = colors[mod1(i, length(colors))]
        for traj in r.shell
            pts = Point3f.(getindex.(traj, 1), getindex.(traj, 2), getindex.(traj, 3))
            mask && (pts = mask_positive_x(pts))
            lines!(ax, pts; color = (c, 0.4))                  # no label: stays out of the legend

            lines!(ax, projected_path(traj, u -> Point3f(u[1], u[2], px_min));
                   color = (c, 0.25), linewidth = .5)
            lines!(ax, projected_path(traj, u -> Point3f(x_plane, u[2], u[3]));
                   color = (c, 0.25), linewidth = .5)
            lines!(ax, projected_path(traj, u -> Point3f(u[1], y_plane, u[3]));
                   color = (c, 0.25), linewidth = .5)
        end
        core_pts = Point3f.(getindex.(r.core, 1), getindex.(r.core, 2), getindex.(r.core, 3))
        lines!(ax, core_pts; color = c, linewidth = 2, label = "Orbit $(r.label)")
        lines!(ax, projected_path(r.core, u -> Point3f(u[1], u[2], px_min));
               color = (c, 0.3), linewidth = 1)
        lines!(ax, projected_path(r.core, u -> Point3f(x_plane, u[2], u[3]));
               color = (c, 0.3), linewidth = 1)
        lines!(ax, projected_path(r.core, u -> Point3f(u[1], y_plane, u[3]));
               color = (c, 0.3), linewidth = 1)
    end
    axislegend(ax, position = :rt)
    xlims!(ax, x_plane, 0.55)
    ylims!(ax, y_plane, 0.55)
    zlims!(ax, px_min, px_max)


    return (; fig, ax, results)
end



"Integrate from u0 until `ncross` upward crossings of x=0 (or tmax / escape)."
function crossings(u0, ncross, tmax; p = (1.0,1.0,1.0),
                   abstol = 1e-10, reltol = 1e-10, cc_tol = CC_TOL)
    y, py = Float64[], Float64[]
    affect!(integ) = (push!(y, integ.u[2]); push!(py, integ.u[4]);
                      length(y) ≥ ncross && terminate!(integ))
    cb   = ContinuousCallback((u, t, integ) -> u[1], affect!, nothing; abstol = cc_tol)
    prob = ODEProblem(HenonHeiles.equations!, u0, (0.0, tmax), p)
    solve(prob, Vern9(); abstol, reltol, callback = cb,
          save_everystep = false, save_start = false, save_end = false)
    return (; y, py)
end




"""
    background_trajectories(orbits, Es; pairs, nseeds=5, ncross=1000, tfactor=3.0,
                            unstable=true, ncross_unstable=10ncross, nseeds_unstable=1,
                            δ=1e-6, p)

Per energy in `Es`:
- `nseeds` trajectories on each segment between the orbits in `pairs`, `ncross` crossings each;
- if `unstable`: for every hyperbolic orbit (|tr M − 2| > 2) `nseeds_unstable` trajectories
  started at distance δ from it, `ncross_unstable` crossings each. They leave the orbit
  along its unstable manifold and trace it (and the chaotic layer around it).
  Their `pair` is "U" * orbit name, e.g. "UB".
Uses the column `M` if present (append_monodrome), otherwise computes the monodromy.
"""
function background_trajectories(orbits, Es; pairs = [("A","B"), ("A","C"), ("C","B")],
                                 nseeds = 5, ncross = 1000, tfactor = 3.0,
                                 unstable = true, ncross_unstable = 10ncross,
                                 nseeds_unstable = 1, δ = 1e-6,
                                 p = (1.0,1.0,1.0))
    bg = DataFrame(E = Float64[], pair = String[], seed = Vector{Float64}[],
                   y = Vector{Float64}[], py = Vector{Float64}[])
    has_M = "M" ∈ names(orbits)

    @showprogress desc = "background" for E in Es
        sub = orbits[orbits.E .== E, :]
        nrow(sub) == 0 && continue
        vof(s) = (i = findfirst(==(s), sub.str); i === nothing ? nothing : sub.v[i])
        Tmean  = sum(sub.T) / nrow(sub)

        # (pair, seed, crossings, tmax)
        jobs = Tuple{String, Vector{Float64}, Int, Float64}[]
        for (a, b) in pairs
            va, vb = vof(a), vof(b)
            (va === nothing || vb === nothing) && continue
            for s in range(0, 1, nseeds + 2)[2:end-1]          # interior points only
                v = va .+ s .* (vb .- va)
                in_section(v, E, p) && push!(jobs, (a * b, v, ncross, tfactor * ncross * Tmean))
            end
        end

        if unstable
            for o in eachrow(sub)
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

function save_background_json(bg, path; format = :json, sigdigits = 6)
    r(x) = round.(x; sigdigits)
    data = [(E = row.E, pair = row.pair, y = r(row.y), py = r(row.py)) for row in eachrow(bg)]
    return _write_trajectory_data(path, "backgroundData", data, format)
end

const QMAX = 0xffff
quant(x, lo, hi) = round(UInt16, clamp((x - lo) / (hi - lo), 0, 1) * QMAX)

using Base64, Statistics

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
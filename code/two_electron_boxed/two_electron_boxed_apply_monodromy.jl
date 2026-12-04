import Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
using DynamicalSystems, OrdinaryDiffEq, LinearAlgebra, GLMakie, Random, JSON3, JLD2,
      NonlinearSolve, ADTypes, DataFrames, Dates, ProgressMeter, Printf, ColorSchemes
include("../styles/makie_theme.jl")


# include the integrators
include("integrators-and-setup.jl")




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


# =======================================================================
#                       Model 2 electrons in box
# =======================================================================

V_int(u,p)= p.C / abs(u[1] - u[2])  # interaction potential

Kin(u,p)= u[3]^2 / (2p.m1) + u[4]^2 / (2p.m2)  # total kinetic energy

energy(u, p) = Kin(u,p) + V_int(u,p)  # total energy


"""
This system has a upper boundary, for which the energy is not accessible. This is when they the two particles are as far away/close from another as possible. At some point the particle cannot decrease in the system. This is a consequence of an inifit interaction potential V_int, and a finit configuration space. 
"""
function sec_energy_boundry(p)
    sgn1 = p.C > 0 ? 1 : 2          # moving away from the section wall
    sgn2 = p.C > 0 ? 2 : 1
    b1, b2 = get_boxes(p)
    bsec= b1[sgn1]
    ext_pos= b2[sgn2]
    return V_int([bsec, ext_pos, 0, 0], p)
end

# ----------------------------------------------------------------------
# all possible init conditions on manningfold of energy()=E
# ----------------------------------------------------------------------

"Box considered, in units of characteristic box lenght [L]

    (dB(1,1), dB(1,2)), (dB(2,1), dB(2,2))

B1(1|------|2)-B2(1|------|2)"
get_boxes(p::NamedTuple) = ((-(p.L1 + p.del/2), -p.del/2), (p.del/2, (p.L2 + p.del/2)))

function in_box(u::Vector{Float64}, p; tol=0.0)
    b1, b2 = get_boxes(p)
    x1 = u[1]
    x2 = u[2]
    return (b1[1] - tol <= x1 <= b1[2] + tol) &&
    (b2[1] - tol <= x2 <= b2[2] + tol)
end

const EPS_OFF = 1e-15           # offset to the surface of section

section_x1(p) = p.C > 0 ? get_boxes(p)[1][1] + EPS_OFF : get_boxes(p)[1][2] - EPS_OFF

# p1^2 on the section, at the actual wall position
p12(x2, p2, E, p) = 2p.m1 * (E - V_int([section_x1(p), x2, NaN, p2], p) - p2^2/(2p.m2))
in_section(v, E, p) = p12(v[1], v[2], E ,p) >= 0

possible_x2(p2,E,p) = 2p.m2*p.C*p.L1/(2p.m2*E-p2^2) + section_x1(p)

x2_is_possible(v,E,p) = v[1] <= possible_x2(v[2],E,p)


"""
    v:: surface of section state
    E:: energy
    p:: system parameters
    return u:: state vector
"""
function lift(v, E, p)
    in_section(v, E, p) || error("v=$v not in section")
    a = p12(v[1], v[2], E, p)
    a > 0 || return nothing
    sgn = p.C > 0 ? 1.0 : -1.0          # moving away from the section wall
    u = [section_x1(p), v[1], sgn*sqrt(a), v[2]]
    in_box(u, p) || error("Did not lift correctly: \nP1: x1=$(u[1]), box1=$(get_boxes(p)[1]);\nP2: x2=$(u[2]), box2=$(get_boxes(p)[2])\nEnergy E(u)=$(energy(u,p)) (set to $(E))\nv=$v")
    return u
end



function analytical_bound(E,p; n=1000)
    dB = get_boxes(p)
    xmax = min(2*p.m2*p.C/p.L2/(2*E*p.m2) + dB[2][1], dB[2][2])
    dx = (xmax - dB[1][2] )/n
    x = collect(dB[1][2]:dx:xmax)
    momentum = sqrt.(max.( (E .- p.C ./ (p.L2 .* (x .+ dB[2][1])) ) .* 2 .* p.m2, 0.0))
    upper = Point2f.(x, momentum)
    lower = Point2f.(reverse(x), -reverse(momentum))
    return vcat(upper, lower, upper[1:1])        # closed curve
end



"""
Calculate the boundary of phase space, where p1=0 and x1=dB(1,j)

    return Point2f.(x2, p), for length of n points, the boundary goes round once
"""
function boundary(E; p, n=400)
    dB = get_boxes(p)
    x1 = section_x1(p)
    lo, hi = dB[2]
    if p.C < 0 && E < 0
        hi = min(hi, x1 + p.C/E)      # attractive: bounded separation
    elseif p.C > 0
        E > 0 || return Point2f[]
        lo = max(lo, x1 + p.C/E)      # repulsive: minimum separation
    end
    lo < hi || return Point2f[]
    x2 = range(lo, hi; length=n)
    p2 = [sqrt(max(2p.m2*(E - V_int([x1, x, 0, 0], p)), 0.0)) for x in x2]
    upper = Point2f.(x2, p2)
    lower = Point2f.(reverse(x2), -reverse(p2))
    return vcat(upper, lower, upper[1:1])
end


"""
    return sol.u, sol.t, pts
"""
function get_traj(u0, t;
    p=(;C=1.0,m1=1.0,m2=1.0, del=1e-8, L1=1.0, L2=1.0), cc_tol=CC_TOL, abstol=INT_TOL, reltol=INT_TOL, nintersect=2000)
    cb, pts = wall_callback(p; n= nintersect, cc_tol=cc_tol)
    prob = ODEProblem(eom!, u0, (0.0, t), p)
    sol  = solve(prob, Vern9(); abstol=abstol, reltol=reltol, callback= cb)
    return sol.u, sol.t, pts
end


"""
    return (; phi=sol.u, t=sol.t, sec_y=y, sec_py=py, sec_t=ts)

calculates section trajectory as well as the trjactory
"""
function get_traj_and_map(u0, t; dt=0.01,
    p=(;C=1.0,m1=1.0,m2=1.0, del=1e-8, L1=1.0, L2=1.0),cc_tol=CC_TOL, abstol=INT_TOL, reltol=INT_TOL)
    cb, pts = wall_callback(p; cc_tol=cc_tol)
    prob = ODEProblem(eom!, u0, (0.0, t), p)
    sol = if dt === nothing
        solve(prob, Vern9(); abstol=abstol, reltol=reltol, callback=cb)
    else
        solve(prob, Vern9(); abstol=abstol, reltol=reltol,
              callback=cb, saveat=dt)
    end
    return (; phi=sol.u, t=sol.t,
            sec_y=getindex.(pts, 1), sec_py=getindex.(pts, 2), sec_t=getindex.(pts, 3))
end



"""
    flow ϕₜ takes u(0) to u(t)
    p=(;C, m1, m2, L1, L2,del)
"""
function flow(u0, t;
    p=(;C= 1.0, m1=1.0, m2=1.0, L1=1.0, L2=1.0, del= 1e-8), abstol = INT_TOL, reltol = INT_TOL)
    return get_traj(u0, t; p=p, abstol = abstol, reltol = reltol)[1][end]
end



function monodromy(u0, t; p=(;C= 1.0, m1=1.0, m2=1.0, L1=1.0, L2=1.0, del= 1e-8), d=1e-9, flow_to_period_frac=4, kind=:standard, abstol = INT_TOL, reltol = INT_TOL)
    u0prime = flow(u0, t/flow_to_period_frac; p=p, abstol=abstol, reltol=reltol)
    M   = zeros(4, 4)
    if kind == :standard
        for j in 1:4

            e = zeros(4); e[j] = d
            if j==1
                M[:, j] = (flow(u0prime .+ e, t; p=p, abstol=abstol, reltol=reltol) .-
                        flow(u0prime .- e, t; p=p, abstol=abstol, reltol=reltol)) ./ (2d)
            else
                M[:, j] = (flow(u0prime .+ e, t; p=p, abstol=abstol, reltol=reltol) .-
                            flow(u0prime .- e, t; p=p, abstol=abstol, reltol=reltol)) ./ (2d)
            end
        end
    elseif kind == :hexagon

    end
    return M
end

function section_trj(v)
    prm = SectionParams(E, p; 
          tmax = 1_000.0, nfast = 1, ndense=40, 
          cc_tol = CC_TOL, int_tol = INT_TOL, save_everystep = false, save_start = false)
    return section_trj(v, prm)
end

"return sol, pMap, tsd"
function section_trj(v, prm)
    u0 = lift(v, prm.E, prm.p)
    u0 === nothing && error("point $v outside energy boundary")

    empty!(prm.ptsd)
    reinit!(prm.integ_dense, u0)
    solve!(prm.integ_dense)
    sol = prm.integ_dense.sol
    section_points = get_section_p(prm.ptsd)
    trace = isempty(section_points) ? zeros(2, 0) : hcat(section_points...)
    return sol, trace, copy(last.(prm.ptsd))
end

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





"n-th crossing of the section, starting from v. This is T^n(v)."
function T(v, n::Int, prm::SectionParams)
    u0 = lift(v, prm.E, prm.p)
    u0 === nothing && error("point $v outside energy boundary")
 
    n > prm.nmax_fast[] && (prm.nmax_fast[] = n)
 
    empty!(prm.ptsf)
    reinit!(prm.integ_fast, u0)
    solve!(prm.integ_fast)
 
    length(prm.ptsf) < n &&
        error("only $(length(prm.ptsf)) crossings in t < $(prm.tmax) (need $n)")
    return get_section_p(prm.ptsf)[n]
end

Fres(v, n, prm) = T(v, n, prm) - v


"Finite everywhere: TrustRegion probes outside the boundary and NaN poisons it."
function Fres_safe(v, n, prm::SectionParams)
    a = p12(v[1], v[2], prm.E, prm.p)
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
    # res = find_orbit(v0, n, prm;N_max = 100, d = 1e-7, tol = PMAP_ROOT_TOL, max_backtrack = 30, dmax = 0.05, verbose = false)
    res = solve_orbit(v0, n, prm, tol=pmap_root_tol, maxiters=maxiters)
    # println(res.resnorm, res.comment)
    res.converged || return nothing
    
    min_period = minPeriodicity(res.v, prm; pmap_prime_tol = pmap_prime_tol, search = n)
    min_period.Nperiod === nothing && return nothing
    min_period.Nperiod !== n && return nothing
    T = min_period.Tperiod
    return (;E = prm.E, v = res.v, str, T)
end


function get_eigenvals(M)
    c = tr(M)/2 - 1
    δ = sqrt(Complex(c^2 - 1))
    (c + δ, c - δ)
end

"""
    monodromy_kind_index(M; tol=1e-6)

Classify the transverse multipliers extracted from the 4×4 flow monodromy
matrix by `get_eigenvals`. Returns 1 for elliptic, 2 for hyperbolic,
3 for inverse hyperbolic, 4 for parabolic, and 0 if the multipliers are
non-finite or do not form a recognizable pair.
"""
function monodromy_kind_index(M; tol=1e-6)
    λ1, λ2 = get_eigenvals(M)
    all(isfinite, (λ1, λ2)) || return 0

    scale = max(1.0, abs(λ1), abs(λ2))
    near_real(λ) = abs(imag(λ)) <= tol * scale
    if near_real(λ1) && near_real(λ2)
        r1, r2 = real(λ1), real(λ2)
        if (abs(r1 - 1) <= tol * scale && abs(r2 - 1) <= tol * scale) ||
           (abs(r1 + 1) <= tol * scale && abs(r2 + 1) <= tol * scale)
            return 4
        end
        r1 > 0 && r2 > 0 && return 2
        r1 < 0 && r2 < 0 && return 3
        return 0
    end

    abs(abs(λ1) - 1) <= tol * scale &&
    abs(abs(λ2) - 1) <= tol * scale && return 1
    return 0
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




"""
Randomly sample the accessible section in `(x2, p2)`.
Positions are sampled uniformly over the accessible `x2` interval, and each
momentum is sampled uniformly over its energy-allowed interval at that `x2`.
"""
function sample_grid(E, p; nx = 10, np = 10, set_pmin=nothing, set_pmax=nothing, set_xmin=nothing, set_xmax=nothing, margin = 1e-4)
    nx > 0 || throw(ArgumentError("nx must be positive"))
    np > 0 || throw(ArgumentError("np must be positive"))
    margin >= 0 || throw(ArgumentError("margin must be nonnegative"))

    box2 = get_boxes(p)[2]
    x1 = section_x1(p)
    xmin =  box2[1] + margin 
    xmax = box2[2] - margin 

    println(xmin," ", xmax)
    # The accessible position interval follows from E - V_int(x1, x2) > 0
    # when p2 = 0. Both boxes lie on opposite sides of the gap, so x2 > x1.
    lo, hi = get_boxes(p)[2]
    x1 = section_x1(p)
    if p.C > 0
        E > 0 || throw(ArgumentError("no accessible section for C > 0 and E <= 0"))
        lo = max(lo, x1 + p.C / E)
    elseif p.C < 0 && E < 0
        hi = min(hi, x1 + abs(p.C) / abs(E))
    elseif p.C == 0
        E > 0 || throw(ArgumentError("no accessible section for C = 0 and E <= 0"))
    end
    w = hi - lo
    w > 0 || throw(ArgumentError("no accessible section"))
    xmin  = set_xmin===nothing ? lo + margin*w : set_xmin
    xmax  = set_xmax===nothing ? hi - margin*w : set_xmax

    seeds = Vector{Float64}[]
    sizehint!(seeds, nx * np)
    # for x2 in xmin .+ rand(nx) .* (xmax - xmin) random x2 values
    for x2 in range(start=xmin+margin, stop=xmax-margin, length=nx)
        V = V_int([x1, x2, 0.0, 0.0], p)
        p2max_sq = 2p.m2 * (E - V)
        p2max_sq > 0 || continue

        p2max = (set_pmax===nothing) ? sqrt(p2max_sq) : ((set_pmax^2 > p2max_sq) ? sqrt(p2max_sq) : set_pmax)
        p2min = (set_pmin===nothing) ? margin : set_pmin
        println(p2max," ", p2min)
        
        for p2 in range(p2min, p2max, np)
            # println(p12(x2, p2, E, p))
            in_section([x2, p2], E, p) && push!(seeds, [x2, p2])
        end
    end
    return seeds
end




include("section_maps.jl")



"""
    Takes a bunch of seed and finds the periodic orbit to each seed. If the orbit is found, it is added to the df. The df is returned at the end.
"""
function sweep!(df::AbstractDataFrame, seeds, n, prm; pmap_root_tol = PMAP_ROOT_TOL,
                verbose = false, show_progress = true)
    @showprogress enabled=show_progress dt = 1 desc = "E=$(round(prm.E; digits = 4)) n=$n" for v0 in seeds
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

function sweep_po_energies(; Es, p=(;C= 1.0, m1=1.0, m2=1.0, L1=1.0, L2=1.0, del= 1e-8), nfast = 1, ndense = 2,
    tmax = 100_000.0, ny = 10, np = 10, margin = 0.03, pmap_root_tol = PMAP_ROOT_TOL)
    df = orbit_table()
    for E in Es
        E_inunits = E/ abs(p.C/p.L1)
        prm = SectionParams(E_inunits, p; tmax, nfast, ndense, save_everystep = false, save_start = false)
        seeds =  sample_grid(E_inunits, p; nx = ny, np = np, margin = margin) 
        sweep!(df, seeds, nfast, prm; pmap_root_tol = pmap_root_tol)
    end
    return df
end

 

"""
finding three base orbits at energy
    return
    (;orb=(; df, timing, seeds), fig=(f, ax))
"""
function get_orbits_1period(;
    p            = (;C= 1.0, m1=1.0, m2=1.0, L1=1.0, L2=1.0, del= 1e-8),
    Emin         = -1.0,
    nfast        = 1,              # crossings the dense integrator may take
    ndense       = 2,
    tmax         = 100_000.0,
    seeds = [0.3887, 0.0],  # seeds for the orbits
    orbit_str = ["s", "u"],
    cmap      = COLOR_SCHEME,
    display_figure=false,
    show_figure=true
    )
    Etrue = Emin / abs(p.C/p.L1)
    in_section(seeds, Etrue, p) && error("some seeds are outside the energy boundary")

    
    prm = SectionParams(Etrue, p; tmax, nfast, ndense, save_everystep = false, save_start = false)

  

    df  = orbit_table()
    timing = DataFrame(E = Float64[], n = Int[], nseeds = Int[],
                       found = Int[], secs = Float64[])

    before = nrow(df)
    secs = @elapsed for i in axes(seeds, 1)
        v0 = seeds[i]
        println("v0=$v0")
        sol = analyse_seed(v0, nfast, prm;str=orbit_str[i])
        sol !== nothing && push!(df, sol)
    end 
    push!(timing, (Etrue, nfast, length(seeds), nrow(df) - before, secs))

    if display_figure  # surface section of the 
        der_rand =  analytical_bound(Etrue,p; n=1000)
        f = Figure(size=(1400,900))
        ax = Axis(f[1, 1], xlabel = "y", ylabel = "py", title = "E=$(round(Etrue, digits=4))")
        vs = Point2f.([o.v[1] for o in eachrow(df)], [o.v[2] for o in eachrow(df)])
        orbit_colors = [pick_color(findfirst(==(o.str), orbit_str), cmap) for o in eachrow(df)]
        scatter!(ax, vs, color = orbit_colors, markersize = 6, alpha = 1)
        annotation = ["$(o.str), T=$(round(o.T, digits=3))" for o in eachrow(df)]
        text!(ax, vs, text=annotation, fontsize = 14, color = INK, align = (:left, :bottom), offset = (5, 5))

        scatter!(ax, Point2f.(vs), markersize = 5, color = INK, alpha = 0.7)
        scatter!(ax, der_rand, markersize = 3, color = INK)
        ylims!(ax, -100,100)
        show_figure && display(f)
        return (;orb=(; df, timing, seeds), fig=(f, ax))
    else
        return (;orb=(; df, timing, seeds), fig=nothing)
    end
end

function get_prime(orb)

end


"""
    follows periodic orbit for Es, 
    return orbs0
"""
function follow!(Es, p, n; seed=nothing, str=nothing, verbos=false)
    
    EN1 = first(Es) / abs(p.C / p.L1)
    seedN1= (seed === nothing) ?  ( sample_grid(EN1, p, nx=1,np=2)[1]) : seed
    label = (str === nothing) ? label="seed" : label=str
    df = orbit_table()
    prm = SectionParams(EN1, p;
          tmax = 20_000.0, nfast = 1, ndense=40,
          cc_tol = CC_TOL, int_tol = INT_TOL, save_everystep = false, save_start = false)
    orb = analyse_seed(seedN1, n, prm; str = label)

    if orb === nothing
        error("Didn't find the first periodic orbit")
    else
        v0 = orb.v
    end
    push!(df, orb)
    c = 0
    @showprogress dt=1 desc="orbit $(orb.str)" for e in Es[2:end]
        # println("test")
        set_energy!(prm, e)
        orb = try
            analyse_seed(v0, n, prm; str=label)
        catch err
            @warn "analyse seed failed" E=e exception=(err)
            nothing
        end

        if orb === nothing
            verbos && @warn "analyse seed failed" E=e
            c+=1
        else
            
            v0 = orb.v
            push!(df, orb)
        end
        c == 10 && continue
    end
    return df
end

"""
    return (;M, check)

    This takes care of (NaN or Inf) ∈ M
"""
function monodrome(orbits; p = (;C= 1.0, m1=1.0, m2=1.0, L1=1.0, L2=1.0, del= 1e-8),
                   verbose=false, show_progress=true, d=1e-9, kind=:standard,flow_to_periodic_frac=4)
    M    = Vector{Matrix{Float64}}(undef, nrow(orbits))
    check = falses(nrow(orbits))

    @showprogress enabled=show_progress dt=1 desc="monodromy" for (i, o) in enumerate(eachrow(orbits))
        Mat = try
            monodromy(lift(o.v, o.E, p), o.T; p=p, d=d, kind=kind, flow_to_periodic_frac=flow_to_periodic_frac)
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
    a1= (τ-2)/2
    return a1 .* (1,-1) .* sqrt(a1^2-1)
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
get_phase2(λs)                 = angle(λs[2])

# function get_phase(λs::AbstractVector; trivial_tol = 1e-6)
#     transverse = filter(λ -> abs(λ - 1) > trivial_tol, λs)
#     isempty(transverse) && return 0.0
#     λ = argmax(imag, transverse)
#     return angle(λ)
# end
# get_phase(M::Matrix) = get_phase(eigvals(M))

function ABC_energy_trace(;nup=5000,ndown=5000)
    p            = (;C= 1.0, m1=1.0, m2=1.0, L=1.0, del= 1e-8)
    E_fix        = 0.11  # this is the one I fixed
    E_max        = 1.0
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
    graphs(res::DataFrame; fsize=(1400, 900), cmap=COLOR_SCHEME,
           labels=unique(res.str), save_fig=true,
           save_dir=joinpath(@__DIR__, "../../figures/two-boxed-charges/monodromy"),
           style=:dark)

Build monodromy and stability plots for each orbit label in `labels`, using
the orbit data in `res`. The input must contain `E`, `str`, and `T`; if it
does not contain both `M` and `check`, monodromy matrices are computed with
`monodrome(res)`. Only rows with valid monodromy (`check == true`) contribute
to the plotted curves.
If `res` has a `theta` column, its values (the normalized phase `Θ/2π`) are
used for the phase plot; otherwise those values are calculated for plotting.

For each label, the function creates four figures:
  - `fλ`: real (solid) and imaginary (dashed) parts of the four eigenvalue
    branches versus energy
  - `fLy`: Lyapunov quantity `|α|T` versus energy, with a reference line at 1
  - `fΘ`: phase `Θ/2π` versus energy
  - `fTr`: trace `tr(M)` versus energy

Returns a named tuple with one field per label, named `f<label>` (for example,
`result.fA` for label `"A"`). Each field contains a named tuple with the
figures and their axes: `fλ`, `axλ`, `fLy`, `axLy`, `fΘ`, `axΘ`, `fTr`, and
`axTr`. These fields are returned even when that label has no valid
monodromy; in that case its figures display a "no valid monodromy" message.

When `save_fig=true`, saves each label's four figures as PNG files in
`save_dir`. `fsize` sets figure size, `cmap` selects eigenvalue-branch
colors, and `style` selects the plotting style via `set_style!`.
"""
function graphs(res::DataFrame; fsize=(1400,900), cmap=COLOR_SCHEME, labels=unique(res.str),
                save_fig=true,
                save_dir=joinpath(@__DIR__, "../../figures/two-boxed-charges/monodromy"),
                style=:dark)
    df = sort(copy(res), [:E])
    save_fig && mkpath(save_dir)
    println("="^72)
    set_style!(style)

    function save_graphs(label, plots)
        save_fig || return plots
        safe_label = replace(string(label), r"[^A-Za-z0-9_-]" => "_")
        for name in (:fλ, :fLy, :fΘ, :fTr)
            save(joinpath(save_dir, "$(safe_label)_$(name)3.png"), getproperty(plots, name))
        end
        return plots
    end

    function fig_for(label, df)
        sub        = filter(o -> o.str == label, df)

        Ms, check  = ("M" ∈ names(sub) && "check" ∈ names(sub)) ? (sub.M, sub.check) : monodrome(sub)
        Es         = sub.E[check]

        fλ  = Figure(size = fsize)        
        fΘ  = Figure(size = fsize)
        fLy = Figure(size = fsize)
        fTr = Figure(size = fsize)      

        if isempty(Es)
            @warn "No valid monodromy matrices to plot for orbit $label"
            axLy = Axis(fLy[1,1], xlabel = "E", ylabel = L"|α|T", title = "orbit $label — no valid monodromy")
            axTr = Axis(fTr[1,1], xlabel = "E", ylabel = "tr(M)", title = "orbit $label — no valid monodromy")
            axΘ = Axis(fΘ[1,1], xlabel = "E", ylabel = "Θ/2π", title = "orbit $label — no valid monodromy")
            axλ = Axis(fλ[1,1], xlabel = "E", ylabel = "Re(λ) and Im(λ)", title = "orbit $label — no valid monodromy")
            return save_graphs(label, (; fλ, axλ, fLy, axLy, fΘ, axΘ, fTr, axTr))
        end

        eigmat     = reduce(hcat, eigvals.(Ms[check]))'   # rows = energy, cols = branch j=1:4
        lyp        = map((λs,T) -> get_lyapunov(collect(λs),T), eachrow(eigmat), sub.T[check])
        traces      = [tr(m) for m in Ms[check]]
        θs         = "theta" ∈ names(sub) ? sub.theta[check] :
                     [get_phase2(collect(λs)) for λs in eachrow(eigmat)] ./2pi

        # Lyapunov exponents of (monodrome) Map 
        axLy = Axis(fLy[1,1], xlabel = "E", ylabel = L"|α|T", title = "orbit $label")  
        # trace of Monodromy
        axTr = Axis(fTr[1,1], ylabel = "tr(M)")
        hlines!(axLy,[1.0], color=INK, linewidth=5, linestyle = :dash)
        lines!(axLy, Es, lyp)
        lines!(axTr, Es, traces)

        # Θ plot -> for theta = p//q, p,q∈N, bifurcation happens
        axΘ = Axis(fΘ[1,1], xlabel = "E", ylabel = "Θ/2π", title = "orbit $label", yticklabelcolor = INK, yaxisposition = :left)
        lines!(axΘ, Es, θs)
        ylims!(axΘ,-0.001, maximum(θs)+0.2)
        # eigenvalues λ
        axλ = Axis(fλ[1,1], xlabel = "E", ylabel = "Re(λ) and Im(λ)", title = "orbit $label")
        for j in axes(eigmat, 2)
            lines!(axλ, Es, real.(eigmat[:, j]); color = pick_color(j, cmap), linewidth = 2, linestyle = :solid)
            lines!(axλ, Es, imag.(eigmat[:, j]); color = pick_color(j, cmap), linewidth = 2, linestyle = :dash)

            # text!(ax, Es[end], real(eigmat[end, j]); text = "λ$j",
            #       color = pick_color(j, cmap), align = (:left, :center), offset = (6, 0), fontsize = 13)
        end

        style_elems  = [LineElement(color = :gray70, linestyle = :solid, linewidth = 2),
                        LineElement(color = :gray70, linestyle = :dash,  linewidth = 2)]
        branch_elems = [LineElement(color = pick_color(j, cmap), linewidth = 2) for j in axes(eigmat, 2)]

        Legend(fλ[1,2],
               [style_elems, branch_elems],
               [["Re(λ)", "Im(λ)"], ["λ$j" for j in axes(eigmat, 2)]],
               ["Component", "Branch"])

        save_graphs(label, (; fλ, axλ, fLy, axLy, fΘ, axΘ, fTr, axTr))
    end

    isempty(labels) && error("No orbit labels available to plot")
    return (; (Symbol("f", label) => fig_for(label, df) for label in labels)...)
end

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
function tori(orbits; labels = unique(orbits.str), p = (;C= 1.0, m1=1.0, m2=1.0, L=1.0, del= 1e-8),
               n_periods = 1, n_unst_perido = 10, n_per_shell = 4,
               shell_radius = 3e-3, n_shells = 2,
               colors = COLOR_SCHEME, fig_size = (1400, 1000),
               azimuth = 0.0, elevation = 0.05, perspectiveness = 0.0, mask=false)
 
    df = sort(copy(orbits), [:E])
 
    function torus_of(label)
        sub = filter(o -> o.str == label, df)
        isempty(sub) && error("no orbit found for label $label")
        o = sub[1, :]                        # reference (E, T, v) for this branch
        E, T, v = o.E, o.T, o.v
 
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
 
    fig = Figure(size = fig_size)
    # ax  = Axis3(fig[1, 1], xlabel = L"x", ylabel = L"y", zlabel = L"p_y",
    #             title = "Invariant tori around the periodic orbits")
    ax = Axis3(fig[1, 1], xlabel = L"x", ylabel = L"y", zlabel = L"p_y",
               title = "Invariant tori around the periodic orbits",
               azimuth = azimuth, elevation = elevation,
               perspectiveness = perspectiveness)

    for (i, r) in enumerate(results)
        c = colors[mod1(i, length(colors))]
        for traj in r.shell
            pts = mask ?  mask_positive_x(Point3f.(getindex.(traj,1), getindex.(traj,2), getindex.(traj,4))) : Point3f.(getindex.(traj,1), getindex.(traj,2), getindex.(traj,4))
            lines!(ax, pts; color = (c, 1))
        end
        core_pts = Point3f.(getindex.(r.core, 1), getindex.(r.core, 2), getindex.(r.core, 4))
        lines!(ax, core_pts, color = c, linewidth = 4,
               label = "$(r.label)  (E=$(round(r.E, digits=3)), T=$(round(r.T, digits=3)))")
    end
    axislegend(ax, position = :rt)

    return (; fig, ax, results)
end



# res = ABC_energy_trace(nup=5000, ndown=5000).all_ABC

# orbits = append_monodrome(res)


# set_style!(:print)  # :print
# to = tori(orbits; labels=["A", "B", "C"], n_periods=1, 
#             n_unst_perido=1, n_per_shell=3, n_shells=1, 
#             shell_radius = 6e-3, 
#             azimuth = π, elevation = 0.05, perspectiveness = 0.0,
#             mask=false)
# display(to.fig)


# figs = graphs(orbits)


# display(figs.fA.fλ)
# display(figs.fB.fλ)
# display(figs.fC.fλ)

# display(figs.fA.fLy)
# display(figs.fB.fLy)
# display(figs.fC.fLy)

# display(figs.fA.fΘ)
# display(figs.fB.fΘ)
# display(figs.fC.fΘ)


# xlims!(figs.fB.ax, -0.001, 0.1)
# ylims!(figs.fB.ax, -0.5,3)
# save(joinpath(FIG_DIR, "orbitA/Aeigenvalues-vs-E.png"), figs.fA.fig; px_per_unit = 2)

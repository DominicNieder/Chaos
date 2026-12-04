include("two_electron_boxed_apply_monodromy.jl")
include("analysis.jl")
include("save_data.jl")
BLAS.set_num_threads(1)          # your linear algebra is 2x2; BLAS threads only compete


# ============================================================================================
#                       Save and data directories
# ============================================================================================

const DATA_DIR   = joinpath(@__DIR__, "../../data/two-boxed-charges/presentation/")

# ============================================================================================
#                       constants for precission of the simulations
# ============================================================================================


const CC_TOL  = 1e-13
const INT_TOL = 1e-14          # how precise the integrator should be for sattisfactory convergance
const PMAP_ROOT_TOL = 1e-11    # poincare returnmap precission to find periodic orbit, i.e. the root
const PMAP_PRIME_TOL = 1e-9    # tollerace for saying that two roots belong to the same orbit
const DEL_BOX = 1e-15          # offset between the two boxes that breaks the symmetry of the charged point particles




number_of_slices = 128
n1 = 20
n2 = number_of_slices
n3 = 20


E_scan = collect(range(-5000, -1.0, length=n1))
E_scan2 = collect(range(-1.1, 0.0, length=n2))
E_scan3 = collect(range(0.1, 5000.0, length=n3))

function collect_and_save_scan(name, energies; dir="section_scan",nx=10, np = 6,)
    scan_dir = joinpath(DATA_DIR, dir, name)
    mkpath(scan_dir)
    tinit = 2000
     

    p =(;C=-1, m1=1.0, m2=1.0, L1=1.0, L2=1.0, del= DEL_BOX)


    scan = compute_section_maps(
        energies, p; nx, np, tint=tinit, seeds=:relative,
        parallel=false, show_progress=true, drift_on=true,
    )


    background = DataFrame(
        E=Float64[],
        pair=String[],
        y=Vector{Float32}[],
        py=Vector{Float32}[],
    )
    for (i, energy) in enumerate(scan.energies)
        for (seed_index, points) in enumerate(scan.secs[i])
            isempty(points) && continue
            push!(background, (
                energy, "seed-$seed_index",
                getindex.(points, 1), getindex.(points, 2),
            ))
        end
    end

    save_background_chunks(
        background, joinpath(scan_dir, "background"); format=:bin, box=nothing,
    )
    jldsave(
        joinpath(scan_dir, "section_scan.jld2");
        energies=scan.energies,
        parameters=p,
        seeds=scan.seedsets,
        sections=scan.secs,
        drift=scan.drift,
    )
    return scan
end
section_scan_E_test = collect_and_save_scan("E_scan", [-0.33,-0.32], dir="section_scan_test2", nx=3, np=3)

#section_scan_E = collect_and_save_scan("E_scan", E_scan, dir="section_scan_range1")
#section_scan_E2 = collect_and_save_scan("E_scan2", E_scan2, dir="section_scan_range2")
section_scan_E3 = collect_and_save_scan("E_scan3", E_scan3, dir="section_scan_range3")


# ── re-export the three scans ──
data_dir = joinpath(@__DIR__, "../../data/two-boxed-charges/presentation/")
for (dir, name) in [("section_scan_range1", "E_scan"),
                    ("section_scan_range2", "E_scan2"), ("section_scan_range3", "E_scan3")]
    save_scan_adaptive(joinpath(data_dir, dir, name),  nx = 8, seed_step = 1, max_per_orbit = 2000, max_points=50000)
end

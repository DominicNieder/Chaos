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



periodic_orbits_order5_low = find_periodic_orbits(
    orbit_search_energy_low, orbit_search_parameters;
    nmax=1, nx=5, np=5, tmax=100_000.0,
    dup_tol=1e-7, verbose=false, show_progress=true,
)

orbit = periodic_orbits_order5[1, :]
pharo = get_traj_and_map(
    lift(orbit.v, orbit.E, orbit_search_parameters), orbit.T;
    dt=0.01, p=orbit_search_parameters, cc_tol=CC_TOL,
    abstol=INT_TOL, reltol=INT_TOL,
)

orbit_low = periodic_orbits_order5_low[1, :]
pharo_low = get_traj_and_map(
    lift(orbit_low.v, orbit_low.E, orbit_search_parameters), orbit_low.T;
    dt=0.01, p=orbit_search_parameters, cc_tol=CC_TOL,
    abstol=INT_TOL, reltol=INT_TOL,
)

@info "Periodic-orbit search complete" energy=orbit_search_energy max_order=5 count=nrow(periodic_orbits_order5)
periodic_orbit_plot_order5 = periodic_orbit_map(
    orbit_search_energy, orbit_search_parameters;
    nmax=5, orbit_df=periodic_orbits_order5, background=false,
)
display(periodic_orbit_plot_order5.f)


periodic_orbit_seeds = periodic_orbits_order5.v
trajs = observe_trajectory(orbit_search_energy, orbit_search_parameters, periodic_orbit_seeds;
                            tint_traj=10000, tint_bg=2000, bg_seeds=nothing, parallel=false, show_progress=true,background=true, bg_nx=4, bg_np=3, size=(1300, 900), viz=:dark
                            )


orbit_search_energy2 = -5000
periodic_orbits_order5000 = find_periodic_orbits(
    orbit_search_energy2, orbit_search_parameters;
    nmax=5, nx=5, np=5, tmax=100_000.0,
    dup_tol=1e-7, verbose=false, show_progress=true,
)
@info "Periodic-orbit search complete" energy=orbit_search_energy2 max_order=5 count=nrow(periodic_orbits_order5000)
periodic_orbit_plot_order5000 = periodic_orbit_map(
    orbit_search_energy2, orbit_search_parameters;
    nmax=5, orbit_df=periodic_orbits_order5000, background=false,
)
display(periodic_orbit_plot_order5000.f)

if nrow(periodic_orbits_order5000) != 1
    error("Expected exactly one periodic orbit at E=$(orbit_search_energy2), found $(nrow(periodic_orbits_order5000)).")
end

seed_orbit = periodic_orbits_order5000[1, :]
orbit_order = seed_orbit.prime
target_energies = [-10.0, -2.0, -0.4]

function log_spaced_negative_energies(Estart, Estop, count)
    energies = -1.0 .* (10.0 .^ range(log10(abs(Estart)), log10(abs(Estop)); length=count))
    energies[1] = Estart
    energies[end] = Estop
    return energies
end

continuation_energies = vcat(
    log_spaced_negative_energies(orbit_search_energy2, target_energies[1], 801),
    log_spaced_negative_energies(target_energies[1], target_energies[2], 401)[2:end],
    log_spaced_negative_energies(target_energies[2], target_energies[3], 401)[2:end],
)
followed_orbits_order5 = follow!(
    continuation_energies, orbit_search_parameters, orbit_order;
    seed=seed_orbit.v, str=seed_orbit.str,
)

target_indices = [findfirst(==(energy), followed_orbits_order5.E) for energy in target_energies]
any(isnothing, target_indices) &&
    error("Failed to follow the order-$orbit_order orbit to every requested energy: $target_energies.")
target_orbits = followed_orbits_order5[Int.(target_indices), :]

orbit_monodromy = monodrome(
    target_orbits; p=orbit_search_parameters, verbose=true, show_progress=true,
)
target_orbits.M = orbit_monodromy.M
target_orbits.check = orbit_monodromy.check
any(.!orbit_monodromy.check) &&
    @warn "At least one monodromy matrix failed the symplectic sanity check" energies=target_energies

followed_orbit_dir = joinpath(
    DATA_DIR, "periodic_orbits", "followed_order$(orbit_order)_from_E-5000",
)
config_trajectory_dir = joinpath(DATA_DIR, "config-traj", "periodic-orbit-from-E-5000")
mkpath(followed_orbit_dir)
mkpath(config_trajectory_dir)
config_trajectory_files = String[]
for orbit in eachrow(target_orbits)
    u0 = lift(orbit.v, orbit.E, orbit_search_parameters)
    trajectory = get_traj_and_map(u0, orbit.T; p=orbit_search_parameters, dt=nothing)
    energy_tag = @sprintf("%g", orbit.E)
    save_trajectory_data(
        trajectory, joinpath(followed_orbit_dir, "trajectory_E$(energy_tag).json"),
    )
    save_section_trajectory_data(
        trajectory, joinpath(followed_orbit_dir, "section_E$(energy_tag).json"),
    )
    config_data = (; label=string(orbit.str), E=Float64(orbit.E),
                    C=Float64(orbit_search_parameters.C),
                    boxes=[collect(box) for box in get_boxes(orbit_search_parameters)],
                    x1=Float64.(getindex.(trajectory.phi, 1)),
                    x2=Float64.(getindex.(trajectory.phi, 2)))
    config_path = _write_trajectory_data(
        joinpath(config_trajectory_dir, "trajectory_E$(energy_tag).json"),
        "configTrajectoryData", config_data, :json,
    )
    push!(config_trajectory_files, basename(config_path))
    @info "Followed periodic orbit" energy=orbit.E period=orbit.T monodromy_valid=orbit.check monodromy=orbit.M
end
_write_trajectory_data(
    joinpath(config_trajectory_dir, "manifest.json"),
    "configTrajectoryManifest",
    (; label=seed_orbit.str,
       energies=[(; E=target_energies[i], src=config_trajectory_files[i])
                 for i in eachindex(target_energies)]),
    :json,
)
jldsave(
    joinpath(followed_orbit_dir, "orbit_monodromy.jld2");
    parameters=orbit_search_parameters,
    continuation_energies=followed_orbits_order5.E,
    followed_orbits=followed_orbits_order5,
    target_orbits=target_orbits,
)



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




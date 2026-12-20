# ==============================================================================
#  Regression tests for corrected behaviour
# ==============================================================================
# Each testset pins a bug that was found in the audit, so a later refactor that
# reintroduces it fails here rather than in a production run.

using Test
using Random
using TethysDrift
const TethysDrift = TethysDrift

@testset "Regression: settlement metrics count only settled larvae" begin
    traj = (
        lons = [0.1 0.5; 0.1 0.5; 0.1 0.5],
        lats = [0.1 0.5; 0.1 0.5; 0.1 0.5],
        depths = fill(-20.0, 3, 2),
        temperatures = fill(3.0, 3, 2),
        degree_days = zeros(3),
        degree_days_timeseries = zeros(3, 2),
        survival_probability = ones(3, 2),
        stages = fill(:megalopa, 3, 2),
        alive = [false, false, true],
        settlement_status = [:settled_successful, :settled_unsuitable, :pelagic],
        settlement_age = [100.0, 200.0, NaN],
        times = [0.0, 300.0],
        ids = [1, 2, 3]
    )
    bins = range(0.0, 1.0, length = 5)
    rec = TethysDrift.compute_gridded_recruitment_metrics(
        traj; lon_bins = bins, lat_bins = bins)
    # Two larvae settled; the third is still pelagic and must not be counted.
    @test sum(rec.settlement_density) == 2
    @test sum(rec.successful_settlement_density) == 1
end

@testset "Regression: connectivity classification needs an explicit catch-all" begin
    traj = (
        lons = [2.0 2.0],
        lats = [2.0 2.0],
        stages = reshape([:zoea1, :zoea1], 1, 2),
        survival_probability = ones(1, 2),
        times = [0.0, 300.0]
    )
    box = (name = "Box", lons = [0.0, 1.0, 1.0, 0.0], lats = [0.0, 0.0, 1.0, 1.0])
    # A point outside every polygon and no catch-all: this is an error, not a
    # silent assignment to the last stratum.
    @test_throws ErrorException TethysDrift.compute_empirical_connectivity(
        traj; strata_definitions = [box])
    conn = TethysDrift.compute_empirical_connectivity(
        traj; strata_definitions = vcat([box], [(name = "Outside",)]))
    @test conn.strata_names == ["Box", "Outside"]
    @test conn.matrix[2, 2] == 1.0
end

@testset "Regression: movement binning rejects out-of-window starts" begin
    traj = (
        lons = [100.0 101.0],
        lats = [100.0 101.0],
        stages = reshape([:zoea1, :zoea1], 1, 2),
        times = [0.0, 300.0]
    )
    bins = range(0.0, 1.0, length = 5)
    mov = TethysDrift.estimate_empirical_movement(
        traj; lon_bins = bins, lat_bins = bins)
    # The earlier version clamped this particle into the last edge cell.
    @test all(mov.sample_count .== 0)
end

@testset "Regression: ascent clock starts at hatching" begin
    larvae = (
        lon = [0.0], lat = [0.0], depth = [-200.0],
        stage = [:zoea1], id = [1]
    )
    trajs = TethysDrift.track_larval_cohort(
        larvae;
        velocity_fn = (lon, lat, z, t) -> (0.0, 0.0, 0.0),
        temperature_fn = (lon, lat, z, t) -> 3.0,
        bathymetry_fn = (lon, lat) -> -200.0,
        total_duration = 4.0 * 86400.0,
        dt = 3600.0,
        release_times = [2.0 * 86400.0],
        enable_molting = false,
        enable_initial_ascent = true,
        ascent_speed = 1.0e-5,
        max_ascent_duration = 86400.0,
        rng = MersenneTwister(1)
    )
    # The larva hatches at day 2; ascent is budgeted for one day from then, not
    # from simulation start (which is already past the budget at hatch).
    @test 86000.0 <= trajs.ascent_duration[1] <= 87000.0
    @test isnan(trajs.settlement_age[1])
    # With molting disabled the transition record is zeros, never `undef` memory.
    @test all(trajs.cohort_molt_fraction .== 0.0)
end

@testset "Regression: vertical boundary reflects instead of pinning" begin
    _, _, z = TethysDrift.larval_transport_step(
        0.0, 0.0, -5.0, 0.0, 0.0, -1.0, 0.0, 0.0, 100.0;
        is_lat_lon = false, z_bottom = -10.0, z_surface = 0.0,
        enable_bbl = false, enable_sinking = false, enable_dvm = false,
        rng = MersenneTwister(2)
    )
    # A -100 m step from -5 m overshoots the seabed; the mirror image is -5 m.
    @test -10.0 <= z <= 0.0
    @test z ≈ -5.0 atol = 1e-6
end

@testset "Regression: store helpers do not invent data" begin
    @test TethysDrift._surface_depth_index([-100.0, -50.0, -10.0], nothing) == 3
    @test_throws ErrorException TethysDrift._surface_depth_index(
        [-100.0, -50.0, -10.0], 7)

    attrs = Dict{String, Any}(
        "bottom_height" => [[1.0, 2.0], [3.0, 4.0]],
        "bottom_height_shape" => [2, 2]
    )
    @test TethysDrift._parse_bottom_height(attrs, 2, 2) == [1.0 3.0; 2.0 4.0]
    @test_throws ErrorException TethysDrift._parse_bottom_height(
        Dict{String, Any}("bottom_height" => [1.0, 2.0, 3.0]), 2, 2)
end

@testset "Regression: multi-panel dashboard accepts real connectivity" begin
    lons = [-64.0, -63.0, -62.0]
    lats = [44.0, 45.0, 46.0]
    depths = [-100.0, -50.0, -10.0]
    nx, ny, nz = 3, 3, 3
    T = [4.0 + 0.1i - 0.02k for i in 1:nx, j in 1:ny, k in 1:nz]
    S = [32.0 + 0.2k for i in 1:nx, j in 1:ny, k in 1:nz]
    u = fill(0.15, nx, ny, nz)
    v = fill(-0.05, nx, ny, nz)
    w = zeros(nx, ny, nz)
    bathy = fill(-200.0, nx, ny)
    hydro = (
        lons = lons, lats = lats, depths = depths, u = u, v = v, w = w,
        temperature = T, salinity = S, speed = hypot.(u, v),
        diffusion = fill(NaN, nx, ny, nz), stratification = zeros(nx, ny, nz),
        bathymetry = bathy, elevation = bathy, time_seconds = 0.0,
        depth_index = 3, depth_m = -10.0
    )
    conn = (matrix = [0.7 0.3; 0.2 0.8], strata_names = ["A", "B"])
    fig = TethysDrift.plot_multi_panel_dashboard(
        hydro; connectivity = conn, output_path = nothing)
    @test fig !== nothing
end

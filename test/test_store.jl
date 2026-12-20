using Test
using TethysDrift
const TethysDrift = TethysDrift
using Tethys
using Zarr

const FIXTURE = normpath(joinpath(@__DIR__, "fixtures", "hydrodynamics.zarr",
                                  "hydrodynamics.zarr"))

# The fixture directory is gitignored, so a fresh clone has no store to read.
# Build a small one in place rather than skipping the only tests of the reader.
if !isdir(FIXTURE)
    mkpath(FIXTURE)
    root = Zarr.zgroup(FIXTURE)
    _zput(g, name, arr) = begin
        za = Zarr.zcreate(eltype(arr), g, name, size(arr)...)
        za[:] = arr
        za
    end
    lons = [-64.0, -63.0, -62.0, -61.0, -60.0]
    lats = [44.0, 44.5, 45.0, 45.5]
    depths = [-100.0, -10.0]
    times = [0.0, 10800.0, 21600.0]
    nx, ny, nz, nt = length(lons), length(lats), length(depths), length(times)
    _zput(root, "lon", lons)
    _zput(root, "lat", lats)
    _zput(root, "z", depths)
    _zput(root, "time", times)
    _zput(root, "u", fill(0.1, nx, ny, nz, nt))
    _zput(root, "v", fill(-0.05, nx, ny, nz, nt))
    _zput(root, "w", zeros(nx, ny, nz, nt))
    _zput(root, "T", fill(12.0, nx, ny, nz, nt))
end

@testset "Store Reader" begin
    @test isdir(FIXTURE)
    local s = TethysDrift.open_hydrodynamics(FIXTURE)
    @test sort(collect(s.variables)) == ["T", "u", "v", "w"]
    @test length(s.axes.lon) == 5
    @test length(s.axes.lat) == 4
    @test length(s.axes.depth) == 2

    # The time axis is the store's own coordinate, read back through Tethys rather than
    # assumed -- and rather than from a `time.json` sidecar, which the writer no longer
    # keeps now that the axis lives inside the dataset.
    local back = Tethys.load_dataset(FIXTURE; backend = :zarr)
    @test s.times == collect(Float64, back.coords[:time].data)
    @test length(s.times) == 3

    # A field at an interval is the value written.
    local T0 = TethysDrift.variable(s, "T", 1)
    @test size(T0) == (5, 4, 2)
    @test T0[1, 1, 1] == 12.0

    # The interpolator the tracker integrates against.
    local fn = TethysDrift.create_flow_interpolator(FIXTURE)
    local v = fn(0.0, 0.0, -2.0, 0.0)
    @test v.T == 12.0
    @test isfinite(v.u) && isfinite(v.v) && isfinite(v.w)

    # Outside the domain it clamps rather than erroring, so a track that wanders past the
    # boundary still returns a real velocity.
    @test isfinite(fn(1e6, -1e6, 0.0, 0.0).T)

    # Absence and incomplete metadata are errors
    @test_throws Exception TethysDrift.open_hydrodynamics(
        normpath(joinpath(@__DIR__, "fixtures", "absent.zarr")))
    @test_throws Exception TethysDrift.create_flow_interpolator(
        FIXTURE; fields = ("u", "nonsense"))
    local s2 = TethysDrift.open_hydrodynamics(FIXTURE)
    @test_throws Exception TethysDrift.variable(s2, "T", 10_000)
end

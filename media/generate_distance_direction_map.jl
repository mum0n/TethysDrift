# generate_distance_direction_map.jl
# Smoothed spatial map of distance travelled and mean drift direction before
# settlement for TethysDrift.
#
# Uses Gaussian kernel smoothing (sigma = 25 km, cutoff = 60 km) evaluated at
# settled larval positions (`settled_successful`, n = 496) from:
#   `../lakehouse/TethysDrift/snowcrab/larval_trajectories.zarr`
#
#   - Panel A: Kernel-weighted mean net displacement (release -> settlement, km)
#   - Panel B: Kernel-weighted circular mean drift bearing (deg CW from North),
#              smoothed via vector components (cos(theta), sin(theta)) to prevent
#              wraparound artifacts, with overlaid unit direction arrows.
#
# Outputs:
#   media/settlement_distance_direction.png
#   media/settlement_distance_direction_summary.csv
#
# Usage (from the TethysDrift project root):
#   julia --project=. media/generate_distance_direction_map.jl

using CairoMakie
using DelimitedFiles
using Printf
using Statistics
using Zarr
using Tethys: Tethys, TethysBathy

const MEDIA = @__DIR__
const ROOT = dirname(MEDIA)
const DATA = joinpath(dirname(ROOT), "lakehouse", "TethysDrift", "data")
const ZARR_PATH = joinpath(
    dirname(ROOT), "lakehouse", "TethysDrift", "snowcrab", "larval_trajectories.zarr"
)
const OUT_PNG = joinpath(MEDIA, "settlement_distance_direction.png")
const OUT_CSV = joinpath(MEDIA, "settlement_distance_direction_summary.csv")

const KERNEL_SIGMA_KM = 25.0
const KERNEL_CUTOFF_KM = 60.0
const MIN_WEIGHT_SUM = 0.6

"""Great-circle Haversine distance in kilometers between two lon/lat points."""
function haversine_km(lon1::Float64, lat1::Float64, lon2::Float64, lat2::Float64)
    r_earth = 6371.0
    dlat = deg2rad(lat2 - lat1)
    dlon = deg2rad(lon2 - lon1)
    a = sin(dlat / 2)^2 + cos(deg2rad(lat1)) * cos(deg2rad(lat2)) * sin(dlon / 2)^2
    return 2.0 * r_earth * asin(min(1.0, sqrt(a)))
end

"""Initial forward compass bearing in degrees [0, 360) CW from North."""
function forward_bearing_deg(lon1::Float64, lat1::Float64, lon2::Float64, lat2::Float64)
    p1 = deg2rad(lat1)
    p2 = deg2rad(lat2)
    dl = deg2rad(lon2 - lon1)
    y = sin(dl) * cos(p2)
    x = cos(p1) * sin(p2) - sin(p1) * cos(p2) * cos(dl)
    return mod(rad2deg(atan(y, x)), 360.0)
end

"""Circular mean bearing (deg [0, 360)) and resultant vector length R in [0, 1]."""
function circular_mean_bearing(bearings_deg::AbstractVector{Float64})
    isempty(bearings_deg) && return (NaN, NaN)
    s = mean(sind.(bearings_deg))
    c = mean(cosd.(bearings_deg))
    return (mod(rad2deg(atan(s, c)), 360.0), hypot(s, c))
end

"""Read a two-column lon,lat CFA boundary polygon file."""
function read_cfa(name::AbstractString)
    path = joinpath(DATA, name)
    isfile(path) || error("Missing CFA polygon file: $path")
    tbl = readdlm(path, ',', Float64; skipstart = 1)
    size(tbl, 2) == 2 || error("$path must contain lon,lat columns")
    return tbl[:, 1], tbl[:, 2]
end

"""Ray-casting point-in-polygon test."""
function point_in_poly(px::Float64, py::Float64, vx::Vector{Float64}, vy::Vector{Float64})
    n = length(vx)
    inside = false
    j = n
    for i in 1:n
        xi, yi = vx[i], vy[i]
        xj, yj = vx[j], vy[j]
        if ((yi > py) != (yj > py)) &&
           (px < (xj - xi) * (py - yi) / (yj - yi) + xi)
            inside = !inside
        end
        j = i
    end
    return inside
end

"""Overlay closed/open coastline rings on a native lon/lat Makie axis."""
function overlay_coast!(ax, coastline)
    isnothing(coastline) && return nothing
    for p in coastline
        length(p.lons) >= 2 || continue
        pts = Point2f.(Float64.(p.lons), Float64.(p.lats))
        is_closed = length(p.lons) >= 3 &&
                    p.lons[begin] == p.lons[end] &&
                    p.lats[begin] == p.lats[end]
        if is_closed
            poly!(ax, pts; color = :grey92, strokecolor = :grey25, strokewidth = 0.8)
        else
            lines!(ax, pts; color = :grey25, linewidth = 0.8)
        end
    end
    return nothing
end

# -----------------------------------------------------------------------------
# Load archived trajectories and compute per-recruit displacement & bearing
# -----------------------------------------------------------------------------
isdir(ZARR_PATH) || error("Missing trajectory archive: $ZARR_PATH")
g = zopen(ZARR_PATH, "r")
ss_grp = g.groups["settlement_status"]
ss_pal = Symbol.(ss_grp.attrs["_palette"])
status = [ss_pal[Int(c)] for c in ss_grp.arrays["codes"][:]]

lons = Float64.(g.arrays["lons"][:, :])
lats = Float64.(g.arrays["lats"][:, :])

succ_idx = findall(==(:settled_successful), status)
n_succ = length(succ_idx)

rel_lons = lons[succ_idx, 1]
rel_lats = lats[succ_idx, 1]
end_lons = lons[succ_idx, end]
end_lats = lats[succ_idx, end]

dist_km = [haversine_km(rel_lons[k], rel_lats[k], end_lons[k], end_lats[k]) for k in 1:n_succ]
bear_deg = [forward_bearing_deg(rel_lons[k], rel_lats[k], end_lons[k], end_lats[k]) for k in 1:n_succ]
sin_b = sind.(bear_deg)
cos_b = cosd.(bear_deg)

n_lon, n_lat = read_cfa("cfanorth.dat")
s_lon, s_lat = read_cfa("cfasouth.dat")
x_lon, x_lat = read_cfa("cfa4x.dat")

cfa_defs = [
    ("N-ENS", n_lon, n_lat, :black, (-59.70, 46.58)),
    ("S-ENS", s_lon, s_lat, :black, (-61.60, 44.30)),
    ("CFA 4X", x_lon, x_lat, :darkorange3, (-65.45, 43.30)),
]

classify_cfa = function(lo, la)
    if point_in_poly(lo, la, n_lon, n_lat)
        return "CFA North"
    elseif point_in_poly(lo, la, s_lon, s_lat)
        return "CFA South"
    elseif point_in_poly(lo, la, x_lon, x_lat)
        return "CFA 4X"
    else
        return "Outside / Offshore"
    end
end

# -----------------------------------------------------------------------------
# Write CFA-level receiving-side distance & direction summary CSV
# -----------------------------------------------------------------------------
dest_cfa = [classify_cfa(end_lons[k], end_lats[k]) for k in 1:n_succ]
strata = ["CFA North", "CFA South", "CFA 4X", "Outside / Offshore"]

open(OUT_CSV, "w") do io
    println(io, "# Net displacement and circular mean drift direction by receiving stratum.")
    println(io, "# Source: lakehouse/TethysDrift/snowcrab/larval_trajectories.zarr " *
                "(settled_successful n = $n_succ).")
    println(io, "destination_cfa,n_settled,dist_median_km,dist_mean_km," *
                "dist_sd_km,dist_p90_km,mean_bearing_deg,resultant_R")
    for st in strata
        idx = findall(==(st), dest_cfa)
        ds = dist_km[idx]
        bs = bear_deg[idx]
        mb, rlen = circular_mean_bearing(bs)
        @printf(
            io, "%s,%d,%.1f,%.1f,%.1f,%.1f,%.1f,%.3f\n",
            st, length(idx), median(ds), mean(ds), std(ds), quantile(ds, 0.9), mb, rlen
        )
    end
end
println("Wrote summary CSV: $OUT_CSV")

# -----------------------------------------------------------------------------
# Gaussian kernel-smoothed spatial fields (0.06 deg grid)
# -----------------------------------------------------------------------------
lon_min, lon_max = -67.3, -57.2
lat_min, lat_max = 42.3, 47.7
glons = collect(range(lon_min, lon_max; step = 0.06))
glats = collect(range(lat_min, lat_max; step = 0.06))
nx, ny = length(glons), length(glats)

dist_map = fill(NaN, nx, ny)
dir_map = fill(NaN, nx, ny)
coh_map = fill(NaN, nx, ny)
dx_map = fill(NaN, nx, ny)
dy_map = fill(NaN, nx, ny)

inv_2s2 = 0.5 / KERNEL_SIGMA_KM^2
for (i, lo) in enumerate(glons), (j, la) in enumerate(glats)
    wsum = 0.0
    dsum = 0.0
    ssum = 0.0
    csum = 0.0
    for k in 1:n_succ
        dkm = haversine_km(lo, la, end_lons[k], end_lats[k])
        dkm <= KERNEL_CUTOFF_KM || continue
        w = exp(-dkm^2 * inv_2s2)
        wsum += w
        dsum += w * dist_km[k]
        ssum += w * sin_b[k]
        csum += w * cos_b[k]
    end
    if wsum >= MIN_WEIGHT_SUM
        dist_map[i, j] = dsum / wsum
        dir_map[i, j] = mod(rad2deg(atan(ssum, csum)), 360.0)
        coh = hypot(ssum, csum) / wsum
        coh_map[i, j] = coh
        dx_map[i, j] = ssum / wsum # East component of mean direction
        dy_map[i, j] = csum / wsum # North component of mean direction
    end
end

# Resolve coastline polygons from cached parquet or TethysBathy
coast = let cached = joinpath(
        dirname(ROOT), "lakehouse", "TethysBathy", "raw", "natural_earth.parquet"
    )
    if isfile(cached)
        Tethys.load_coastline_polygons(cached)
    else
        try
            TethysBathy.resolve_coastline(
                region = (lon_min - 0.5, lon_max + 0.5, lat_min - 0.5, lat_max + 0.5)
            )
        catch err
            @warn "Could not resolve coastline from TethysBathy: $err"
            nothing
        end
    end
end

lat_mid = 0.5 * (lat_min + lat_max)
aspect_ratio = cos(deg2rad(lat_mid))

fig = Figure(size = (1320, 560), fontsize = 13)
Label(
    fig[0, 1:4],
    "Distance Travelled and Mean Drift Direction Before Settlement " *
    "(Gaussian σ = $(Int(KERNEL_SIGMA_KM)) km, settled n = $n_succ)",
    fontsize = 16, font = :bold
)

# Panel A: Smoothed net displacement (km)
ax1 = Axis(
    fig[1, 1],
    title = "A. Mean distance travelled (release to settlement)",
    xlabel = "Longitude (°E)",
    ylabel = "Latitude (°N)",
    aspect = AxisAspect((lon_max - lon_min) * aspect_ratio / (lat_max - lat_min))
)
hm1 = heatmap!(
    ax1, glons, glats, dist_map;
    colormap = :batlow,
    colorrange = (50.0, 400.0),
    lowclip = :midnightblue,
    highclip = :lightyellow,
    nan_color = :transparent
)
contour!(
    ax1, glons, glats, dist_map;
    levels = [100.0, 200.0, 300.0],
    color = (:white, 0.55), linewidth = 0.9, labels = true, labelsize = 9
)
overlay_coast!(ax1, coast)
for (label, vx, vy, col_cfa, (lx, ly)) in cfa_defs
    lines!(ax1, vx, vy; color = col_cfa, linewidth = 1.6, linestyle = :dash)
    txt_col = col_cfa == :darkorange3 ? :black : col_cfa
    text!(ax1, lx, ly; text = label, color = :white, fontsize = 11, font = :bold,
          align = (:center, :center), strokewidth = 2.0, strokecolor = :black)
end
xlims!(ax1, lon_min, lon_max)
ylims!(ax1, lat_min, lat_max)
Colorbar(fig[1, 2], hm1, label = "Net displacement (km)", width = 14)

# Panel B: Smoothed mean drift bearing (cyclic colormap + direction arrows)
ax2 = Axis(
    fig[1, 3],
    title = "B. Mean drift direction (bearing, release to settlement)",
    xlabel = "Longitude (°E)",
    ylabel = "",
    aspect = AxisAspect((lon_max - lon_min) * aspect_ratio / (lat_max - lat_min))
)
hm2 = heatmap!(
    ax2, glons, glats, dir_map;
    colormap = :romaO,
    colorrange = (0.0, 360.0),
    nan_color = :transparent
)
# Overlay sparse unit-scaled arrows proportional to directional coherence R
q_step = 7
qx = Float64[]
qy = Float64[]
qu = Float64[]
qv = Float64[]
for i in 4:q_step:nx, j in 4:q_step:ny
    if isfinite(dx_map[i, j]) && isfinite(dy_map[i, j]) && coh_map[i, j] >= 0.20
        push!(qx, glons[i])
        push!(qy, glats[j])
        # Compensate eastward component by 1/cos(lat) so displayed arrow angle
        # matches the true compass bearing under the AxisAspect(cos(lat_mid)) scaling.
        push!(qu, dx_map[i, j] * 0.30 / aspect_ratio)
        push!(qv, dy_map[i, j] * 0.30)
    end
end
arrows2d!(ax2, qx, qy, qu, qv; color = (:black, 0.72), shaftwidth = 1.2,
          tipwidth = 5.5, tiplength = 5.5)
overlay_coast!(ax2, coast)
for (label, vx, vy, col_cfa, (lx, ly)) in cfa_defs
    lines!(ax2, vx, vy; color = col_cfa, linewidth = 1.6, linestyle = :dash)
    text!(ax2, lx, ly; text = label, color = :white, fontsize = 11, font = :bold,
          align = (:center, :center), strokewidth = 2.0, strokecolor = :black)
end
xlims!(ax2, lon_min, lon_max)
ylims!(ax2, lat_min, lat_max)
dir_ticks = ([0.0, 45.0, 90.0, 135.0, 180.0, 225.0, 270.0, 315.0, 360.0],
             ["N (0°)", "NE", "E (90°)", "SE", "S (180°)", "SW", "W (270°)", "NW", "N (360°)"])
Colorbar(fig[1, 4], hm2, label = "Mean bearing (°CW from N)", ticks = dir_ticks, width = 14)

colgap!(fig.layout, 10)
rowgap!(fig.layout, 10)
save(OUT_PNG, fig; px_per_unit = 2)
println("Wrote figure: $OUT_PNG")

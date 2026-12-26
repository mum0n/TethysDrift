# generate_settlement_map.jl
# Moving-window spatial settlement rate map and CFA summary CSV for TethysDrift.
#
# Evaluates a circular neighborhood (default radius R = 45 km, area 6362 km^2) on
# a regular lon/lat grid over the Scotian Shelf using archived trajectories from
# `../lakehouse/TethysDrift/snowcrab/larval_trajectories.zarr`:
#   - Panel A: Released larvae count within R km (log10 scale, smoothed)
#   - Panel B: Successfully settled larvae count within R km (log10 scale, smoothed)
#   - Panel C: Local settlement ratio (settled / released, log10 diverging scale,
#              centered at 1.0, masked where released < 3, smoothed)
#
# Outputs:
#   media/settlement_moving_window.png
#   media/settlement_moving_window_summary.csv
#
# Usage (from the TethysDrift project root):
#   julia --project=. media/generate_settlement_map.jl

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
const OUT_PNG = joinpath(MEDIA, "settlement_moving_window.png")
const OUT_CSV = joinpath(MEDIA, "settlement_moving_window_summary.csv")

const WINDOW_RADIUS_KM = 45.0
const SUMMARY_RADII_KM = (40.0, 45.0, 50.0)
const MIN_RELEASED_RATIO = 3
const SMOOTH_SIGMA_CELLS = 1.2 # minor Gaussian smoothing (~8 km at 0.06 deg)

"""Great-circle Haversine distance in kilometers between two lon/lat points."""
function haversine_km(lon1::Float64, lat1::Float64, lon2::Float64, lat2::Float64)
    r_earth = 6371.0
    dlat = deg2rad(lat2 - lat1)
    dlon = deg2rad(lon2 - lon1)
    a = sin(dlat / 2)^2 + cos(deg2rad(lat1)) * cos(deg2rad(lat2)) * sin(dlon / 2)^2
    return 2.0 * r_earth * asin(min(1.0, sqrt(a)))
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

"""Count points within `radius_km` of each `(lon, lat)` grid node."""
function moving_window_counts(
    glons::AbstractVector{Float64},
    glats::AbstractVector{Float64},
    plons::AbstractVector{Float64},
    plats::AbstractVector{Float64},
    radius_km::Float64
)
    nx, ny = length(glons), length(glats)
    counts = zeros(Float64, nx, ny)
    for (i, lo) in enumerate(glons), (j, la) in enumerate(glats)
        c = 0
        for k in eachindex(plons)
            if haversine_km(lo, la, plons[k], plats[k]) <= radius_km
                c += 1
            end
        end
        counts[i, j] = c
    end
    return counts
end

"""Normalized 2D Gaussian smoothing over finite cells (NaN-aware)."""
function gaussian_smooth_nan(field::AbstractMatrix{Float64}, sigma::Float64)
    sigma <= 0.0 && return copy(field)
    rad = max(1, ceil(Int, 3.0 * sigma))
    nx, ny = size(field)
    out = fill(NaN, nx, ny)
    for i in 1:nx, j in 1:ny
        isfinite(field[i, j]) || continue
        wsum = 0.0
        vsum = 0.0
        for di in -rad:rad, dj in -rad:rad
            ii = i + di
            jj = j + dj
            (1 <= ii <= nx && 1 <= jj <= ny) || continue
            val = field[ii, jj]
            isfinite(val) || continue
            w = exp(-0.5 * (di^2 + dj^2) / sigma^2)
            wsum += w
            vsum += w * val
        end
        if wsum > 0.0
            out[i, j] = vsum / wsum
        end
    end
    return out
end

"""Log10 transform that masks non-positive and non-finite entries to NaN."""
function safe_log10_field(field::AbstractMatrix{Float64})
    out = fill(NaN, size(field))
    for idx in eachindex(field)
        v = field[idx]
        if isfinite(v) && v > 0.0
            out[idx] = log10(v)
        end
    end
    return out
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
# Load archived trajectories and CFA polygons
# -----------------------------------------------------------------------------
isdir(ZARR_PATH) || error("Missing trajectory archive: $ZARR_PATH")
g = zopen(ZARR_PATH, "r")
ss_grp = g.groups["settlement_status"]
ss_pal = Symbol.(ss_grp.attrs["_palette"])
status = [ss_pal[Int(c)] for c in ss_grp.arrays["codes"][:]]

lons = Float64.(g.arrays["lons"][:, :])
lats = Float64.(g.arrays["lats"][:, :])
rel_lons = lons[:, 1]
rel_lats = lats[:, 1]

succ_idx = findall(==(:settled_successful), status)
succ_lons = lons[succ_idx, end]
succ_lats = lats[succ_idx, end]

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
# Compute moving-window summary CSV for R = 40, 45, 50 km (0.1 deg grid)
# -----------------------------------------------------------------------------
slons = collect(-67.0:0.1:-57.0)
slats = collect(42.5:0.1:47.5)
cfa_names = ["CFA North", "CFA South", "CFA 4X"]

open(OUT_CSV, "w") do io
    println(io, "# Moving-window spatial settlement rate summary by CFA polygon.")
    println(io, "# Source: lakehouse/TethysDrift/snowcrab/larval_trajectories.zarr " *
                "(n = $(length(status)), settled_successful = $(length(succ_idx))).")
    println(io, "radius_km,area_km2,cfa,grid_n,settled_median,settled_mean," *
                "settled_p90,settled_max,released_median,released_mean," *
                "ratio_median,ratio_mean")
    for r_km in SUMMARY_RADII_KM
        area = pi * r_km^2
        rel_grid = moving_window_counts(slons, slats, rel_lons, rel_lats, r_km)
        set_grid = moving_window_counts(slons, slats, succ_lons, succ_lats, r_km)
        for name in cfa_names
            vals_s = Float64[]
            vals_r = Float64[]
            vals_rat = Float64[]
            for (i, lo) in enumerate(slons), (j, la) in enumerate(slats)
                classify_cfa(lo, la) == name || continue
                rs = rel_grid[i, j]
                ss = set_grid[i, j]
                push!(vals_s, ss)
                push!(vals_r, rs)
                if rs >= MIN_RELEASED_RATIO
                    push!(vals_rat, ss / rs)
                end
            end
            @printf(
                io, "%.1f,%.0f,%s,%d,%.2f,%.2f,%.2f,%.0f,%.2f,%.2f,%.3f,%.3f\n",
                r_km, area, name, length(vals_s),
                median(vals_s), mean(vals_s), quantile(vals_s, 0.9), maximum(vals_s),
                median(vals_r), mean(vals_r),
                isempty(vals_rat) ? NaN : median(vals_rat),
                isempty(vals_rat) ? NaN : mean(vals_rat)
            )
        end
    end
end
println("Wrote summary CSV: $OUT_CSV")

# -----------------------------------------------------------------------------
# High-resolution 45 km moving-window map (0.06 deg grid, smoothed, log10 scale)
# -----------------------------------------------------------------------------
lon_min, lon_max = -67.3, -57.2
lat_min, lat_max = 42.3, 47.7
glons = collect(range(lon_min, lon_max; step = 0.06))
glats = collect(range(lat_min, lat_max; step = 0.06))

rel_raw = moving_window_counts(glons, glats, rel_lons, rel_lats, WINDOW_RADIUS_KM)
set_raw = moving_window_counts(glons, glats, succ_lons, succ_lats, WINDOW_RADIUS_KM)

# Mask empty domain cells prior to NaN-aware Gaussian smoothing
rel_masked = copy(rel_raw)
rel_masked[rel_raw .<= 0.0] .= NaN
set_masked = copy(set_raw)
set_masked[(rel_raw .<= 0.0) .& (set_raw .<= 0.0)] .= NaN

rel_sm = gaussian_smooth_nan(rel_masked, SMOOTH_SIGMA_CELLS)
set_sm = gaussian_smooth_nan(set_masked, SMOOTH_SIGMA_CELLS)

# Ratio computed from smoothed fields where raw released count >= MIN_RELEASED_RATIO
rat_sm = fill(NaN, size(rel_raw))
for i in eachindex(glons), j in eachindex(glats)
    if rel_raw[i, j] >= MIN_RELEASED_RATIO && isfinite(rel_sm[i, j]) && rel_sm[i, j] > 0.0 &&
       isfinite(set_sm[i, j]) && set_sm[i, j] > 0.0
        rat_sm[i, j] = set_sm[i, j] / rel_sm[i, j]
    end
end

rel_log = safe_log10_field(rel_sm)
set_log = safe_log10_field(set_sm)
rat_log = safe_log10_field(rat_sm)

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

win_area = round(Int, pi * WINDOW_RADIUS_KM^2)
lat_mid = 0.5 * (lat_min + lat_max)
aspect_ratio = cos(deg2rad(lat_mid))

fig = Figure(size = (1680, 520), fontsize = 13)
Label(
    fig[0, 1:6],
    "Spatial Moving-Window Settlement Analysis " *
    "(R = $(Int(WINDOW_RADIUS_KM)) km, area = $(win_area) km², " *
    "log10 scale, n = $(length(status)))",
    fontsize = 16, font = :bold
)

count_ticks_a = (log10.([1.0, 2.0, 5.0, 10.0, 20.0, 40.0]),
                 ["1", "2", "5", "10", "20", "40"])
count_ticks_b = (log10.([0.5, 1.0, 2.0, 5.0, 10.0, 20.0]),
                 ["0.5", "1", "2", "5", "10", "20"])
ratio_ticks = (log10.([0.1, 0.25, 0.5, 1.0, 2.0, 4.0]),
               ["0.1", "0.25", "0.5", "1.0", "2.0", "4.0"])

panels = [
    ("A. Released larvae (count in $(Int(WINDOW_RADIUS_KM)) km)", rel_log,
     Reverse(:batlow), (log10(1.0), log10(50.0)), "Count (log10)", count_ticks_a,
     false, :navy),
    ("B. Settled larvae (count in $(Int(WINDOW_RADIUS_KM)) km)", set_log,
     Reverse(:lajolla), (log10(0.5), log10(25.0)), "Count (log10)", count_ticks_b,
     false, :navy),
    ("C. Settlement ratio (settled / released)", rat_log,
     :vik, (log10(0.1), log10(4.0)), "Ratio (log10; >1 import)", ratio_ticks,
     true, :navy),
]

for (idx, (ttl, field, cmap, crange, cblabel, cbticks, is_ratio, _)) in enumerate(panels)
    col = 2 * idx - 1
    ax = Axis(
        fig[1, col],
        title = ttl,
        xlabel = "Longitude (°E)",
        ylabel = idx == 1 ? "Latitude (°N)" : "",
        aspect = AxisAspect((lon_max - lon_min) * aspect_ratio / (lat_max - lat_min))
    )
    hm = heatmap!(
        ax, glons, glats, field;
        colormap = cmap,
        colorrange = crange,
        lowclip = is_ratio ? :darkblue : nothing,
        highclip = is_ratio ? :darkred : nothing,
        nan_color = :transparent
    )
    overlay_coast!(ax, coast)
    for (label, vx, vy, col_cfa, (lx, ly)) in cfa_defs
        line_col = col_cfa
        txt_col = idx == 3 ? :white : col_cfa
        lines!(ax, vx, vy; color = line_col, linewidth = 1.6, linestyle = :dash)
        text!(
            ax, lx, ly; text = label, color = txt_col,
            fontsize = 11, font = :bold, align = (:center, :center),
            strokewidth = idx == 3 ? 2.0 : 0.0, strokecolor = :black
        )
    end
    xlims!(ax, lon_min, lon_max)
    ylims!(ax, lat_min, lat_max)
    Colorbar(fig[1, col + 1], hm, label = cblabel, ticks = cbticks, width = 14)
end

colgap!(fig.layout, 10)
rowgap!(fig.layout, 10)
save(OUT_PNG, fig; px_per_unit = 2)
println("Wrote figure: $OUT_PNG")

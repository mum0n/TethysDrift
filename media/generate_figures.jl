# generate_figures.jl
# Demonstration figures for the TethysDrift manuscript:
#   cfa_domains.png         - CFA boundary polygons from data/cfa*.dat
#   connectivity_matrix.png - full-domain and viable-habitat inter-CFA P_ij
#
# The three contextual manuscript figures (seasonal cycles, regional
# circulation, consolidated CFA areas) are static assets in media/ and are
# checked for presence, not regenerated.
#
# Usage (from the TethysDrift project root):
#     julia --project=. media/generate_figures.jl

using CairoMakie
using DelimitedFiles
using Printf

const MEDIA = @__DIR__
const DATA = joinpath(dirname(dirname(MEDIA)), "lakehouse", "TethysDrift", "data")

# -----------------------------------------------------------------------------
# Verify the static contextual figures
# -----------------------------------------------------------------------------

required_assets = [
    "snowcrab_seasonal_cycles.png",
    "nw_atlantic_maritimes_circulation.png",
    "maritimes_consolidated_circulation_areas.png",
    "settlement_moving_window.png",
    "settlement_distance_direction.png",
]
for asset in required_assets
    path = joinpath(MEDIA, asset)
    isfile(path) || error("Missing manuscript figure asset: $path")
end

# -----------------------------------------------------------------------------
# CFA boundary polygons
# -----------------------------------------------------------------------------

read_cfa = function(name)
    path = joinpath(DATA, name)
    isfile(path) || error("Missing CFA polygon file: $path")
    table = readdlm(path, ',', Float64; skipstart = 1)
    size(table, 2) == 2 || error("$path must contain lon,lat columns")
    (Point2f.(table[:, 1], table[:, 2]), path)
end

north, north_path = read_cfa("cfanorth.dat")
south, south_path = read_cfa("cfasouth.dat")
fourx, fourx_path = read_cfa("cfa4x.dat")

fig = Figure(size = (900, 720), fontsize = 14)
ax = Axis(
    fig[1, 1],
    xlabel = "Longitude (deg E)", ylabel = "Latitude (deg N)",
    title = "Crab Fishing Area boundary polygons", aspect = DataAspect()
)
domains = [
    ("CFA North (20-22)", north, :steelblue),
    ("CFA South (23-24)", south, :seagreen),
    ("CFA 4X", fourx, :darkorange),
]
for (label, pts, color) in domains
    poly!(ax, pts, color = (color, 0.22), strokecolor = color, strokewidth = 2)
end
Legend(fig[1, 2], [LineElement(color = color, linewidth = 3) for (_, _, color) in domains],
       [label for (label, _, _) in domains], framevisible = false,
       title = "Source polygon")
save(joinpath(MEDIA, "cfa_domains.png"), fig)

# -----------------------------------------------------------------------------
# Baseline connectivity matrices (Section 3.3)
# -----------------------------------------------------------------------------
# The matrices live in CSV snapshots rather than in this script: a second copy
# typed into code silently contradicted the manuscript tables. Each file holds
# a header row (source, destination names) and one row per source stratum.

function read_connectivity(path)
    isfile(path) || error("Missing connectivity matrix: $path")
    rows = [strip(line) for line in readlines(path)
            if !isempty(strip(line)) && !startswith(strip(line), "#")]
    isempty(rows) && error("Empty connectivity matrix: $path")
    header = split(popfirst!(rows), ',')
    strata = String.(strip.(header[2:end]))
    n = length(strata)
    n > 0 || error("$path has no destination strata")
    P = zeros(Float64, n, n)
    for (i, row) in enumerate(rows)
        i > n && error("$path has more source rows than strata")
        cells = split(row, ',')
        length(cells) == n + 1 || error(
            "$path row $i has $(length(cells) - 1) values for $n strata")
        P[i, :] .= parse.(Float64, strip.(cells[2:end]))
        isapprox(sum(P[i, :]), 1.0; atol = 1e-3) || error(
            "$path row $i sums to $(sum(P[i, :])), not 1")
    end
    return P, strata
end

P_full, strata = read_connectivity(
    joinpath(MEDIA, "connectivity_matrix_full_domain.csv"))
P_viable, strata_viable = read_connectivity(
    joinpath(MEDIA, "connectivity_matrix_viable_habitat.csv"))
strata == strata_viable || error("The two connectivity snapshots name different strata")

panels = [
    ("Full-domain releases (n = 1200)", P_full),
    ("Viable-habitat releases (HSI > 0, n = 716)", P_viable),
]

fig2 = Figure(size = (1180, 560), fontsize = 14)
for (col, (title, P)) in enumerate(panels)
    ax2 = Axis(
        fig2[1, col],
        xticks = (1:length(strata), strata), yticks = (1:length(strata), strata),
        xlabel = "Destination stratum", ylabel = col == 1 ? "Source stratum" : "",
        title = title, xticklabelrotation = pi / 8
    )
    # heatmap! maps z[i, j] to (x = i, y = j), while the matrix is indexed
    # P[source, destination]. Transposing displays P[source, destination] at
    # (x = destination, y = source), matching the axis labels and annotations.
    hm = heatmap!(ax2, permutedims(P), colormap = :viridis, colorrange = (0, 1))
    for i in 1:length(strata), j in 1:length(strata)
        text!(ax2, i, j; text = @sprintf("%.3f", P[j, i]),
              align = (:center, :center),
              color = P[j, i] > 0.5 ? :black : :white, fontsize = 12)
    end
    col == length(panels) && Colorbar(fig2[1, col + 1], hm, label = "P(i -> j)")
end
save(joinpath(MEDIA, "connectivity_matrix.png"), fig2)

println("Wrote cfa_domains.png and connectivity_matrix.png to $MEDIA")
println("CFA polygons: $north_path, $south_path, $fourx_path")

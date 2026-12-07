# generate_figures.jl
# Demonstration figures for the TethysDrift manuscript:
#   cfa_domains.png         - CFA boundary polygons from data/cfa*.dat
#   connectivity_matrix.png - baseline inter-CFA transition probabilities
#
# The three contextual manuscript figures (seasonal cycles, regional
# circulation, consolidated CFA areas) are static assets in media/ and are
# checked for presence, not regenerated.
#
# Usage (from the TethysDrift project root):
#     julia --project=. media/generate_figures.jl

using CairoMakie
using DelimitedFiles

const MEDIA = @__DIR__
const DATA = joinpath(dirname(MEDIA), "data")

# -----------------------------------------------------------------------------
# Verify the static contextual figures
# -----------------------------------------------------------------------------

required_assets = [
    "snowcrab_seasonal_cycles.png",
    "nw_atlantic_maritimes_circulation.png",
    "maritimes_consolidated_circulation_areas.png",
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
# Baseline connectivity matrix (Section 3.3)
# -----------------------------------------------------------------------------

P = [
    0.267 0.333 0.000 0.400;
    0.046 0.759 0.083 0.111;
    0.000 0.286 0.714 0.000;
    0.111 0.153 0.028 0.708
]
strata = ["CFA North", "CFA South", "CFA 4X", "Outside"]

fig2 = Figure(size = (760, 620), fontsize = 14)
ax2 = Axis(
    fig2[1, 1],
    xticks = (1:4, strata), yticks = (1:4, strata),
    xlabel = "Destination stratum", ylabel = "Source stratum",
    title = "Baseline inter-CFA transition probabilities",
    xticklabelrotation = pi / 8
)
hm = heatmap!(ax2, P, colormap = :viridis, colorrange = (0, 1))
for i in 1:4, j in 1:4
    text!(ax2, i, j; text = string(round(P[j, i], digits = 3)),
          align = (:center, :center), color = P[j, i] > 0.5 ? :white : :black,
          fontsize = 13)
end
Colorbar(fig2[1, 2], hm, label = "P(i -> j)")
save(joinpath(MEDIA, "connectivity_matrix.png"), fig2)

println("Wrote cfa_domains.png and connectivity_matrix.png to $MEDIA")
println("CFA polygons: $north_path, $south_path, $fourx_path")

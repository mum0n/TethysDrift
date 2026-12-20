"""
    interactive_html.jl

Interactive Leaflet dashboard engine.

The standalone HTML dashboard and the JavaScript it embeds. One file, because
the embedded script calls the helpers and the helpers build the script;
separating them would split a template from the code that fills it.
"""

using CairoMakie
import CairoMakie: record
using Zarr

# Format a real scalar for RFC 8259 JSON, mapping non-finite values to `null`.
_json_num(x::Real; digits::Int = 4) = isfinite(x) ? string(round(x; digits = digits)) : "null"

# Escape a string for a JS string literal (run keys and titles are user-supplied).
_js_string(s) = replace(String(s), "\\" => "\\\\", "\"" => "\\\"",
                         "\n" => "\\n", "\r" => "\\r")

# Escape a string for HTML text content.
_html_escape(s) = replace(String(s), "&" => "&amp;", "<" => "&lt;", ">" => "&gt;")

"""
    export_interactive_tracks_html(
        output_path::AbstractString;
        trajectories::Union{Nothing, NamedTuple} = nothing,
        runs_data::Union{Nothing, AbstractDict} = nothing,
        hydrodynamics::Union{Nothing, NamedTuple, AbstractDict, Any} = nothing,
        gridded_dispersal::Union{Nothing, NamedTuple} = nothing,
        connectivity::Union{Nothing, NamedTuple} = nothing,
        recruitment_metrics::Union{Nothing, NamedTuple} = nothing,
        bathymetry::Union{Nothing, NamedTuple} = nothing,
        strata_definitions::Union{Nothing, AbstractVector} = nothing,
        title::AbstractString = "Interactive Larval Dispersal & Demographic Connectivity Map",
        max_tracks::Int = 0,
        max_points_per_track::Int = 0
    ) -> String

Generate an interactive HTML5 + Leaflet.js dashboard paired with a
zlib-compressed binary sidecar (`<stem>.data.zz`) containing the 4D Lagrangian
particle tracks, developmental stages, DVM behaviors, and settlement density.
Eulerian hydrodynamic grids and regional CFA overlays are omitted from the
dashboard payload.

When served over HTTP/HTTPS (including GitHub Pages or a local static server),
the HTML fetches `<stem>.data.zz` automatically and decompresses it in the
browser via `DecompressionStream("deflate")`. When opened directly over
`file://` where browser CORS blocks `fetch()`, a file-picker overlay allows
selecting `<stem>.data.zz` locally.

# Mathematical & Behavioral Visualization
- **4D Trajectories**: \$\\mathbf{x}_p(t) = (\\\\\\\\lambda_p(t), \\phi_p(t), z_p(t))\$ with
  temperature exposure \$T_p(t)\$ and cumulative degree-days \$DD_p(t)\$.
- **Developmental Molting Coloration**: Zoea I \$\\to\$ IV, Megalopa, Instar I (settled).
- **Playback Animation**: Interactive time-stepping simulation scrubber and velocity trails.

# Inputs
- `output_path::AbstractString`: Destination path (e.g. `"outputs/interactive_larval_tracks.html"`).
  A companion sidecar `<stem>.data.zz` is written alongside it.
- `trajectories::NamedTuple`: Particle tracking trajectory NamedTuple.
- `runs_data`: Optional dictionary mapping run names to data bundles.
- `hydrodynamics`: Retained as a no-op keyword for signature compatibility; ignored.
- `gridded_dispersal`: Optional 2D spatial dispersal fields.
- `connectivity`: Optional connectivity transition matrix.
- `recruitment_metrics`: Optional summary recruitment metrics.
- `bathymetry`: Retained as a no-op keyword for signature compatibility; ignored.
- `strata_definitions`: Optional spatial management boundaries.
- `title::AbstractString`: Dashboard header title.
- `max_tracks::Int`: Optional upper bound on exported tracks (`<= 0` exports all tracks).
- `max_points_per_track::Int`: Optional upper bound on time points per track
  (`<= 0` exports all time points).

# Outputs
- `String`: Path to the generated interactive HTML file.
"""
function export_interactive_tracks_html(
    output_path::AbstractString;
    trajectories::Union{Nothing, NamedTuple} = nothing,
    runs_data::Union{Nothing, AbstractDict} = nothing,
    hydrodynamics::Union{Nothing, NamedTuple, AbstractDict, Any} = nothing,
    gridded_dispersal::Union{Nothing, NamedTuple} = nothing,
    connectivity::Union{Nothing, NamedTuple} = nothing,
    recruitment_metrics::Union{Nothing, NamedTuple} = nothing,
    bathymetry::Union{Nothing, NamedTuple} = nothing,
    strata_definitions::Union{Nothing, AbstractVector} = nothing,
    title::AbstractString = "Interactive Larval Dispersal & Demographic Connectivity Map",
    start_date_iso::AbstractString = "2021-01-01",
    max_tracks::Int = 0,
    max_points_per_track::Int = 0
)::String
    out_dir = dirname(output_path)
    if !isempty(out_dir) && !isdir(out_dir)
        mkpath(out_dir)
    end

    # 1. Structure runs dictionary
    runs_dict = Dict{String, Any}()
    if !isnothing(runs_data) && !isempty(runs_data)
        for (k, v) in runs_data
            key_str = string(k)
            t_obj = hasproperty(v, :trajectories) ? v.trajectories : (v isa NamedTuple && hasproperty(v, :lons) ? v : nothing)
            if !isnothing(t_obj)
                runs_dict[key_str] = (
                    trajectories = t_obj,
                    gridded_dispersal = hasproperty(v, :gridded_dispersal) ? v.gridded_dispersal : (hasproperty(v, :empirical_movement) ? v.empirical_movement : gridded_dispersal),
                    connectivity = hasproperty(v, :connectivity) ? v.connectivity : connectivity,
                    recruitment_metrics = hasproperty(v, :recruitment_metrics) ? v.recruitment_metrics : recruitment_metrics,
                    hydrodynamics = hasproperty(v, :hydrodynamics) ? v.hydrodynamics : (hasproperty(v, :model) ? v.model : hydrodynamics)
                )
            end
        end
    elseif !isnothing(trajectories)
        runs_dict["Active Simulation"] = (
            trajectories = trajectories,
            gridded_dispersal = gridded_dispersal,
            connectivity = connectivity,
            recruitment_metrics = recruitment_metrics,
            hydrodynamics = hydrodynamics
        )
    else
        error("Either `trajectories` or `runs_data` must be provided to `export_interactive_tracks_html`.")
    end

    # 2. Serialize each run
    # Colour-scale maxima, accumulated across runs so the dashboard palette and
    # legend match the payload instead of assuming 200 m / 12 °C / 270 DD.
    depth_scale = 0.0
    temp_scale = 0.0
    dd_scale = 0.0
    run_json_blocks = String[]
    for (run_key, run_data) in runs_dict
        trajs = canonicalize_trajectories(run_data.trajectories)
        lons = trajs.lons
        lats = trajs.lats
        depths = trajs.depths
        stages = trajs.stages
        times = trajs.times
        n_p, n_t = size(lons)

        temps = trajs.temperatures
        dds = trajs.degree_days_timeseries
        survs = trajs.survival_probability

        for x in depths
            isfinite(x) && (depth_scale = max(depth_scale, abs(Float64(x))))
        end
        for x in temps
            isfinite(x) && (temp_scale = max(temp_scale, Float64(x)))
        end
        for x in dds
            isfinite(x) && (dd_scale = max(dd_scale, Float64(x)))
        end

        statuses = [string(s) for s in trajs.settlement_status]
        alive = trajs.alive
        ages = trajs.settlement_age
        ids = trajs.ids

        # Optional uniform decimation when max_tracks > 0 or max_points_per_track > 0.
        # Defaults (<= 0) retain all tracks and time steps in the compressed sidecar;
        # summary statistics are always computed from full-resolution arrays.
        track_idx = if max_tracks > 0 && n_p > max_tracks
            unique(round.(Int, range(1, n_p, length = max_tracks)))
        else
            collect(1:n_p)
        end
        time_idx = if max_points_per_track > 0 && n_t > max_points_per_track
            unique(round.(Int, range(1, n_t, length = max_points_per_track)))
        else
            collect(1:n_t)
        end
        n_tracks_shown = length(track_idx)
        n_points_shown = length(time_idx)
        t_days = [round(times[t] / 86400.0, digits = 3) for t in time_idx]
        decimated = (n_tracks_shown < n_p) || (n_points_shown < n_t)
        if decimated
            @info "export_interactive_tracks_html: decimated payload to " *
                  "$n_tracks_shown of $n_p tracks and $n_points_shown of $n_t time points. " *
                  "Statistics are computed from full-resolution arrays and are unaffected."
        end

        release_hsis = compute_release_hsi(trajs)
        p_entries = String[]
        for p in track_idx
            p_lons = [_json_num(lons[p, t]; digits = 4) for t in time_idx]
            p_lats = [_json_num(lats[p, t]; digits = 4) for t in time_idx]
            p_depths = [_json_num(depths[p, t]; digits = 0) for t in time_idx]
            p_temps = [_json_num(temps[p, t]; digits = 1) for t in time_idx]
            p_dds = [_json_num(dds[p, t]; digits = 1) for t in time_idx]
            p_survs = [_json_num(survs[p, t]; digits = 3) for t in time_idx]
            p_stages = [string(stages[p, t]) for t in time_idx]

            push!(p_entries, """{
                "id": $(ids[p]),
                "status": "$(statuses[p])",
                "alive": $(alive[p]),
                "release_hsi": $(_json_num(release_hsis[p]; digits = 3)),
                "settlement_age_days": $(_json_num(ages[p] / 86400.0; digits = 2)),
                "lons": [$(join(p_lons, ","))],
                "lats": [$(join(p_lats, ","))],
                "depths": [$(join(p_depths, ","))],
                "temps": [$(join(p_temps, ","))],
                "dds": [$(join(p_dds, ","))],
                "survs": [$(join(p_survs, ","))],
                "stages": [$(join(["\"$s\"" for s in p_stages], ","))]
            }""")
        end
        particles_json = "[" * join(p_entries, ",\n") * "]"

        # Gridded settlement density, velocity quivers, and thermal field
        g_disp = run_data.gridded_dispersal
        dens_entries = String[]
        quiver_entries = String[]
        therm_entries = String[]

        if !isnothing(g_disp) && hasproperty(g_disp, :lon_centers) && hasproperty(g_disp, :lat_centers)
            lons_c = g_disp.lon_centers
            lats_c = g_disp.lat_centers
            nx_c = length(lons_c)
            ny_c = length(lats_c)
            step_stride = max(1, round(Int, nx_c / 25))

            dens_raw = hasproperty(g_disp, :density) ? g_disp.density : (hasproperty(g_disp, :settlement_density) ? g_disp.settlement_density : nothing)
            dens_mat = (!isnothing(dens_raw) && size(dens_raw) == (nx_c, ny_c)) ? dens_raw : nothing

            has_u = hasproperty(g_disp, :u_mean) && size(g_disp.u_mean) == (nx_c, ny_c)
            has_v = hasproperty(g_disp, :v_mean) && size(g_disp.v_mean) == (nx_c, ny_c)
            has_diff = hasproperty(g_disp, :diffusivity) && size(g_disp.diffusivity) == (nx_c, ny_c)
            has_t = hasproperty(g_disp, :mean_exposure_temperature) && size(g_disp.mean_exposure_temperature) == (nx_c, ny_c)
            has_dd = hasproperty(g_disp, :mean_degree_days) && size(g_disp.mean_degree_days) == (nx_c, ny_c)

            for i in 1:step_stride:nx_c, j in 1:step_stride:ny_c
                lon_val = round(lons_c[i], digits = 4)
                lat_val = round(lats_c[j], digits = 4)

                # `isfinite`, not `!isnan`: Inf is not NaN and would be written as
                # the bare token `Inf`, which is invalid JSON. `_json_num` maps
                # non-finite values to `null`.
                if !isnothing(dens_mat) && isfinite(dens_mat[i, j]) && dens_mat[i, j] > 1e-4
                    push!(dens_entries, "{\"lon\":$(_json_num(lon_val)),\"lat\":$(_json_num(lat_val))," *
                                        "\"density\":$(_json_num(dens_mat[i, j]; digits = 5))}")
                end

                if has_u && has_v && isfinite(g_disp.u_mean[i, j]) && isfinite(g_disp.v_mean[i, j])
                    u_cm = g_disp.u_mean[i, j] * 100.0
                    v_cm = g_disp.v_mean[i, j] * 100.0
                    spd = hypot(u_cm, v_cm)
                    # Missing diffusivity is `null`, not an invented 10 m²/s.
                    diff_val = has_diff && isfinite(g_disp.diffusivity[i, j]) ?
                               g_disp.diffusivity[i, j] : NaN
                    if spd > 0.1
                        push!(quiver_entries, "{\"lon\":$(_json_num(lon_val)),\"lat\":$(_json_num(lat_val))," *
                                              "\"u\":$(_json_num(u_cm; digits = 2)),\"v\":$(_json_num(v_cm; digits = 2))," *
                                              "\"speed\":$(_json_num(spd; digits = 2)),\"diff\":$(_json_num(diff_val; digits = 1))}")
                    end
                end

                if has_t && isfinite(g_disp.mean_exposure_temperature[i, j])
                    # Missing degree-days is `null`, not an invented 40 °C·d.
                    dd_val = has_dd && isfinite(g_disp.mean_degree_days[i, j]) ?
                             g_disp.mean_degree_days[i, j] : NaN
                    push!(therm_entries, "{\"lon\":$(_json_num(lon_val)),\"lat\":$(_json_num(lat_val))," *
                                         "\"temp\":$(_json_num(g_disp.mean_exposure_temperature[i, j]; digits = 2))," *
                                         "\"dd\":$(_json_num(dd_val; digits = 1))}")
                end
            end
        end

        run_key_js = _js_string(run_key)
        run_json = """
        "$(run_key_js)": {
            "name": "$(run_key_js)",
            "times": [$(join(t_days, ","))],
            "particles": $(particles_json),
            "settlement_density": [$(join(dens_entries, ","))],
            "velocity_quivers": [$(join(quiver_entries, ","))],
            "thermal_field": [$(join(therm_entries, ","))]
        }
        """
        push!(run_json_blocks, run_json)
    end

    # Round the scales outward so the legend shows readable bounds.
    depth_scale = max(50.0, ceil(depth_scale / 50.0) * 50.0)
    temp_scale = max(1.0, ceil(temp_scale))
    dd_scale = max(30.0, ceil(dd_scale / 30.0) * 30.0)

    runs_master_json = "{\n" * join(run_json_blocks, ",\n") * "\n}"
    default_run_key = first(keys(runs_dict))
    sidecar_path = replace(String(output_path), r"\.html?$"i => "") * ".data.zz"
    sidecar_name = basename(sidecar_path)
    sidecar_name_js = replace(sidecar_name, "\\" => "\\\\", "\"" => "\\\"")
    raw_bytes = Vector{UInt8}(codeunits(runs_master_json))
    compressed_bytes = Zarr.zcompress(raw_bytes, Zarr.ZlibCompressor(7))
    write(sidecar_path, compressed_bytes)

    html_content = """<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>$(_html_escape(title))</title>
    <link rel="stylesheet" href="https://unpkg.com/leaflet@1.9.4/dist/leaflet.css" integrity="sha256-p4NxAoJBhIIN+hmNHrzRCf9tD/miZyoHS5obTRR9BMY=" crossorigin=""/>
    <link rel="preconnect" href="https://fonts.googleapis.com">
    <link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
    <link href="https://fonts.googleapis.com/css2?family=Inter:wght@300;400;500;600;700&family=JetBrains+Mono:wght@400;500;600&display=swap" rel="stylesheet">
    <style>
        :root {
            --bg-dark: #0b0f19;
            --panel-bg: rgba(15, 23, 42, 0.90);
            --panel-border: rgba(255, 255, 255, 0.12);
            --accent-blue: #38bdf8;
            --accent-cyan: #06b6d4;
            --accent-green: #10b981;
            --accent-orange: #f97316;
            --accent-red: #ef4444;
            --accent-purple: #a855f7;
            --accent-amber: #f59e0b;
            --text-main: #f1f5f9;
            --text-muted: #94a3b8;
            --font-sans: 'Inter', system-ui, -apple-system, sans-serif;
            --font-mono: 'JetBrains Mono', monospace;
        }

        * { box-sizing: border-box; margin: 0; padding: 0; }

        body {
            font-family: var(--font-sans);
            background: var(--bg-dark);
            color: var(--text-main);
            height: 100vh;
            display: flex;
            flex-direction: column;
            overflow: hidden;
        }

        header {
            background: rgba(11, 15, 25, 0.96);
            backdrop-filter: blur(12px);
            border-bottom: 1px solid var(--panel-border);
            padding: 10px 20px;
            display: flex;
            justify-content: space-between;
            align-items: center;
            z-index: 1000;
        }

        .header-title h1 {
            font-size: 1.1rem;
            font-weight: 700;
            color: #fff;
            letter-spacing: -0.02em;
        }

        .header-title h1 span {
            background: linear-gradient(135deg, var(--accent-blue), #818cf8);
            -webkit-background-clip: text;
            -webkit-text-fill-color: transparent;
        }

        .header-subtitle {
            font-size: 0.76rem;
            color: var(--text-muted);
            margin-top: 2px;
        }

        .header-controls {
            display: flex;
            align-items: center;
            gap: 16px;
        }

        .run-selector-box {
            display: flex;
            align-items: center;
            gap: 8px;
            background: rgba(255, 255, 255, 0.06);
            padding: 4px 10px;
            border-radius: 8px;
            border: 1px solid var(--panel-border);
        }

        .run-selector-box label {
            font-size: 0.72rem;
            text-transform: uppercase;
            font-weight: 600;
            color: var(--accent-blue);
        }

        .run-selector-box select {
            background: #0f172a;
            color: #fff;
            border: 1px solid rgba(255,255,255,0.2);
            border-radius: 6px;
            padding: 4px 8px;
            font-size: 0.82rem;
            font-weight: 500;
            cursor: pointer;
            outline: none;
        }

        .metric-chips {
            display: flex;
            gap: 10px;
            align-items: center;
        }

        .chip {
            background: var(--panel-bg);
            border: 1px solid var(--panel-border);
            border-radius: 8px;
            padding: 4px 10px;
            display: flex;
            flex-direction: column;
            align-items: flex-end;
        }

        .chip-label {
            font-size: 0.62rem;
            text-transform: uppercase;
            letter-spacing: 0.05em;
            color: var(--text-muted);
        }

        .chip-value {
            font-size: 0.88rem;
            font-weight: 600;
            font-family: var(--font-mono);
            color: var(--accent-blue);
        }

        .chip-value.success { color: var(--accent-green); }
        .chip-value.warning { color: var(--accent-orange); }

        #workspace {
            position: relative;
            flex: 1;
            display: flex;
            flex-direction: row;
            width: 100%;
            height: calc(100vh - 60px);
            overflow: hidden;
        }

        #left-sidebar {
            width: 310px;
            flex-shrink: 0;
            height: 100%;
            overflow-y: auto;
            padding: 12px;
            display: flex;
            flex-direction: column;
            gap: 12px;
            background: rgba(11, 15, 25, 0.96);
            border-right: 1px solid var(--panel-border);
            z-index: 1000;
        }

        #left-sidebar::-webkit-scrollbar { width: 5px; }
        #left-sidebar::-webkit-scrollbar-thumb { background: rgba(255,255,255,0.2); border-radius: 3px; }

        #map-container {
            position: relative;
            flex: 1;
            min-width: 0;
            height: 100%;
        }

        #map {
            width: 100%;
            height: 100%;
            background: #080d1a;
        }

        #map-topright-dock {
            position: absolute;
            top: 14px;
            right: 14px;
            width: 235px;
            z-index: 1000;
            display: flex;
            flex-direction: column;
            gap: 10px;
        }

        .legend-swatches {
            display: grid;
            grid-template-columns: 1fr 1fr;
            gap: 4px 8px;
            margin-top: 4px;
            font-size: 0.70rem;
            color: var(--text-main);
        }

        .legend-swatch-item {
            display: flex;
            align-items: center;
            gap: 5px;
        }

        .legend-swatch-dot {
            width: 9px;
            height: 9px;
            border-radius: 50%;
            flex-shrink: 0;
        }

        .floating-panel {
            position: relative;
            width: 100%;
            background: var(--panel-bg);
            backdrop-filter: blur(16px);
            border: 1px solid var(--panel-border);
            border-radius: 10px;
            box-shadow: 0 4px 16px rgba(0, 0, 0, 0.35);
            padding: 12px;
            transition: all 0.2s ease;
        }

        #layer-manager-dock {
            width: 100%;
        }

        .layer-group-title {
            font-size: 0.72rem;
            text-transform: uppercase;
            color: var(--accent-blue);
            margin: 10px 0 6px 0;
            letter-spacing: 0.06em;
            font-weight: 700;
            border-bottom: 1px solid rgba(255,255,255,0.08);
            padding-bottom: 3px;
        }

        .layer-group-title:first-child { margin-top: 0; }

        .layer-toggle-group {
            display: flex;
            flex-direction: column;
            gap: 6px;
        }

        .layer-item {
            display: flex;
            align-items: center;
            justify-content: space-between;
            font-size: 0.78rem;
            color: var(--text-main);
            padding: 3px 0;
        }

        .layer-item label {
            display: flex;
            align-items: center;
            gap: 6px;
            cursor: pointer;
            user-select: none;
        }

        .layer-item input[type="checkbox"] {
            accent-color: var(--accent-blue);
            cursor: pointer;
        }

        #controls-dock {
            display: flex;
            flex-direction: column;
            gap: 10px;
        }

        .control-section h4 {
            font-size: 0.70rem;
            text-transform: uppercase;
            letter-spacing: 0.06em;
            color: var(--accent-blue);
            margin-bottom: 5px;
        }

        .control-select {
            width: 100%;
            background: rgba(0, 0, 0, 0.4);
            border: 1px solid var(--panel-border);
            color: #fff;
            padding: 5px 8px;
            border-radius: 6px;
            font-size: 0.78rem;
            outline: none;
        }

        .slider-control-row {
            display: flex;
            align-items: center;
            justify-content: space-between;
            gap: 8px;
            font-size: 0.74rem;
            color: var(--text-muted);
        }

        #playback-dock {
            display: flex;
            flex-direction: column;
            gap: 8px;
        }

        .playback-controls {
            display: flex;
            flex-wrap: wrap;
            align-items: center;
            justify-content: space-between;
            gap: 8px;
        }

        .btn-group { display: flex; flex-wrap: wrap; gap: 5px; }

        .control-btn {
            background: rgba(255, 255, 255, 0.08);
            border: 1px solid var(--panel-border);
            color: #fff;
            padding: 5px 9px;
            border-radius: 6px;
            font-size: 0.76rem;
            font-weight: 500;
            cursor: pointer;
            display: inline-flex;
            align-items: center;
            gap: 4px;
            transition: background 0.15s ease;
        }

        .control-btn:hover { background: rgba(255, 255, 255, 0.18); }
        .control-btn.active {
            background: var(--accent-blue);
            color: #000;
            font-weight: 600;
            border-color: var(--accent-blue);
        }

        .time-display {
            font-family: var(--font-mono);
            font-size: 0.76rem;
            color: #fff;
            background: rgba(0, 0, 0, 0.35);
            padding: 4px 8px;
            border-radius: 6px;
            border: 1px solid var(--panel-border);
            width: 100%;
            text-align: center;
        }

        .slider-row { display: flex; align-items: center; gap: 8px; }

        input[type="range"] {
            flex: 1;
            accent-color: var(--accent-blue);
            height: 6px;
            border-radius: 3px;
            background: rgba(255, 255, 255, 0.2);
            cursor: pointer;
        }

        #hud-dock {
            font-size: 0.78rem;
        }

        .hud-grid {
            display: grid;
            grid-template-columns: 1fr 1fr;
            gap: 6px 10px;
            margin-top: 6px;
        }

        .hud-item { display: flex; flex-direction: column; }
        .hud-label { font-size: 0.62rem; color: var(--text-muted); text-transform: uppercase; }
        .hud-val { font-family: var(--font-mono); font-weight: 600; color: #fff; }

        #legend-dock {
            padding: 10px 12px;
            font-size: 0.74rem;
        }

        .legend-header {
            display: flex;
            justify-content: space-between;
            align-items: center;
            font-weight: 600;
            color: var(--accent-blue);
            margin-bottom: 6px;
            text-transform: uppercase;
            font-size: 0.68rem;
            letter-spacing: 0.05em;
        }

        .legend-bar {
            height: 12px;
            border-radius: 4px;
            width: 100%;
            margin-bottom: 4px;
            border: 1px solid rgba(255,255,255,0.2);
        }

        .legend-labels {
            display: flex;
            justify-content: space-between;
            font-family: var(--font-mono);
            font-size: 0.68rem;
            color: var(--text-muted);
        }

        .leaflet-tooltip {
            background: rgba(15, 23, 42, 0.94) !important;
            color: #fff !important;
            border: 1px solid rgba(255,255,255,0.25) !important;
            border-radius: 6px !important;
            font-family: var(--font-sans) !important;
            font-size: 0.76rem !important;
            box-shadow: 0 4px 16px rgba(0,0,0,0.5) !important;
            padding: 6px 10px !important;
            line-height: 1.35 !important;
        }

        #data-loader-overlay {
            position: fixed;
            inset: 0;
            z-index: 2000;
            display: flex;
            align-items: center;
            justify-content: center;
            background: rgba(11, 15, 25, 0.86);
            backdrop-filter: blur(6px);
        }

        #data-loader-overlay.hidden { display: none; }

        .loader-card {
            background: var(--panel-bg);
            border: 1px solid var(--panel-border);
            border-radius: 10px;
            padding: 20px 24px;
            max-width: 440px;
            width: 90%;
            box-shadow: 0 12px 32px rgba(0, 0, 0, 0.6);
            text-align: center;
        }

        .loader-title {
            font-size: 0.95rem;
            font-weight: 600;
            color: var(--accent-blue);
            margin-bottom: 8px;
        }

        .loader-status {
            font-size: 0.82rem;
            color: var(--text-muted);
            line-height: 1.45;
            margin-bottom: 12px;
        }

        .loader-btn {
            display: inline-block;
            padding: 8px 14px;
            border-radius: 6px;
            border: 1px solid var(--accent-blue);
            background: rgba(56, 189, 248, 0.14);
            color: var(--text-main);
            font-family: var(--font-sans);
            font-size: 0.82rem;
            font-weight: 500;
            cursor: pointer;
        }

        #left-sidebar.collapsed {
            display: none;
        }

        #sidebar-toggle-btn {
            position: absolute;
            top: 82px;
            left: 10px;
            z-index: 1000;
            background: var(--panel-bg);
            border: 1px solid var(--panel-border);
            color: var(--text-main);
            border-radius: 6px;
            padding: 4px 8px;
            font-size: 0.78rem;
            font-weight: 600;
            cursor: pointer;
            box-shadow: 0 2px 8px rgba(0, 0, 0, 0.4);
        }

        #sidebar-toggle-btn:hover { background: rgba(56, 189, 248, 0.25); }

        .stage-strip {
            display: flex;
            flex-wrap: wrap;
            gap: 4px 6px;
            margin-top: 6px;
            padding-top: 6px;
            border-top: 1px solid rgba(255, 255, 255, 0.08);
            font-family: var(--font-mono);
            font-size: 0.66rem;
            color: var(--text-muted);
        }

        .stage-pill {
            display: inline-flex;
            align-items: center;
            gap: 4px;
            background: rgba(0, 0, 0, 0.3);
            padding: 2px 5px;
            border-radius: 4px;
            color: #fff;
        }

        #hud-sparkline-wrap {
            display: none;
            margin-top: 8px;
            padding-top: 6px;
            border-top: 1px solid rgba(255, 255, 255, 0.08);
        }

        #hud-sparkline {
            width: 100%;
            height: 74px;
            display: block;
            background: rgba(0, 0, 0, 0.35);
            border-radius: 6px;
            border: 1px solid var(--panel-border);
        }

        .sparkline-legend {
            display: flex;
            justify-content: space-between;
            font-size: 0.64rem;
            color: var(--text-muted);
            margin-top: 3px;
        }

        .inline-action-row {
            display: flex;
            gap: 6px;
            margin-top: 4px;
        }

        .inline-action-row .control-btn {
            flex: 1;
            justify-content: center;
        }

        .loader-btn:hover { background: rgba(56, 189, 248, 0.24); }

        .info-badge {
            display: inline-flex;
            align-items: center;
            justify-content: center;
            width: 14px;
            height: 14px;
            border-radius: 50%;
            font-size: 0.62rem;
            font-weight: 700;
            font-style: normal;
            color: var(--accent-blue);
            background: rgba(56, 189, 248, 0.14);
            border: 1px solid rgba(56, 189, 248, 0.35);
            margin-left: 5px;
            cursor: help;
            vertical-align: middle;
            text-transform: none;
            letter-spacing: 0;
        }

        [data-tip] { cursor: help; }
        button[data-tip], select[data-tip], input[data-tip], label[data-tip] { cursor: pointer; }
        input[type="number"][data-tip] { cursor: text; }

        #ui-tooltip {
            position: fixed;
            z-index: 3000;
            max-width: 280px;
            padding: 8px 10px;
            border-radius: 8px;
            background: rgba(8, 12, 20, 0.96);
            border: 1px solid rgba(56, 189, 248, 0.45);
            box-shadow: 0 10px 28px rgba(0, 0, 0, 0.65);
            color: #e6edf3;
            font-size: 0.72rem;
            line-height: 1.4;
            pointer-events: none;
            opacity: 0;
            transition: opacity 0.12s ease;
        }

        #ui-tooltip.visible { opacity: 1; }
    </style>
</head>
<body>
    <header>
        <div class="header-title">
            <h1>Larval pelagic movement of snow crab, climatology <span id="header-date" style="font-family:var(--font-mono); color:var(--accent-blue); font-weight:500;">— $(start_date_iso)</span></h1>
        </div>
    </header>

    <div id="workspace">
        <aside id="left-sidebar">
            <div class="floating-panel" id="controls-dock">
                <div class="control-section">
                    <h4>Larval Cohort Filter <span class="info-badge" data-tip="Filter cohort by final simulation outcome. Suitable benthic settlement requires seabed depth 10–500 m and bottom temperature ≤ 7.0 °C. Unsuitable habitat (&lt; 10 m, &gt; 500 m, or T &gt; 7.0 °C) causes settlement mortality; pelagic larvae exceeding 84 d in a single stage incur an over-age mortality penalty.">i</span></h4>
                    <select id="outcome-filter-select" class="control-select" data-tip="Filter visible trajectories by final fate: Settled Successfully (suitable habitat), Remaining Pelagic (still drifting at end), Mortality (Dead from unsuitable settlement habitat or over-age pelagic arrest), or Moved Off Domain (exited lateral boundary buffer).">
                        <option value="all">All Particles</option>
                        <option value="settled">Settled Successfully</option>
                        <option value="pelagic">Remaining Pelagic</option>
                        <option value="dead">Mortality (Dead)</option>
                        <option value="off_domain">Moved Off Domain</option>
                    </select>
                </div>

                <div class="control-section">
                    <h4>Release Habitat Filter <span class="info-badge" data-tip="Filter trajectories by benthic Habitat Suitability Index (HSI) at their initial release site (depth 10–500 m, bottom T ≤ 7.0 °C, optimal CIL 0.5–3.5 °C).">i</span></h4>
                    <select id="habitat-filter-select" class="control-select" data-tip="Restrict displayed and click-selected trajectories to larvae released from viable (HSI > 0) or optimal (HSI ≥ 0.5) benthic snow crab habitat.">
                        <option value="all">All Releases (Full Domain)</option>
                        <option value="viable">Viable Habitat Only (HSI &gt; 0)</option>
                        <option value="optimal">Optimal Habitat (HSI ≥ 0.5)</option>
                    </select>
                </div>

                <div class="control-section">
                    <h4>Current Stage Filter <span class="info-badge" data-tip="Show only larvae in the selected life stage at the active playback timestep. Ecdysis follows TethysBio's Poisson-CDF daily hazard (270 degree-days per stage above −1.5 °C, h0 = 0.35 day⁻¹).">i</span></h4>
                    <select id="stage-filter-select" class="control-select" data-tip="Restrict map display to larvae currently in the chosen developmental stage at the active timestep.">
                        <option value="all">All Stages</option>
                        <option value="egg">Egg (Unhatched)</option>
                        <option value="zoea1">Zoea I</option>
                        <option value="zoea2">Zoea II</option>
                        <option value="megalopa">Megalopa</option>
                        <option value="instar1_settled">Settled (Instar I)</option>
                        <option value="dead">Dead</option>
                        <option value="off_domain">Moved Off Domain</option>
                    </select>
                </div>

                <div class="control-section">
                    <h4>Focus Particle <span class="info-badge" data-tip="Isolate a single larva from the dropdown to inspect its full trajectory, live telemetry, and depth/temperature sparkline. Press Esc to return to Overview.">i</span></h4>
                    <select id="particle-select" class="control-select" data-tip="Select an individual larva by ID to center on it and display its depth and temperature time-series sparkline.">
                        <option value="-1">Overview (All Larvae)</option>
                    </select>
                </div>

                <div class="control-section">
                    <h4>Click-Map Selection <span class="info-badge" data-tip="Single-click anywhere on the map to isolate trajectories by their release site (forward) or final ending site (backward). Use 'Endings in Area' to track all larvae whose trajectories terminate inside a clicked radius.">i</span></h4>
                    <select id="click-mode-select" class="control-select" style="margin-bottom:6px;" data-tip="Choose how a map click selects larvae: nearest n releases, all releases within radius R (km), or all trajectories ending within radius R (km).">
                        <option value="start_n">Nearest Releases (Count n)</option>
                        <option value="end_r">Endings in Area (Radius km)</option>
                        <option value="start_r">Releases in Area (Radius km)</option>
                    </select>
                    <div class="slider-control-row">
                        <span id="click-param-label">Count (n)</span>
                        <input type="number" id="nearest-n-input" class="control-select" style="width:68px; text-align:center;" min="1" max="500" value="5" data-tip="Number of nearest releases (1–50) in Count mode, or selection circle radius in km (5–500) in Area mode.">
                        <button class="control-btn" id="clear-cluster-btn" data-tip="Clear the active click-map selection and restore all tracks (shortcut: Esc).">Clear</button>
                    </div>
                    <div id="click-mode-hint" style="font-size:0.68rem; color:var(--text-muted); margin-top:4px; line-height:1.3;">
                        Click the map to isolate the <i>n</i> nearest released crabs and inspect track divergence.
                    </div>
                </div>

                <div class="control-section">
                    <h4>Trail Length <span class="info-badge" data-tip="Controls how much recent history is drawn by the Progressive Trails layer behind each moving larval head.">i</span></h4>
                    <select id="trail-window-select" class="control-select" data-tip="Full Trajectory draws from release to current time; 3–30 Days draws a moving trailing wake.">
                        <option value="0">Full Trajectory</option>
                        <option value="3">Last 3 Days</option>
                        <option value="7">Last 7 Days</option>
                        <option value="14">Last 14 Days</option>
                        <option value="30">Last 30 Days</option>
                    </select>
                </div>

                <div class="control-section">
                    <h4>Track Opacity <span class="info-badge" data-tip="Adjusts transparency of background Full Trajectories (10%–100%). Lower alpha reduces visual clutter when overlapping many tracks.">i</span></h4>
                    <div class="slider-control-row">
                        <span>Alpha</span>
                        <input type="range" id="track-opacity-slider" min="10" max="100" value="55" data-tip="Drag to adjust background trajectory opacity (10%–100%).">
                        <span id="track-opacity-val" style="font-family:var(--font-mono)">55%</span>
                    </div>
                </div>

                <div class="inline-action-row">
                    <button class="control-btn" id="fit-view-btn" data-tip="Zoom and pan the map to fit the full spatial extent of all trajectories.">⌖ Reset View</button>
                </div>
            </div>

            <div class="floating-panel" id="playback-dock">
                <div class="playback-controls">
                    <div class="btn-group">
                        <button class="control-btn" id="play-btn" data-tip="Play or pause trajectory animation (shortcut: Space).">▶ Play</button>
                        <button class="control-btn" id="step-back-btn" data-tip="Step backward one output frame (shortcut: Left Arrow).">◀</button>
                        <button class="control-btn" id="step-fwd-btn" data-tip="Step forward one output frame (shortcut: Right Arrow).">▶</button>
                        <button class="control-btn" id="reset-btn" data-tip="Reset playback to Day 0 (initial spawning release).">⏮</button>
                    </div>
                    <div class="btn-group">
                        <button class="control-btn speed-btn active" data-speed="1" data-tip="Advance 1 output step per animation tick.">1x</button>
                        <button class="control-btn speed-btn" data-speed="2" data-tip="Advance 2 output steps per animation tick.">2x</button>
                        <button class="control-btn speed-btn" data-speed="4" data-tip="Advance 4 output steps per animation tick.">4x</button>
                        <button class="control-btn speed-btn" data-speed="8" data-tip="Advance 8 output steps per animation tick.">8x</button>
                        <button class="control-btn speed-btn" data-speed="16" data-tip="Advance 16 output steps per animation tick.">16x</button>
                    </div>
                    <div class="time-display" id="time-readout" data-tip="Elapsed simulation time in days since spawning release (6-hour output cadence).">Day 0.00 / 0.00 d</div>
                </div>
                <div class="slider-row">
                    <input type="range" id="time-slider" min="0" max="0" value="0" step="1" data-tip="Scrub through simulation time (release to end of tracking).">
                </div>
            </div>

            <div class="floating-panel" id="layer-manager-dock">
                <div class="layer-group-title">Tracking Controls <span class="info-badge" data-tip="Toggle map layers. Larvae are released 0.5–3 m above the seabed on the continental shelf (50–300 m depth), ascend to 10 m, and perform stage-dependent Diel Vertical Migration (DVM) while advected by 3D ocean currents.">i</span></div>
                <div class="layer-toggle-group">
                    <div class="layer-item">
                        <label data-tip="Complete release-to-end drift paths for all visible larvae, colored by the active Particle Palette."><input type="checkbox" id="layer-fulltracks"> Full Trajectories</label>
                    </div>
                    <div class="layer-item">
                        <label data-tip="Animated trajectory segments up to the current playback time (clipped by the Trail Length setting)."><input type="checkbox" id="layer-progtrails" checked> Progressive Trails</label>
                    </div>
                    <div class="layer-item">
                        <label data-tip="Current position of each visible larva at the active timestep. Hover any head for its ID and stage."><input type="checkbox" id="layer-heads"> Active Larval Heads</label>
                    </div>
                    <div class="layer-item">
                        <label data-tip="Initial spawning release sites on the continental shelf (50–300 m seabed depth; green triangles). Click a marker for coordinates."><input type="checkbox" id="layer-release"> Spawning Releases</label>
                    </div>
                    <div class="layer-item">
                        <label data-tip="Locations where competent megalopae successfully settled in suitable benthic habitat (10–500 m seabed depth, bottom T ≤ 7.0 °C; amber stars)."><input type="checkbox" id="layer-settle"> Settlement Sites</label>
                    </div>
                </div>
            </div>

            <div class="floating-panel" id="hud-dock">
                <div style="display:flex; justify-content:space-between; align-items:center; gap:6px;">
                    <b style="color:var(--accent-blue);" id="telemetry-hud">Telemetry HUD <span class="info-badge" data-tip="Displays live state for a focused larva, cursor coordinates in Overview mode, or real-time radial divergence metrics when a click-map cluster is active.">i</span></b>
                    <div style="display:flex; align-items:center; gap:6px;">
                        <span id="hud-id" style="font-family:var(--font-mono); color:#fff;">Overview</span>
                        <button class="control-btn" id="export-csv-btn" style="display:none; padding:2px 6px; font-size:0.68rem;" data-tip="Download the focused larva's full time series (time, lon, lat, depth, temp, degree-days, survival, stage) as CSV.">⬇ CSV</button>
                    </div>
                </div>
                <div class="hud-grid">
                    <div class="hud-item" data-tip="Current developmental stage: Zoea I, Zoea II, Megalopa, Settled (Instar I), or Dead."><span class="hud-label">Stage</span><span class="hud-val" id="hud-stage">-</span></div>
                    <div class="hud-item" data-tip="Vertical depth below sea surface (m). Larvae perform stage-dependent Diel Vertical Migration (shallower at night, deeper by day)."><span class="hud-label">Depth</span><span class="hud-val" id="hud-depth">-</span></div>
                    <div class="hud-item" data-tip="Ambient 3D ocean temperature (°C) interpolated at the larva's position and depth."><span class="hud-label">Temp (T)</span><span class="hud-val" id="hud-temp">-</span></div>
                    <div class="hud-item" data-tip="Per-stage cumulative degree-days (°C·d above −1.5 °C; ~270 DD required per molt, reset at ecdysis). In Cluster mode, shows max initial release distance from the clicked point."><span class="hud-label">Degree-Days</span><span class="hud-val" id="hud-dd">-</span></div>
                    <div class="hud-item" data-tip="Cumulative survival probability (pelagic baseline mortality is disabled; declines via over-age penalty past 84 d/stage or unsuitable settlement). In Cluster mode, shows mean radial spread from centroid (km)."><span class="hud-label">Survival</span><span class="hud-val" id="hud-surv">-</span></div>
                    <div class="hud-item" data-tip="Geographic coordinates (°N, °E) at the active timestep. In Cluster mode, shows maximum radial spread from centroid (km)."><span class="hud-label">Position</span><span class="hud-val" id="hud-pos">-</span></div>
                </div>
                <div class="stage-strip" id="stage-counts-strip">
                    <span class="stage-pill" data-tip="Zoea I count at active timestep (first pelagic stage; requires ≥ 36 d and ~270 DD to molt; DVM 10–50 m)."><span class="legend-swatch-dot" style="background:#38bdf8;"></span>Z1: <span id="cnt-z1">0</span></span>
                    <span class="stage-pill" data-tip="Zoea II count at active timestep (second pelagic stage; requires ≥ 36 d and ~270 DD to molt; DVM 8–55 m)."><span class="legend-swatch-dot" style="background:#06b6d4;"></span>Z2: <span id="cnt-z2">0</span></span>
                    <span class="stage-pill" data-tip="Megalopa count at active timestep (settlement-competent stage; requires ≥ 42 d and ~270 DD; DVM 60–120 m before descending to seabed)."><span class="legend-swatch-dot" style="background:#f97316;"></span>Meg: <span id="cnt-meg">0</span></span>
                    <span class="stage-pill" data-tip="Settled (Instar I) count: megalopae that reached suitable benthic habitat (10–500 m depth, bottom T ≤ 7.0 °C)."><span class="legend-swatch-dot" style="background:#10b981;"></span>Set: <span id="cnt-set">0</span></span>
                    <span class="stage-pill" data-tip="Dead count: mortality from settling in unsuitable habitat (depth &lt; 10 m or &gt; 500 m, or bottom T &gt; 7.0 °C) or pelagic over-age arrest (&gt; 84 d in a single stage)."><span class="legend-swatch-dot" style="background:#ef4444;"></span>Dead: <span id="cnt-dead">0</span></span>
                    <span class="stage-pill" data-tip="Moved off domain: stopped tracking after entering the 25 km open-ocean lateral boundary buffer."><span class="legend-swatch-dot" style="background:#94a3b8;"></span>Off: <span id="cnt-off">0</span></span>
                </div>
                <div id="hud-sparkline-wrap" data-tip="Focused larva depth (blue, m) and ambient temperature (orange, °C) over time; vertical dashed line marks current playback timestep.">
                    <canvas id="hud-sparkline" width="260" height="74"></canvas>
                    <div class="sparkline-legend">
                        <span style="color:#38bdf8;">— Depth (m)</span>
                        <span style="color:#f97316;">— Temp (°C)</span>
                    </div>
                </div>
            </div>

        </aside>

        <div id="map-container">
            <div id="map"></div>
            <button id="sidebar-toggle-btn" data-tip="Collapse or expand the left control sidebar.">«</button>
            <div class="floating-panel" id="map-topright-dock">
                <div class="control-section">
                    <h4>Particle Palette <span class="info-badge" data-tip="Select which state variable colors larval heads and trajectories: discrete developmental stage or continuous depth, temperature, or degree-days.">i</span></h4>
                    <select id="color-mode-select" class="control-select" data-tip="Color larval heads and tracks by Stage, Drift Depth (0–200 m), Ambient Temperature (0–12 °C), or Degree-Days (0–270 DD).">
                        <option value="stage">Larval Stage (Molting)</option>
                        <option value="depth">Drift Depth (m)</option>
                        <option value="temp">Ambient Temperature (°C)</option>
                        <option value="dd">Cumulative Degree-Days</option>
                    </select>
                </div>

                <div id="legend-dock">
                    <div class="legend-header">
                        <span id="legend-title">Larval Stage</span>
                        <span id="legend-unit" style="font-family:var(--font-mono)"></span>
                    </div>
                    <div id="legend-gradient-wrap" style="display:none;">
                        <div class="legend-bar" id="legend-bar" style="background: linear-gradient(to right, #1e3a8a, #06b6d4, #f59e0b, #ef4444);"></div>
                        <div class="legend-labels">
                            <span id="legend-min">0.0</span>
                            <span id="legend-mid">50.0</span>
                            <span id="legend-max">100.0</span>
                        </div>
                    </div>
                    <div class="legend-swatches" id="legend-swatches">
                        <div class="legend-swatch-item" data-tip="Egg (unhatched): stationary on the seabed until temperature-dependent brooding finishes (TethysBio brood rule)."><span class="legend-swatch-dot" style="background:#a855f7;"></span>Egg</div>
                        <div class="legend-swatch-item" data-tip="Zoea I: first pelagic stage (~270 DD above −1.5 °C; Poisson-CDF transition hazard; DVM 10–50 m)."><span class="legend-swatch-dot" style="background:#38bdf8;"></span>Zoea I</div>
                        <div class="legend-swatch-item" data-tip="Zoea II: second pelagic stage (≥ 36 d, ~270 DD above −1.5 °C; DVM 8–55 m)."><span class="legend-swatch-dot" style="background:#06b6d4;"></span>Zoea II</div>
                        <div class="legend-swatch-item" data-tip="Megalopa: pre-settlement stage (≥ 42 d, ~270 DD; DVM 60–120 m before testing seabed habitat)."><span class="legend-swatch-dot" style="background:#f97316;"></span>Megalopa</div>
                        <div class="legend-swatch-item" data-tip="Settled (Instar I): successfully recruited to suitable benthic habitat (10–500 m depth, bottom T ≤ 7.0 °C)."><span class="legend-swatch-dot" style="background:#10b981;"></span>Settled</div>
                        <div class="legend-swatch-item" data-tip="Dead: failed settlement in unsuitable habitat (depth &lt; 10 m or &gt; 500 m, or bottom T &gt; 7.0 °C) or pelagic over-age arrest (&gt; 84 d in a stage)."><span class="legend-swatch-dot" style="background:#ef4444;"></span>Dead</div>
                        <div class="legend-swatch-item" data-tip="Moved off domain: tracking stopped upon entering the 25 km lateral domain boundary buffer."><span class="legend-swatch-dot" style="background:#94a3b8;"></span>Off Domain</div>
                    </div>
                </div>
            </div>
        </div>
    </div>

    <div id="ui-tooltip" role="tooltip"></div>

    <div id="data-loader-overlay">
        <div class="loader-card">
            <div class="loader-title">Loading Trajectory Payload</div>
            <div class="loader-status" id="loader-status">Fetching $(sidecar_name)...</div>
            <div id="loader-picker" style="display:none;">
                <input type="file" id="sidecar-file-input" accept=".zz,.bin,.gz" style="display:none;" />
                <label for="sidecar-file-input" class="loader-btn">Select $(sidecar_name)</label>
            </div>
        </div>
    </div>

    <script src="https://unpkg.com/leaflet@1.9.4/dist/leaflet.js" integrity="sha256-20nQCchB9co0qIjJZRGuk2/Z9VM+kNiyxNV1lvTlZBo=" crossorigin=""></script>
    <script>
        const SIDECAR_FILE = "$(sidecar_name_js)";
        const START_DATE_UTC = Date.parse("$(start_date_iso)T00:00:00Z");
        let RUNS = {};

        function formatNominalDate(dayOffset) {
            if (!Number.isFinite(START_DATE_UTC)) return "";
            const d = new Date(START_DATE_UTC + dayOffset * 86400000);
            const yyyy = d.getUTCFullYear();
            const mm = String(d.getUTCMonth() + 1).padStart(2, '0');
            const dd = String(d.getUTCDate()).padStart(2, '0');
            return `\${yyyy}-\${mm}-\${dd}`;
        }
        let activeRunKey = "$(_js_string(default_run_key))";
        let currentRun = null;

        const STAGE_COLORS = {
            "egg": "#a855f7",
            "zoea1": "#38bdf8", "zoea2": "#06b6d4", "zoea3": "#0d9488", "zoea4": "#eab308",
            "megalopa": "#f97316", "instar1_settled": "#10b981", "dead": "#ef4444", "off_domain": "#94a3b8"
        };

        const map = L.map('map', { center: [44.2, -62.5], zoom: 7, preferCanvas: true });
        const esriOcean = L.tileLayer('https://server.arcgisonline.com/ArcGIS/rest/services/Ocean/World_Ocean_Base/MapServer/tile/{z}/{y}/{x}', { maxZoom: 13 }).addTo(map);
        const cartoDark = L.tileLayer('https://{s}.basemaps.cartocdn.com/dark_all/{z}/{x}/{y}{r}.png', { maxZoom: 19 });

        L.control.layers({ "ESRI Ocean": esriOcean, "CartoDB Dark": cartoDark }, null, { position: 'bottomleft' }).addTo(map);
        L.control.scale({ metric: true, imperial: false, position: 'bottomright' }).addTo(map);

        // Tracking Layers (only Progressive Trails enabled by default)
        const fullTracksLayer = L.layerGroup();
        const progressTracksLayer = L.layerGroup().addTo(map);
        const activeHeadsLayer = L.layerGroup();
        const releaseMarkersLayer = L.layerGroup();
        const settlementMarkersLayer = L.layerGroup();
        const clickPinLayer = L.layerGroup().addTo(map);

        const releaseTriangleIcon = L.divIcon({
            className: '',
            html: '<svg width="8" height="8" viewBox="0 0 10 10" style="display:block;"><polygon points="5,1 9,9 1,9" fill="#10b981"/></svg>',
            iconSize: [8, 8],
            iconAnchor: [4, 4]
        });

        const settlementStarIcon = L.divIcon({
            className: '',
            html: '<svg width="13" height="13" viewBox="0 0 24 24" style="display:block;"><polygon points="12,2 15,9 22,9.5 16.5,14 18.2,21 12,17.3 5.8,21 7.5,14 2,9.5 9,9" fill="#f59e0b"/></svg>',
            iconSize: [13, 13],
            iconAnchor: [6.5, 6.5]
        });

        let currentStep = 0, isPlaying = false, playSpeed = 1, animTimer = null, showTrails = true;
        let colorMode = "stage", outcomeFilter = "all", habitatFilter = "all", stageFilter = "all", focusParticleId = -1;
        let trailWindowDays = 0, trackOpacity = 0.55;
        let nearestCount = 5, clickRadiusKm = 50, clickSelectMode = "start_n";
        let nearestParticleIds = null, lastClickLatLng = null, lastClusterMaxDistKm = 0;
        let headMarkers = [], fullTrackPolylines = [], progressTrackPolylines = [];
        let releaseMarkers = [], settlementMarkers = [];
        let cachedTrackBounds = null;

        function isHabitatIncluded(p) {
            if (habitatFilter === "all") return true;
            // A missing HSI is unknown habitat, not optimal habitat.
            const h = (p.release_hsi !== undefined && p.release_hsi !== null) ? p.release_hsi : 0.0;
            if (habitatFilter === "viable") return h > 0.0;
            if (habitatFilter === "optimal") return h >= 0.5;
            return true;
        }

        function isValidLatLng(lat, lon) {
            return lat !== null && lon !== null && Number.isFinite(lat) && Number.isFinite(lon);
        }

        function haversineKm(lat1, lon1, lat2, lon2) {
            const R = 6371.0;
            const toRad = Math.PI / 180.0;
            const dLat = (lat2 - lat1) * toRad;
            const dLon = (lon2 - lon1) * toRad;
            const a = Math.sin(dLat / 2) * Math.sin(dLat / 2) +
                      Math.cos(lat1 * toRad) * Math.cos(lat2 * toRad) *
                      Math.sin(dLon / 2) * Math.sin(dLon / 2);
            return 2.0 * R * Math.atan2(Math.sqrt(a), Math.sqrt(1.0 - a));
        }

        function lerpColorStops(norm, stops) {
            const t = Math.min(1.0, Math.max(0.0, norm));
            const scaled = t * (stops.length - 1);
            const i = Math.min(stops.length - 2, Math.floor(scaled));
            const f = scaled - i;
            const c0 = stops[i], c1 = stops[i + 1];
            const r = Math.round(c0[0] + f * (c1[0] - c0[0]));
            const g = Math.round(c0[1] + f * (c1[1] - c0[1]));
            const b = Math.round(c0[2] + f * (c1[2] - c0[2]));
            return `rgb(\${r},\${g},\${b})`;
        }

        const DEPTH_STOPS = [[56, 189, 248], [30, 58, 138]];
        const TEMP_STOPS  = [[56, 189, 248], [16, 185, 129], [245, 158, 11], [239, 68, 68]];
        const DD_STOPS    = [[56, 189, 248], [168, 85, 247], [249, 115, 22]];

        function getColor(p, step) {
            if (colorMode === "stage") return STAGE_COLORS[p.stages[step]] || "#38bdf8";
            if (colorMode === "depth") {
                const d = p.depths[step];
                return d !== null ? lerpColorStops(Math.abs(d) / $(depth_scale), DEPTH_STOPS) : "#64748b";
            }
            if (colorMode === "temp") {
                const v = p.temps[step];
                return v !== null ? lerpColorStops(v / $(temp_scale), TEMP_STOPS) : "#64748b";
            }
            const dd = p.dds[step];
            return dd !== null ? lerpColorStops(dd / $(dd_scale), DD_STOPS) : "#64748b";
        }

        function updateLegend(title, unit, minV, maxV, gradientCss) {
            document.getElementById('legend-title').textContent = title;
            document.getElementById('legend-unit').textContent = unit;
            document.getElementById('legend-min').textContent = minV;
            document.getElementById('legend-max').textContent = maxV;
            document.getElementById('legend-mid').textContent = ((parseFloat(minV) + parseFloat(maxV)) / 2.0).toFixed(1);
            document.getElementById('legend-bar').style.background = gradientCss;
            document.getElementById('legend-gradient-wrap').style.display = 'block';
            document.getElementById('legend-swatches').style.display = 'none';
        }

        function updatePaletteLegend(mode) {
            if (mode === "stage") {
                document.getElementById('legend-title').textContent = "Larval Stage";
                document.getElementById('legend-unit').textContent = "";
                document.getElementById('legend-gradient-wrap').style.display = 'none';
                document.getElementById('legend-swatches').style.display = 'grid';
            } else if (mode === "depth") {
                updateLegend("Drift Depth", "m", "0.0", "$(depth_scale)", "linear-gradient(to right, #38bdf8, #1e3a8a)");
            } else if (mode === "temp") {
                updateLegend("Ambient Temperature", "°C", "0.0", "$(temp_scale)", "linear-gradient(to right, #38bdf8, #10b981, #f59e0b, #ef4444)");
            } else {
                updateLegend("Degree-Days", "DD", "0.0", "$(dd_scale)", "linear-gradient(to right, #38bdf8, #a855f7, #f97316)");
            }
        }

        function renderActiveRun() {
            [fullTracksLayer, progressTracksLayer, activeHeadsLayer, releaseMarkersLayer,
             settlementMarkersLayer, clickPinLayer].forEach(l => l.clearLayers());

            headMarkers = [];
            fullTrackPolylines = [];
            progressTrackPolylines = [];
            releaseMarkers = [];
            settlementMarkers = [];
            nearestParticleIds = null;
            lastClickLatLng = null;
            lastClusterMaxDistKm = 0;

            const pList = currentRun.particles;
            const nTimes = currentRun.times.length;

            // 1. Trajectories, Heads & Markers
            pList.forEach((p) => {
                const fullLatLngs = [];
                let firstValid = -1;
                let lastValid = -1;
                let prevLat = NaN, prevLon = NaN;
                for (let t = 0; t < nTimes; t++) {
                    if (isValidLatLng(p.lats[t], p.lons[t])) {
                        if (firstValid === -1) firstValid = t;
                        lastValid = t;
                        if (p.lats[t] !== prevLat || p.lons[t] !== prevLon) {
                            fullLatLngs.push([p.lats[t], p.lons[t]]);
                            prevLat = p.lats[t];
                            prevLon = p.lons[t];
                        }
                    }
                }

                p._firstValid = firstValid;
                p._lastValid = lastValid;

                if (firstValid === -1) {
                    fullTrackPolylines.push(null);
                    progressTrackPolylines.push(null);
                    headMarkers.push(null);
                    releaseMarkers.push(null);
                    settlementMarkers.push(null);
                    return;
                }

                // Full Polyline (non-interactive so single map clicks always select nearest releases)
                const fullPoly = L.polyline(fullLatLngs, {
                    color: getColor(p, lastValid),
                    weight: 2.2,
                    opacity: 0.55,
                    interactive: false
                });
                fullTrackPolylines.push(fullPoly);
                fullTracksLayer.addLayer(fullPoly);

                // Progress Polyline (non-interactive so single map clicks always select nearest releases)
                const progPoly = L.polyline(fullLatLngs.slice(0, Math.min(2, fullLatLngs.length)), {
                    color: getColor(p, firstValid),
                    weight: 3.5,
                    opacity: 0.95,
                    interactive: false
                });
                progressTrackPolylines.push(progPoly);
                progressTracksLayer.addLayer(progPoly);

                // Head Marker (fill only, no outline; hover tooltip without intercepting map click)
                const marker = L.circleMarker([p.lats[firstValid], p.lons[firstValid]], {
                    radius: 5.5,
                    stroke: false,
                    weight: 0,
                    fillColor: getColor(p, firstValid),
                    fillOpacity: 1.0
                });
                marker.bindTooltip(`<b>Larva #\${p.id}</b> (\${p.stages[firstValid]})`, { sticky: true });
                headMarkers.push(marker);
                activeHeadsLayer.addLayer(marker);

                // Spawning Release Marker (filled triangle, no outline)
                const relMarker = L.marker([p.lats[firstValid], p.lons[firstValid]], {
                    icon: releaseTriangleIcon,
                    opacity: 0.9
                }).on('click', (e) => L.DomEvent.stopPropagation(e))
                  .bindPopup(`<b>Spawning Release #\${p.id}</b><br>Lon: \${p.lons[firstValid].toFixed(3)}°E<br>Lat: \${p.lats[firstValid].toFixed(3)}°N`);
                releaseMarkers.push(relMarker);
                releaseMarkersLayer.addLayer(relMarker);

                // Settlement Marker (filled star, no outline)
                if (p.status === "settled_successful") {
                    const setMarker = L.marker([p.lats[lastValid], p.lons[lastValid]], {
                        icon: settlementStarIcon,
                        opacity: 0.95
                    }).on('click', (e) => L.DomEvent.stopPropagation(e))
                      .bindPopup(`<b>Benthic Settlement Site #\${p.id}</b><br>Age: \${p.settlement_age_days} d<br>Lon: \${p.lons[lastValid].toFixed(3)}°E<br>Lat: \${p.lats[lastValid].toFixed(3)}°N`);
                    settlementMarkers.push(setMarker);
                    settlementMarkersLayer.addLayer(setMarker);
                } else {
                    settlementMarkers.push(null);
                }
            });

            // 3. Particle Selector Dropdown
            const pSelect = document.getElementById('particle-select');
            pSelect.innerHTML = '<option value="-1">Overview (All Larvae)</option>';
            pList.forEach(p => {
                const opt = document.createElement('option');
                opt.value = p.id;
                opt.textContent = `Larva #\${p.id} (\${p.status})`;
                pSelect.appendChild(opt);
            });

            // 7. Slider Bounds
            const slider = document.getElementById('time-slider');
            slider.max = nTimes - 1;
            slider.value = 0;

            // Auto-fit Bounds (iterative min/max to avoid V8 call-stack limits on large cohorts)
            let minLat = Infinity, maxLat = -Infinity, minLon = Infinity, maxLon = -Infinity;
            for (const p of pList) {
                for (let t = 0; t < p.lats.length; t++) {
                    const la = p.lats[t], lo = p.lons[t];
                    if (la !== null && Number.isFinite(la) && lo !== null && Number.isFinite(lo)) {
                        if (la < minLat) minLat = la;
                        if (la > maxLat) maxLat = la;
                        if (lo < minLon) minLon = lo;
                        if (lo > maxLon) maxLon = lo;
                    }
                }
            }
            if (Number.isFinite(minLat)) {
                cachedTrackBounds = [
                    [minLat - 0.25, minLon - 0.25],
                    [maxLat + 0.25, maxLon + 0.25]
                ];
                map.fitBounds(cachedTrackBounds);
            }

            updatePaletteLegend(colorMode);
            updateFrame(0);
        }

        function fitAllTracks() {
            if (cachedTrackBounds) {
                map.fitBounds(cachedTrackBounds);
            }
        }

        function drawSparkline(p, step) {
            const wrap = document.getElementById('hud-sparkline-wrap');
            const canvas = document.getElementById('hud-sparkline');
            if (!p) {
                wrap.style.display = 'none';
                return;
            }
            wrap.style.display = 'block';
            const ctx = canvas.getContext('2d');
            const W = canvas.width, H = canvas.height;
            ctx.clearRect(0, 0, W, H);
            const n = p.depths.length;
            if (n < 2) return;

            let maxDepth = 50.0, minT = Infinity, maxT = -Infinity;
            for (let i = 0; i < n; i++) {
                if (p.depths[i] !== null && Math.abs(p.depths[i]) > maxDepth) maxDepth = Math.abs(p.depths[i]);
                if (p.temps[i] !== null) {
                    if (p.temps[i] < minT) minT = p.temps[i];
                    if (p.temps[i] > maxT) maxT = p.temps[i];
                }
            }
            if (!Number.isFinite(minT)) { minT = 0; maxT = 12; }
            const tRange = Math.max(1.0, maxT - minT);

            // Depth curve (0 at top, maxDepth at bottom)
            ctx.strokeStyle = '#38bdf8';
            ctx.lineWidth = 1.4;
            ctx.beginPath();
            let started = false;
            for (let i = 0; i < n; i++) {
                if (p.depths[i] === null) { started = false; continue; }
                const x = (i / (n - 1)) * (W - 8) + 4;
                const y = (Math.abs(p.depths[i]) / maxDepth) * (H - 12) + 6;
                if (!started) { ctx.moveTo(x, y); started = true; } else { ctx.lineTo(x, y); }
            }
            ctx.stroke();

            // Temperature curve (maxT at top, minT at bottom)
            ctx.strokeStyle = '#f97316';
            ctx.lineWidth = 1.3;
            ctx.beginPath();
            started = false;
            for (let i = 0; i < n; i++) {
                if (p.temps[i] === null) { started = false; continue; }
                const x = (i / (n - 1)) * (W - 8) + 4;
                const y = (1.0 - (p.temps[i] - minT) / tRange) * (H - 12) + 6;
                if (!started) { ctx.moveTo(x, y); started = true; } else { ctx.lineTo(x, y); }
            }
            ctx.stroke();

            // Playhead vertical line
            const px = (step / (n - 1)) * (W - 8) + 4;
            ctx.strokeStyle = 'rgba(255,255,255,0.75)';
            ctx.lineWidth = 1.0;
            ctx.beginPath();
            ctx.moveTo(px, 2);
            ctx.lineTo(px, H - 2);
            ctx.stroke();
        }

        function exportFocusedCsv() {
            if (!currentRun || focusParticleId === -1) return;
            const p = currentRun.particles.find(item => item.id === focusParticleId);
            if (!p) return;
            const rows = ["day,lon,lat,depth_m,temp_C,degree_days,survival,stage"];
            for (let t = 0; t < currentRun.times.length; t++) {
                rows.push([
                    currentRun.times[t],
                    p.lons[t] ?? "",
                    p.lats[t] ?? "",
                    p.depths[t] ?? "",
                    p.temps[t] ?? "",
                    p.dds[t] ?? "",
                    p.survs[t] ?? "",
                    p.stages[t] ?? ""
                ].join(","));
            }
            const blob = new Blob([rows.join("\\n")], { type: "text/csv;charset=utf-8;" });
            const url = URL.createObjectURL(blob);
            const a = document.createElement("a");
            a.href = url;
            a.download = `larva_\${p.id}.csv`;
            a.click();
            URL.revokeObjectURL(url);
        }

        function updateFrame(step) {
            currentStep = step;
            const nTimes = currentRun.times.length;
            const pList = currentRun.particles;
            const curDay = currentRun.times[step];

            document.getElementById('time-slider').value = step;
            document.getElementById('time-readout').textContent = `Day \${(curDay + 1.0).toFixed(1)} / \${(currentRun.times[nTimes - 1] + 1.0).toFixed(1)} d`;
            const hDateEl = document.getElementById('header-date');
            if (hDateEl) hDateEl.textContent = `— \${formatNominalDate(curDay)}`;

            // Determine start index for trailing wake window
            let trailStartIdx = 0;
            if (trailWindowDays > 0) {
                const minDay = curDay - trailWindowDays;
                while (trailStartIdx < step && currentRun.times[trailStartIdx] < minDay) {
                    trailStartIdx++;
                }
            }

            let cZ1 = 0, cZ2 = 0, cMeg = 0, cSet = 0, cDead = 0, cOff = 0;

            pList.forEach((p, idx) => {
                const st = p.stages[step];
                const habOk = isHabitatIncluded(p);
                const isClusterIncluded = !nearestParticleIds || nearestParticleIds.has(p.id);
                if (habOk && isClusterIncluded) {
                    if (st === "zoea1") cZ1++;
                    else if (st === "zoea2") cZ2++;
                    else if (st === "megalopa") cMeg++;
                    else if (st === "instar1_settled") cSet++;
                    else if (st === "dead") cDead++;
                    else if (st === "off_domain") cOff++;
                }

                const isOutcomeFiltered = (outcomeFilter === "settled" && p.status !== "settled_successful") ||
                                          (outcomeFilter === "pelagic" && p.status !== "pelagic") ||
                                          (outcomeFilter === "dead" && (p.alive || p.status === "off_domain")) ||
                                          (outcomeFilter === "off_domain" && p.status !== "off_domain");
                const isStageFiltered = (stageFilter !== "all" && st !== stageFilter);
                const isFocused = focusParticleId === -1 || focusParticleId === p.id;

                if (!habOk || isOutcomeFiltered || isStageFiltered || !isFocused || !isClusterIncluded) {
                    if (headMarkers[idx]) headMarkers[idx].setStyle({ fillOpacity: 0 });
                    if (fullTrackPolylines[idx]) fullTrackPolylines[idx].setStyle({ opacity: 0 });
                    if (progressTrackPolylines[idx]) progressTrackPolylines[idx].setStyle({ opacity: 0 });
                    if (releaseMarkers[idx]) releaseMarkers[idx].setOpacity(0);
                    if (settlementMarkers[idx]) settlementMarkers[idx].setOpacity(0);
                    return;
                }

                if (releaseMarkers[idx]) releaseMarkers[idx].setOpacity(0.9);
                if (settlementMarkers[idx]) settlementMarkers[idx].setOpacity(0.95);

                const lat = p.lats[step];
                const lon = p.lons[step];
                const hasPos = isValidLatLng(lat, lon);
                const col = getColor(p, step);

                if (headMarkers[idx]) {
                    if (hasPos) {
                        headMarkers[idx].setLatLng([lat, lon]);
                        headMarkers[idx].setStyle({
                            fillColor: col,
                            fillOpacity: 1,
                            radius: (focusParticleId === p.id) ? 9 : 5.5
                        });
                        const depthTxt = p.depths[step] !== null ? `\${p.depths[step].toFixed(1)}m` : '-';
                        headMarkers[idx].setTooltipContent(`<b>Larva #\${p.id}</b> (\${st} • \${depthTxt})`);
                    } else {
                        headMarkers[idx].setStyle({ fillOpacity: 0 });
                    }
                }

                if (fullTrackPolylines[idx]) {
                    fullTrackPolylines[idx].setStyle({
                        color: col,
                        opacity: (focusParticleId === p.id) ? Math.min(1.0, trackOpacity + 0.35) : trackOpacity,
                        weight: (focusParticleId === p.id) ? 3.5 : 2.0
                    });
                }

                if (progressTrackPolylines[idx]) {
                    if (showTrails && step > 0) {
                        const progPts = [];
                        let pLa = NaN, pLo = NaN;
                        for (let t = trailStartIdx; t <= step; t++) {
                            if (isValidLatLng(p.lats[t], p.lons[t]) && (p.lats[t] !== pLa || p.lons[t] !== pLo)) {
                                progPts.push([p.lats[t], p.lons[t]]);
                                pLa = p.lats[t];
                                pLo = p.lons[t];
                            }
                        }
                        if (progPts.length >= 2) {
                            progressTrackPolylines[idx].setLatLngs(progPts);
                            progressTrackPolylines[idx].setStyle({
                                color: col,
                                opacity: (focusParticleId === p.id) ? 1.0 : Math.min(1.0, trackOpacity + 0.35),
                                weight: (focusParticleId === p.id) ? 4.5 : 3.2
                            });
                        } else {
                            progressTrackPolylines[idx].setStyle({ opacity: 0 });
                        }
                    } else if (showTrails && step === 0) {
                        const initPts = [];
                        if (isValidLatLng(p.lats[0], p.lons[0])) initPts.push([p.lats[0], p.lons[0]]);
                        const t1 = Math.min(1, nTimes - 1);
                        if (isValidLatLng(p.lats[t1], p.lons[t1])) initPts.push([p.lats[t1], p.lons[t1]]);
                        if (initPts.length >= 2) {
                            progressTrackPolylines[idx].setLatLngs(initPts);
                            progressTrackPolylines[idx].setStyle({ color: col, opacity: Math.min(1.0, trackOpacity + 0.35), weight: 3.0 });
                        } else {
                            progressTrackPolylines[idx].setStyle({ opacity: 0 });
                        }
                    } else {
                        progressTrackPolylines[idx].setStyle({ opacity: 0 });
                    }
                }
            });

            document.getElementById('cnt-z1').textContent = cZ1;
            document.getElementById('cnt-z2').textContent = cZ2;
            document.getElementById('cnt-meg').textContent = cMeg;
            document.getElementById('cnt-set').textContent = cSet;
            document.getElementById('cnt-dead').textContent = cDead;
            const cntOffEl = document.getElementById('cnt-off');
            if (cntOffEl) cntOffEl.textContent = cOff;

            if (focusParticleId !== -1) {
                const p = pList.find(item => item.id === focusParticleId);
                if (p) {
                    updateHUD(p, step);
                    drawSparkline(p, step);
                }
            } else if (nearestParticleIds !== null) {
                updateClusterHUD(pList, step);
                drawSparkline(null, step);
            } else {
                drawSparkline(null, step);
            }
        }

        function updateClusterHUD(pList, step) {
            const pts = [];
            let depthSum = 0, depthCnt = 0, tempSum = 0, tempCnt = 0;
            for (const p of pList) {
                if (!nearestParticleIds.has(p.id)) continue;
                const la = p.lats[step], lo = p.lons[step];
                if (isValidLatLng(la, lo)) pts.push([la, lo]);
                if (p.depths[step] !== null && Number.isFinite(p.depths[step])) {
                    depthSum += p.depths[step]; depthCnt++;
                }
                if (p.temps[step] !== null && Number.isFinite(p.temps[step])) {
                    tempSum += p.temps[step]; tempCnt++;
                }
            }
            let meanSpreadKm = 0, maxSpreadKm = 0;
            if (pts.length > 0) {
                let cLat = 0, cLon = 0;
                for (const pt of pts) { cLat += pt[0]; cLon += pt[1]; }
                cLat /= pts.length;
                cLon /= pts.length;
                let sumD = 0;
                for (const pt of pts) {
                    const d = haversineKm(cLat, cLon, pt[0], pt[1]);
                    sumD += d;
                    if (d > maxSpreadKm) maxSpreadKm = d;
                }
                meanSpreadKm = sumD / pts.length;
            }
            const modeLabel = clickSelectMode === "end_r" ? "End Area" :
                              clickSelectMode === "start_r" ? "Start Area" : "Cluster";
            const stageLabel = clickSelectMode === "end_r" ? "End Convergence" : "Click Divergence";
            const radiusPrefix = clickSelectMode === "end_r" ? "End ≤" :
                                 clickSelectMode === "start_r" ? "Start ≤" : "Init ≤";
            document.getElementById('hud-id').textContent = `\${modeLabel} (n=\${nearestParticleIds.size})`;
            document.getElementById('hud-stage').textContent = stageLabel;
            document.getElementById('hud-depth').textContent = depthCnt > 0 ? `\${(depthSum / depthCnt).toFixed(1)} m` : '-';
            document.getElementById('hud-temp').textContent = tempCnt > 0 ? `\${(tempSum / tempCnt).toFixed(2)} °C` : '-';
            document.getElementById('hud-dd').textContent = `\${radiusPrefix} \${lastClusterMaxDistKm.toFixed(1)} km`;
            document.getElementById('hud-surv').textContent = `Mean \${meanSpreadKm.toFixed(1)} km`;
            document.getElementById('hud-pos').textContent = `Max \${maxSpreadKm.toFixed(1)} km`;
        }

        function updateClickModeUI() {
            const labelEl = document.getElementById('click-param-label');
            const inputEl = document.getElementById('nearest-n-input');
            const hintEl = document.getElementById('click-mode-hint');
            if (clickSelectMode === "start_n") {
                labelEl.textContent = "Count (n)";
                inputEl.min = 1;
                inputEl.max = 50;
                inputEl.value = nearestCount;
                hintEl.innerHTML = "Click the map to isolate the <i>n</i> nearest released crabs and inspect track divergence.";
            } else if (clickSelectMode === "end_r") {
                labelEl.textContent = "Radius (km)";
                inputEl.min = 5;
                inputEl.max = 500;
                inputEl.value = clickRadiusKm;
                hintEl.textContent = "Click the map to track all larvae whose trajectories end within the selected radius.";
            } else {
                labelEl.textContent = "Radius (km)";
                inputEl.min = 5;
                inputEl.max = 500;
                inputEl.value = clickRadiusKm;
                hintEl.textContent = "Click the map to track all larvae released within the selected radius.";
            }
        }

        function selectNearestReleases(latlng) {
            if (!currentRun || !currentRun.particles || currentRun.particles.length === 0) return;
            const inputEl = document.getElementById('nearest-n-input');
            const parsed = parseFloat(inputEl.value);

            let pickedIds = [];
            let radiusKm = 0;

            if (clickSelectMode === "start_n") {
                const n = Math.max(1, Math.min(50, Number.isFinite(parsed) ? Math.round(parsed) : 5));
                nearestCount = n;
                inputEl.value = n;

                const ranked = [];
                for (const p of currentRun.particles) {
                    if (!isHabitatIncluded(p)) continue;
                    if (p._firstValid === undefined || p._firstValid < 0) continue;
                    const d = haversineKm(latlng.lat, latlng.lng, p.lats[p._firstValid], p.lons[p._firstValid]);
                    ranked.push({ id: p.id, distKm: d });
                }
                if (ranked.length === 0) return;
                ranked.sort((a, b) => a.distKm - b.distKm);
                const picked = ranked.slice(0, Math.min(n, ranked.length));
                pickedIds = picked.map(x => x.id);
                radiusKm = picked[picked.length - 1].distKm;
            } else {
                const rKm = Math.max(5, Math.min(500, Number.isFinite(parsed) ? parsed : 50));
                clickRadiusKm = rKm;
                inputEl.value = rKm;
                radiusKm = rKm;

                const useEnd = (clickSelectMode === "end_r");
                for (const p of currentRun.particles) {
                    if (!isHabitatIncluded(p)) continue;
                    const idxRef = useEnd ? p._lastValid : p._firstValid;
                    if (idxRef === undefined || idxRef < 0) continue;
                    const d = haversineKm(latlng.lat, latlng.lng, p.lats[idxRef], p.lons[idxRef]);
                    if (d <= rKm) {
                        pickedIds.push(p.id);
                    }
                }
            }

            lastClickLatLng = latlng;
            nearestParticleIds = new Set(pickedIds);
            lastClusterMaxDistKm = radiusKm;

            focusParticleId = -1;
            document.getElementById('particle-select').value = -1;
            document.getElementById('export-csv-btn').style.display = 'none';

            const ringColor = clickSelectMode === "end_r" ? '#10b981' : '#facc15';
            clickPinLayer.clearLayers();
            L.circle([latlng.lat, latlng.lng], {
                radius: Math.max(500, radiusKm * 1000),
                color: ringColor,
                weight: 1.8,
                dashArray: '5, 5',
                fillColor: ringColor,
                fillOpacity: 0.08,
                interactive: false
            }).addTo(clickPinLayer);
            L.circleMarker([latlng.lat, latlng.lng], {
                radius: 6,
                color: '#ffffff',
                weight: 2,
                fillColor: ringColor,
                fillOpacity: 0.95,
                interactive: false
            }).addTo(clickPinLayer);

            updateFrame(currentStep);
        }

        function clearClusterSelection(redraw = true) {
            nearestParticleIds = null;
            lastClickLatLng = null;
            lastClusterMaxDistKm = 0;
            clickPinLayer.clearLayers();
            if (redraw && currentRun) {
                if (focusParticleId === -1) {
                    document.getElementById('hud-id').textContent = 'Overview';
                    ['hud-stage', 'hud-depth', 'hud-temp', 'hud-dd', 'hud-surv', 'hud-pos'].forEach(eid => {
                        document.getElementById(eid).textContent = '-';
                    });
                }
                updateFrame(currentStep);
            }
        }

        function updateHUD(p, step) {
            document.getElementById('hud-id').textContent = `#\${p.id}`;
            document.getElementById('hud-stage').textContent = p.stages[step];
            document.getElementById('hud-depth').textContent = p.depths[step] !== null ? `\${p.depths[step].toFixed(1)} m` : '-';
            document.getElementById('hud-temp').textContent = p.temps[step] !== null ? `\${p.temps[step].toFixed(2)} °C` : '-';
            document.getElementById('hud-dd').textContent = p.dds[step] !== null ? `\${p.dds[step].toFixed(1)} DD` : '-';
            document.getElementById('hud-surv').textContent = p.survs[step] !== null ? `\${(p.survs[step] * 100).toFixed(1)} %` : '-';
            document.getElementById('hud-pos').textContent =
                (p.lats[step] !== null && p.lons[step] !== null)
                    ? `\${p.lats[step].toFixed(2)}°N, \${p.lons[step].toFixed(2)}°E`
                    : '-';
        }

        function selectParticle(id) {
            clearClusterSelection(false);
            focusParticleId = id;
            document.getElementById('particle-select').value = id;
            const csvBtn = document.getElementById('export-csv-btn');
            const p = currentRun.particles.find(item => item.id === id);
            if (p) {
                csvBtn.style.display = 'inline-flex';
                if (isValidLatLng(p.lats[currentStep], p.lons[currentStep])) {
                    map.setView([p.lats[currentStep], p.lons[currentStep]], 9);
                }
                updateHUD(p, currentStep);
            } else {
                csvBtn.style.display = 'none';
                document.getElementById('hud-id').textContent = 'Overview';
                ['hud-stage', 'hud-depth', 'hud-temp', 'hud-dd', 'hud-surv', 'hud-pos'].forEach(eid => {
                    document.getElementById(eid).textContent = '-';
                });
            }
            updateFrame(currentStep);
        }

        function playLoop() {
            if (!isPlaying) return;
            const nTimes = currentRun.times.length;
            let nextStep = currentStep + playSpeed;
            if (nextStep >= nTimes) nextStep = 0;
            updateFrame(nextStep);
            animTimer = setTimeout(playLoop, 60);
        }

        // Cursor Coordinate Readout & Click-to-Select Nearest Releases
        map.on('mousemove', function(e) {
            if (focusParticleId !== -1 || nearestParticleIds !== null) return;
            document.getElementById('hud-id').textContent =
                `\${e.latlng.lat.toFixed(2)}°N, \${e.latlng.lng.toFixed(2)}°E`;
        });

        map.on('click', function(e) {
            selectNearestReleases(e.latlng);
        });

        // Layer Manager Event Listeners
        const layerControls = [
            { id: 'layer-fulltracks', layer: fullTracksLayer },
            { id: 'layer-progtrails', layer: progressTracksLayer },
            { id: 'layer-heads', layer: activeHeadsLayer },
            { id: 'layer-release', layer: releaseMarkersLayer },
            { id: 'layer-settle', layer: settlementMarkersLayer }
        ];

        layerControls.forEach(ctrl => {
            const el = document.getElementById(ctrl.id);
            if (el) {
                el.addEventListener('change', function() {
                    if (this.checked) {
                        map.addLayer(ctrl.layer);
                        if (ctrl.onSelect) ctrl.onSelect();
                    } else {
                        map.removeLayer(ctrl.layer);
                    }
                });
            }
        });

        // Controller Event Listeners
        function togglePlay() {
            isPlaying = !isPlaying;
            document.getElementById('play-btn').textContent = isPlaying ? "⏸ Pause" : "▶ Play";
            if (isPlaying) playLoop();
            else clearTimeout(animTimer);
        }

        document.getElementById('play-btn').addEventListener('click', togglePlay);

        document.getElementById('step-back-btn').addEventListener('click', function() {
            if (!currentRun) return;
            isPlaying = false;
            document.getElementById('play-btn').textContent = "▶ Play";
            clearTimeout(animTimer);
            updateFrame(Math.max(0, currentStep - 1));
        });

        document.getElementById('step-fwd-btn').addEventListener('click', function() {
            if (!currentRun) return;
            isPlaying = false;
            document.getElementById('play-btn').textContent = "▶ Play";
            clearTimeout(animTimer);
            updateFrame(Math.min(currentRun.times.length - 1, currentStep + 1));
        });

        document.getElementById('reset-btn').addEventListener('click', function() {
            isPlaying = false;
            document.getElementById('play-btn').textContent = "▶ Play";
            clearTimeout(animTimer);
            updateFrame(0);
        });

        document.getElementById('time-slider').addEventListener('input', function(e) {
            updateFrame(parseInt(e.target.value));
        });

        document.querySelectorAll('.speed-btn').forEach(btn => {
            btn.addEventListener('click', function() {
                document.querySelectorAll('.speed-btn').forEach(b => b.classList.remove('active'));
                this.classList.add('active');
                playSpeed = parseInt(this.getAttribute('data-speed'));
            });
        });

        document.getElementById('color-mode-select').addEventListener('change', function(e) {
            colorMode = e.target.value;
            updatePaletteLegend(colorMode);
            updateFrame(currentStep);
        });

        document.getElementById('outcome-filter-select').addEventListener('change', function(e) {
            outcomeFilter = e.target.value;
            updateFrame(currentStep);
        });

        document.getElementById('habitat-filter-select').addEventListener('change', function(e) {
            habitatFilter = e.target.value;
            if (lastClickLatLng !== null) {
                selectNearestReleases(lastClickLatLng);
            } else {
                updateFrame(currentStep);
            }
        });

        document.getElementById('stage-filter-select').addEventListener('change', function(e) {
            stageFilter = e.target.value;
            updateFrame(currentStep);
        });

        document.getElementById('trail-window-select').addEventListener('change', function(e) {
            trailWindowDays = parseFloat(e.target.value);
            updateFrame(currentStep);
        });

        document.getElementById('track-opacity-slider').addEventListener('input', function(e) {
            trackOpacity = parseFloat(e.target.value) / 100.0;
            document.getElementById('track-opacity-val').textContent = e.target.value + "%";
            updateFrame(currentStep);
        });

        document.getElementById('particle-select').addEventListener('change', function(e) {
            selectParticle(parseInt(e.target.value));
        });

        document.getElementById('click-mode-select').addEventListener('change', function(e) {
            clickSelectMode = e.target.value;
            updateClickModeUI();
            if (lastClickLatLng !== null) {
                selectNearestReleases(lastClickLatLng);
            }
        });

        document.getElementById('nearest-n-input').addEventListener('change', function(e) {
            const parsed = parseFloat(e.target.value);
            if (clickSelectMode === "start_n") {
                nearestCount = Math.max(1, Math.min(50, Number.isFinite(parsed) ? Math.round(parsed) : 5));
                e.target.value = nearestCount;
            } else {
                clickRadiusKm = Math.max(5, Math.min(500, Number.isFinite(parsed) ? parsed : 50));
                e.target.value = clickRadiusKm;
            }
            if (lastClickLatLng !== null) {
                selectNearestReleases(lastClickLatLng);
            }
        });

        document.getElementById('clear-cluster-btn').addEventListener('click', function() {
            clearClusterSelection(true);
        });

        document.getElementById('fit-view-btn').addEventListener('click', fitAllTracks);
        document.getElementById('export-csv-btn').addEventListener('click', exportFocusedCsv);

        document.getElementById('sidebar-toggle-btn').addEventListener('click', function() {
            const sb = document.getElementById('left-sidebar');
            const collapsed = sb.classList.toggle('collapsed');
            this.textContent = collapsed ? "»" : "«";
            setTimeout(() => map.invalidateSize(), 50);
        });

        // Keyboard shortcuts: Space (play/pause), Left/Right (step), Escape (overview)
        document.addEventListener('keydown', function(e) {
            if (!currentRun) return;
            const tag = document.activeElement ? document.activeElement.tagName : "";
            if (e.key === "Escape") {
                selectParticle(-1);
                return;
            }
            if (tag === "INPUT" || tag === "SELECT" || tag === "TEXTAREA") return;
            if (e.code === "Space") {
                e.preventDefault();
                togglePlay();
            } else if (e.key === "ArrowLeft") {
                e.preventDefault();
                updateFrame(Math.max(0, currentStep - 1));
            } else if (e.key === "ArrowRight") {
                e.preventDefault();
                updateFrame(Math.min(currentRun.times.length - 1, currentStep + 1));
            }
        });

        // Floating hover tooltips for controls, info badges, layer toggles, and HUD metrics
        (function initHoverTooltips() {
            const tipEl = document.getElementById('ui-tooltip');
            if (!tipEl) return;
            let activeTarget = null;

            function positionTip(clientX, clientY) {
                const pad = 12;
                const rect = tipEl.getBoundingClientRect();
                let left = clientX + 14;
                let top = clientY + 14;
                if (left + rect.width > window.innerWidth - pad) {
                    left = Math.max(pad, clientX - rect.width - 12);
                }
                if (top + rect.height > window.innerHeight - pad) {
                    top = Math.max(pad, clientY - rect.height - 12);
                }
                tipEl.style.left = left + 'px';
                tipEl.style.top = top + 'px';
            }

            document.addEventListener('mouseover', function(e) {
                const el = e.target && e.target.closest ? e.target.closest('[data-tip]') : null;
                if (!el) return;
                activeTarget = el;
                tipEl.textContent = el.getAttribute('data-tip');
                tipEl.classList.add('visible');
                positionTip(e.clientX, e.clientY);
            });

            document.addEventListener('mousemove', function(e) {
                if (!activeTarget) return;
                positionTip(e.clientX, e.clientY);
            });

            document.addEventListener('mouseout', function(e) {
                if (!activeTarget) return;
                const rel = e.relatedTarget;
                if (rel && activeTarget.contains(rel)) return;
                activeTarget = null;
                tipEl.classList.remove('visible');
            });
        })();

        async function decodeZlibBuffer(arrayBuf, statusEl) {
            if (typeof DecompressionStream === "undefined") {
                throw new Error("Browser does not support DecompressionStream.");
            }
            const decompressed = new Blob([arrayBuf]).stream().pipeThrough(new DecompressionStream("deflate"));
            const text = await new Response(decompressed).text();
            if (statusEl) {
                statusEl.textContent = `Parsing JSON (\${(text.length / 1e6).toFixed(1)} MB)...`;
                await new Promise(r => setTimeout(r, 0));
            }
            return JSON.parse(text);
        }

        async function bootWithRuns(runsObj) {
            const statusEl = document.getElementById('loader-status');
            RUNS = runsObj;
            const keys = Object.keys(RUNS);
            if (keys.length === 0) {
                throw new Error("Sidecar payload contains no simulation runs.");
            }
            if (!RUNS[activeRunKey]) {
                activeRunKey = keys[0];
            }
            currentRun = RUNS[activeRunKey];
            statusEl.textContent = `Rendering \${currentRun.particles.length} trajectories...`;
            await new Promise(r => setTimeout(r, 0));
            renderActiveRun();
            document.getElementById('data-loader-overlay').classList.add('hidden');
        }

        async function loadSidecarAndBoot() {
            const statusEl = document.getElementById('loader-status');
            const pickerEl = document.getElementById('loader-picker');
            const fileInput = document.getElementById('sidecar-file-input');

            fileInput.addEventListener('change', async function(e) {
                const file = e.target.files && e.target.files[0];
                if (!file) return;
                statusEl.textContent = `Reading \${file.name} (\${(file.size / 1e6).toFixed(2)} MB)...`;
                try {
                    const buf = await file.arrayBuffer();
                    statusEl.textContent = `Decompressing \${file.name}...`;
                    await new Promise(r => setTimeout(r, 0));
                    const runsObj = await decodeZlibBuffer(buf, statusEl);
                    await bootWithRuns(runsObj);
                } catch (err) {
                    statusEl.textContent = `Failed to load \${file.name}: \${err.message}`;
                    pickerEl.style.display = "block";
                }
            });

            // Browsers block fetch() on file:// URLs by CORS policy; show the manual picker immediately.
            if (window.location.protocol === "file:") {
                statusEl.textContent =
                    `Local file:// mode: browsers block automatic fetch of \${SIDECAR_FILE}. ` +
                    `Select \${SIDECAR_FILE} below, or serve this folder over HTTP/HTTPS for auto-loading.`;
                pickerEl.style.display = "block";
                return;
            }

            const controller = new AbortController();
            const timeoutId = setTimeout(() => controller.abort(), 15000);
            try {
                statusEl.textContent = `Fetching \${SIDECAR_FILE}...`;
                const resp = await fetch(`./\${SIDECAR_FILE}`, { signal: controller.signal });
                clearTimeout(timeoutId);
                if (!resp.ok) {
                    throw new Error(`HTTP \${resp.status}`);
                }
                const buf = await resp.arrayBuffer();
                statusEl.textContent = `Decompressing \${SIDECAR_FILE} (\${(buf.byteLength / 1e6).toFixed(2)} MB)...`;
                await new Promise(r => setTimeout(r, 0));
                const runsObj = await decodeZlibBuffer(buf, statusEl);
                await bootWithRuns(runsObj);
            } catch (err) {
                clearTimeout(timeoutId);
                const msg = err.name === "AbortError" ? "request timed out after 15 s" : err.message;
                statusEl.textContent =
                    `Automatic fetch of \${SIDECAR_FILE} failed (\${msg}). ` +
                    `Select \${SIDECAR_FILE} directly below.`;
                pickerEl.style.display = "block";
            }
        }

        window.addEventListener('error', function(e) {
            const statusEl = document.getElementById('loader-status');
            const pickerEl = document.getElementById('loader-picker');
            if (statusEl && !document.getElementById('data-loader-overlay').classList.contains('hidden')) {
                statusEl.textContent = `Dashboard initialization error: \${e.message}`;
                if (pickerEl) pickerEl.style.display = "block";
            }
        });

        loadSidecarAndBoot();
    </script>
</body>
</html>
"""

    write(output_path, html_content)
    raw_mb = round(length(raw_bytes) / 1.0e6; digits = 2)
    cmp_mb = round(length(compressed_bytes) / 1.0e6; digits = 2)
    println(
        "Exported multi-layer interactive dashboard to $(output_path) " *
        "(sidecar: $(sidecar_path), $(cmp_mb) MB compressed from $(raw_mb) MB)"
    )
    return output_path
end

"""
    export_interactive_tracks_html(
        trajectories::NamedTuple,
        output_path::AbstractString;
        kwargs...
    ) -> String

Multiple-dispatch convenience overload accepting `trajectories` as the primary argument,
forwarding to the file-path first method signature.

# Mathematical & Physical Context
Visualizes 4D Lagrangian trajectory vectors \$\\mathbf{x}_p(t) = (\\\\\\\\lambda_p(t), \\phi_p(t), z_p(t))\$
co-registered with Eulerian hydrodynamic fields (advection currents \$\\\\\\\\\\\\\\boldsymbol{u}_h\$,
temperature \$T\$, salinity \$S\$, stratification \$N^2\$, and turbulent diffusivity \$\\\\\\\\\\\\\\kappa_v\$)
across discrete depth levels and simulation epochs.

# Inputs
- `trajectories::NamedTuple`: Particle tracking output containing `lons`, `lats`, `depths`, `times`.
- `output_path::AbstractString`: Output path for the generated standalone HTML file.
- `kwargs...`: Additional keyword arguments forwarded to the file-path primary signature.

# Outputs
- `String`: Canonical file path to the generated HTML dashboard.
"""
function export_interactive_tracks_html(
    trajectories::NamedTuple,
    output_path::AbstractString;
    kwargs...
)::String
    return export_interactive_tracks_html(
        output_path;
        trajectories = trajectories,
        kwargs...
    )
end

"""
    plot_interactive_trajectories_map(
        trajectories::Union{Nothing, NamedTuple} = nothing;
        runs_data = nothing,
        hydrodynamics = nothing,
        gridded_dispersal = nothing,
        connectivity = nothing,
        recruitment_metrics = nothing,
        output_path::AbstractString = "outputs/interactive_larval_tracks.html",
        bathymetry = nothing,
        strata_definitions = nothing,
        title::AbstractString = "Interactive Larval Dispersal & Demographic Connectivity Map"
    ) -> String

Convenience wrapper to generate and export an interactive Leaflet HTML map of particle tracks,
supporting multi-run data dictionaries, hydrodynamic Eulerian flow fields, and full spatial layer suites.
"""
function plot_interactive_trajectories_map(
    trajectories::Union{Nothing, NamedTuple} = nothing;
    runs_data = nothing,
    hydrodynamics = nothing,
    gridded_dispersal = nothing,
    connectivity = nothing,
    recruitment_metrics = nothing,
    output_path::AbstractString = "outputs/interactive_larval_tracks.html",
    bathymetry = nothing,
    strata_definitions = nothing,
    title::AbstractString = "Interactive Larval Dispersal & Demographic Connectivity Map"
)::String
    return export_interactive_tracks_html(
        output_path;
        trajectories = trajectories,
        runs_data = runs_data,
        hydrodynamics = hydrodynamics,
        gridded_dispersal = gridded_dispersal,
        connectivity = connectivity,
        recruitment_metrics = recruitment_metrics,
        bathymetry = bathymetry,
        strata_definitions = strata_definitions,
        title = title
    )
end

# ─────────────────────────────────────────────────────────────────────────────
# Hydrodynamic Field Video & GIF Animations (Oceananigans / CairoMakie)
# ─────────────────────────────────────────────────────────────────────────────

"""
    resolve_hydrodynamic_frame_data(
        hydro_frame::NamedTuple,
        variable::Symbol
    ) -> Tuple{Matrix{Float64}, Symbol, String}

Extract a 2D scalar spatial matrix, default colormap, and descriptive physical unit label
for a given hydrodynamic diagnostic variable at the selected discrete depth level.

# Inputs
- `hydro_frame::NamedTuple`: Hydrodynamic snapshot dataset extracted via
  `extract_hydrodynamic_dataset`.
- `variable::Symbol`: Target variable symbol (`:speed`, `:vorticity`, `:temperature`,
  `:salinity`, `:density`, `:stratification`, `:elevation`, `:w`).

# Outputs
- `Tuple{Matrix{Float64}, Symbol, String}`: 2D field matrix, CairoMakie colormap, label.
"""
function resolve_hydrodynamic_frame_data(
    hydro_frame::NamedTuple,
    variable::Symbol
)::Tuple{Matrix{Float64}, Symbol, String}
    k = hydro_frame.depth_index
    z_cur = (hasproperty(hydro_frame, :depths) && k <= length(hydro_frame.depths)) ?
        hydro_frame.depths[k] : -10.0
    bathy = hasproperty(hydro_frame, :bathymetry) ? hydro_frame.bathymetry : nothing

    mask_dry(mat::AbstractMatrix) = begin
        out = copy(mat)
        if !isnothing(bathy) && size(bathy) == size(out)
            # Immersed cells: bottom is shallower than current depth or dry land (bathy >= 0)
            is_dry = (bathy .>= 0.0) .| (z_cur .< bathy)
            out[is_dry] .= NaN
        end
        # Without bathymetry there is no basis to call a zero "dry": zero is a
        # physical value for w, vorticity and anomalies, so the field is left as is.
        return out
    end

    if variable in (:salinity, :S, :sal)
        return (mask_dry(Float64.(hydro_frame.salinity[:, :, k])), :haline, "Practical Salinity (PSU)")
    elseif variable in (:temperature, :T, :temp, :theta)
        return (mask_dry(Float64.(hydro_frame.temperature[:, :, k])), :thermal, "Temperature (°C)")
    elseif variable in (:advection, :speed, :current, :velocity, :u_h)
        return (mask_dry(Float64.(hydro_frame.speed[:, :, k] .* 100.0)), :viridis, "Current Speed |u_h| (cm s⁻¹)")
    elseif variable in (:diffusion, :diffusivity, :kappa, :eddy_diffusion)
        return (mask_dry(Float64.(hydro_frame.diffusion[:, :, k] .* 10000.0)), :turbid, "Eddy Diffusivity κ (10⁻⁴ m² s⁻¹)")
    elseif variable in (:viscosity, :nu, :eddy_viscosity)
        return (mask_dry(Float64.(hydro_frame.viscosity[:, :, k] .* 10000.0)), :deep, "Eddy Viscosity ν (10⁻⁴ m² s⁻¹)")
    elseif variable in (:density, :rho)
        return (mask_dry(Float64.(hydro_frame.density[:, :, k])), :dense, "Potential Density (kg m⁻³)")
    elseif variable in (:stratification, :N2)
        return (mask_dry(Float64.(hydro_frame.stratification[:, :, k] .* 10000.0)), :ice, "Stratification N² (10⁻⁴ s⁻²)")
    elseif variable in (:richardson, :Ri)
        return (mask_dry(Float64.(hydro_frame.richardson_number[:, :, k])), :spectral, "Richardson Number Ri")
    elseif variable in (:vorticity, :zeta)
        vort_mat = ndims(hydro_frame.vorticity) == 2 ?
            Float64.(hydro_frame.vorticity[:, :]) :
            Float64.(hydro_frame.vorticity[:, :, k])
        return (mask_dry(vort_mat .* 100000.0), :balance, "Relative Vorticity ζ (10⁻⁵ s⁻¹)")
    elseif variable in (:elevation, :eta, :ssh)
        return (Float64.(hydro_frame.elevation .* 100.0), :delta, "Sea Surface Elevation η (cm)")
    elseif variable in (:w, :vertical_velocity)
        return (mask_dry(Float64.(hydro_frame.w[:, :, k] .* 1000.0)), :curl, "Vertical Velocity w (mm s⁻¹)")
    else
        return (mask_dry(Float64.(hydro_frame.speed[:, :, k] .* 100.0)), :viridis, "Current Speed |u_h| (cm s⁻¹)")
    end
end


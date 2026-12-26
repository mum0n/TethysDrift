# TethysDrift

Snow-crab larval-connectivity modelling. It tracks snow-crab larvae through a
realized ocean simulation and derives recruitment and connectivity metrics.

Bathymetry and coastline are resolved through the shared `TethysBathy`
repository; run-local coastline files are caches only.

Interactive dashboard: [https://mum0n.github.io/TethysDrift/](https://mum0n.github.io/TethysDrift/)

## What it does

`TethysDriftRun.jl` dispatches (`src/driver.jl`, library code) to:

- **`run_segment_tracking`** — release a larval cohort into an ocean store,
  advect, disperse, apply DVM and degree-day molting, and store trajectories;
- **`run_segment_metrics`** — recruitment and connectivity from the trajectories;
- **`render_all_figures`** — diagnostic figures and the interactive dashboard.

### What it reads

The advective field (`src/data/store_reader.jl`, `create_flow_interpolator`)
opens a hydrodynamic store and reads `u, v, w, T` per interval with the store's
own cell-centre coordinates. The spawn domain is taken from the store's axes
when present and from the CFA boundaries otherwise.

The store is input data produced elsewhere: a `hydrodynamics.zarr` Tethys store
written by an ocean run, typically [`TethysFlow`](../TethysFlow/README.md). It is
read-only here, and its coordinates are used rather than a grid declared in this
package so the two cannot drift apart.

## Running

```
julia --project=. TethysDriftRun.jl --rerun \
  --hydro-file=<ocean store> \
  --config=default            # or --config=snowcrab
```

The Makefile wraps the common invocations (see the header of the `Makefile`):

```
make snowcrab    # production run with configs/snowcrab.toml
make demo        # Cape Breton demonstration with configs/default.toml
make quick       # short unsaved snowcrab run (configuration check)
make viz         # redraw figures and dashboard from stored results
make test        # Julia test suite
make gh-pages    # publish the dashboard to the gh-pages branch
make serve       # serve the dashboard directory on localhost:8000
```

`--rerun` or `--force` runs tracking; without `--hydro-file` a store path is
required. `--viz` renders figures from the stored results.

## Configurations

Two configurations live in `configs/`. The biology schema sections (`biology`,
`dvm`, `molting_and_settlement`) are the larval model's own.

| config | purpose |
|---|---|
| `default.toml` | Cape Breton demonstration: small cohort, generic placeholder biology, tracked through the keyless ocean `default.toml` store. |
| `snowcrab.toml` | Snow Crab production: 1200-particle annual cohort tracked for 340 days within the 547.5-day (1.5-year) `TethysFlow` span, with Arrhenius-weighted January–April hatching (50–300 m shelf depth), `TethysBio`-aligned Poisson-CDF molting, DVM, and benthic settlement filtering. |

`[storage]` controls where a run reads and writes: `output_dir` is this
package's results directory and `ocean_model` is the realized ocean store
(overridden by `--hydro-file`). Both resolve under
`Tethys.lakehouse_dir(...)`. A run never writes into the package root.

## Shared lakehouse configuration

`TethysDrift` resolves lakehouse directories via `Tethys.lakehouse_dir(...)`.
There is a single source of truth: the sibling workspace directory
`projects/lakehouse` relative to the Tethys package. Environment variables,
`LocalPreferences.toml` and user config files are deliberately not consulted.

A package that needs its data elsewhere declares it in its own
`default_storage.toml`; `TethysDrift` itself has no such override.

## Results

Trajectories, metrics, shelf-aligned (35° rotated) PNG diagnostic maps, and the
canvas-backed interactive Leaflet dashboard (`interactive_larval_tracks.html`
plus its zlib sidecar `.data.zz`) are written to `[storage] output_dir`,
separate from the read-only input ocean store.

## Interactive dashboard: local viewing and GitHub Pages deployment

```
git switch gh-pages
Copy-Item ..\lakehouse\TethysDrift\snowcrab\interactive_larval_tracks.html .\index.html
Copy-Item ..\lakehouse\TethysDrift\snowcrab\interactive_larval_tracks.data.zz .\interactive_larval_tracks.data.zz
git add index.html interactive_larval_tracks.data.zz
git commit --amend --no-edit
git push --force-with-lease origin gh-pages
git switch main
```

`export_interactive_tracks_html` writes two paired files to the configured
output directory (for example, `../lakehouse/TethysDrift/snowcrab/`):

- `interactive_larval_tracks.html`: canvas-backed (`preferCanvas: true`)
  Leaflet.js dashboard shell with collapsible left controls, a top-right
  palette/legend dock, single-click `n`-nearest release divergence inspection,
  and hover tooltips documenting controls and habitat assumptions.
- `interactive_larval_tracks.data.zz`: RFC 1950 zlib-compressed JSON sidecar
  containing daily-resolution particle trajectories
  (`max_points_per_track = 550` in `driver.jl`), developmental stages
  (including pre-hatch `:egg`), and settlement density.

Eulerian hydrodynamic grids are excluded from the dashboard payload (they are
handled by `TethysFlow`). None of the `.zarr` archives or `.nc` files are needed
by the browser.

### Opening locally

- **Direct open (`file://`)**:
  - Open `interactive_larval_tracks.html` directly in a browser.
  - Because browsers block `fetch()` requests over `file://`, the loader
    overlay displays a **Select `interactive_larval_tracks.data.zz`** button.
  - Select `interactive_larval_tracks.data.zz` from the same directory; the
    browser decompresses the stream in memory via
    `DecompressionStream("deflate")` and renders the dashboard.
- **Local static HTTP server (automatic loading)**:
  - Start a static HTTP server in the directory containing both files:
    ```powershell
    cd ../lakehouse/TethysDrift/snowcrab
    python -m http.server 8000
    ```
  - Open `http://localhost:8000/interactive_larval_tracks.html`. The page
    fetches and decompresses `./interactive_larval_tracks.data.zz`
    automatically, matching GitHub Pages behavior.

### Publishing with an orphan `gh-pages` branch

An orphan `gh-pages` branch keeps binary `.data.zz` sidecars out of the `main`
branch history.

- **Create the orphan branch and clear the tracked index** (from the
  `TethysDrift` repository root with a clean working tree on `main`):
  ```powershell
  git switch --orphan gh-pages
  git rm -rf .
  ```
  - `.git` and any files that were untracked or gitignored on `main` (such as
    `Manifest.toml` or local `test/` artifacts) remain on disk and should be
    left untouched so they persist when switching back to `main`.
- **Copy the dashboard files and add `.nojekyll`**:
  ```powershell
  Copy-Item ../lakehouse/TethysDrift/snowcrab/interactive_larval_tracks.html ./index.html
  Copy-Item ../lakehouse/TethysDrift/snowcrab/interactive_larval_tracks.data.zz ./interactive_larval_tracks.data.zz
  New-Item -ItemType File -Name .nojekyll
  ```
  - For multiple species or runs, place each pair in its own subdirectory (for
    example, `./snowcrab/interactive_larval_tracks.html` and
    `./snowcrab/interactive_larval_tracks.data.zz`).
- **Stage explicitly, commit, push, and return to `main`**:
  ```powershell
  git add index.html interactive_larval_tracks.data.zz .nojekyll
  git commit -m "Publish snow crab larval dispersal dashboard"
  git push -u origin gh-pages
  git switch main
  ```
  - Avoid `git add .` on the orphan branch, because `.gitignore` is absent
    there and untracked files such as `Manifest.toml` would be staged.
- **Enable GitHub Pages**:
  - In the repository settings on GitHub, open
    **Settings -> Pages -> Build and deployment**, set **Source** to
    **Deploy from a branch**, select **`gh-pages`** and **`/ (root)`**, and
    save.

### Updating published results

- Switch to `gh-pages`, copy the regenerated `.html` and `.data.zz` files, and
  stage them explicitly:
  ```powershell
  git switch gh-pages
  Copy-Item ../lakehouse/TethysDrift/snowcrab/interactive_larval_tracks.html ./index.html
  Copy-Item ../lakehouse/TethysDrift/snowcrab/interactive_larval_tracks.data.zz ./interactive_larval_tracks.data.zz
  git add index.html interactive_larval_tracks.data.zz
  ```
- Either append a normal commit or replace the previous snapshot in history to
  prevent repository growth:
  ```powershell
  git commit --amend --no-edit
  git push --force-with-lease origin gh-pages
  git switch main
  ```

### Alternative layout (`docs/` on `main`)

- If maintaining a separate branch is unnecessary, place the paired `.html`
  and `.data.zz` files alongside an empty `docs/.nojekyll` under `docs/` (or a
  subdirectory such as `docs/snowcrab/`), commit on `main`, and configure
  GitHub Pages to deploy from **`main`** / **`/docs`**.

### Deployment constraints

- Keep the `.html` and `.data.zz` files in the same directory and retain the
  original `.data.zz` filename (`interactive_larval_tracks.html` fetches
  `./interactive_larval_tracks.data.zz`; renaming the `.html` file to
  `index.html` is supported).
- Commit `.data.zz` with standard git rather than Git LFS, as GitHub Pages
  serves raw LFS pointer files rather than the binary payload.
- Individual files must remain below GitHub's 100 MB per-file limit.

## Documentation

- [`TethysDrift.md`](TethysDrift.md) — consolidated biophysical manuscript and
  technical reference (model structure, governing equations, assumptions,
  baseline connectivity results, parameter audit, and CLI workflows), with
  citations in [`references.bib`](references.bib).
- [`media/`](media/) — manuscript figures.

## Building the manuscript

`make pdf` builds `TethysDrift.pdf` from `TethysDrift.md` with pandoc and
LaTeX; `make html`, `make docx`, and `make epub` produce alternative formats.
`make figures` regenerates `media/cfa_domains.png` and
`media/connectivity_matrix.png` and verifies that the remaining manuscript PNGs
exist on disk. The PDF target requires pandoc and a LaTeX installation.

## Project layout

```
TethysDrift/
├── TethysDrift.md        # manuscript / technical reference
├── references.bib
├── Makefile
├── media/               # manuscript figures (data/ lives in ../lakehouse/TethysDrift/data/)
├── configs/             # default.toml, snowcrab.toml
├── src/                 # Julia implementation
└── test/
```

# =============================================================================
# TethysDrift manuscript build and simulation drivers
#
#   make              regenerate figures and build TethysDrift.pdf
#   make figures      regenerate cfa_domains.png & connectivity_matrix.png (verifies other PNGs)
#   make pdf          build TethysDrift.pdf
#   make html         build a standalone HTML version
#   make docx         build a Word version
#   make epub         build an EPUB version
#   make odt          build an OpenDocument version
#   make test         run the Julia test suite
#   make instantiate  instantiate the Julia project environment
#   make snowcrab     run the production snowcrab.toml simulation
#   make demo         run the Cape Breton default.toml demonstration
#   make quick        short unsaved snowcrab run (configuration check)
#   make viz          redraw the snowcrab figures from stored results
#   make serve        serve the dashboard directory on localhost:8000
#   make gh-pages     publish the dashboard to the gh-pages branch
#   make view         open the PDF
#   make clean        remove LaTeX and pandoc intermediates
#
# Requirements: Julia (for figures, tests, and simulations), pandoc, and a
# LaTeX installation providing pdflatex (for the PDF target).
# =============================================================================

PAPER       = TethysDrift
MD          = $(PAPER).md
PDF         = $(PAPER).pdf
HTML        = $(PAPER).html
DOCX        = $(PAPER).docx
EPUB        = $(PAPER).epub
ODT         = $(PAPER).odt
BIB         = references.bib
FIGDIR      = media
FIG_SCRIPT  = $(FIGDIR)/generate_figures.jl
PROJECT    ?= .
FIG_PROJECT ?= $(PROJECT)

PANDOC     ?= pandoc
PDFENGINE  ?= pdflatex
JULIA      ?= julia
PYTHON     ?= python

# Simulation driver. RUN_VERB is the CLI verb: --all runs tracking, metrics and
# figures; --quick or --viz can be passed as `make snowcrab RUN_VERB=--quick`.
RUNNER      = TethysDriftRun.jl
RUN_VERB   ?= --all

# Dashboard publication. The output directory is [storage] output_dir in
# configs/snowcrab.toml, resolved against this package root.
DASH_DIR    ?= ../lakehouse/TethysDrift/snowcrab
DASH_HTML    = interactive_larval_tracks.html
DASH_DATA    = interactive_larval_tracks.data.zz
GH_PAGES_REMOTE ?= origin
GH_PAGES_DIR    ?= .gh-pages
PAGES_BRANCH    ?= gh-pages

PANDOC_COMMON = --from=markdown+tex_math_dollars+tex_math_single_backslash --citeproc --bibliography=$(BIB)
PANDOC_PDF    = $(PANDOC_COMMON) --standalone --pdf-engine=$(PDFENGINE) --listings
PANDOC_HTML   = $(PANDOC_COMMON) --standalone --to=html5 --mathjax --embed-resources

.PHONY: all figures pdf html docx epub odt test instantiate \
        snowcrab demo quick viz serve gh-pages view clean

all: pdf

# ---- Figures and documents --------------------------------------------------

# Figures are regenerated before the PDF so that the manuscript never embeds
# stale images. The Julia script is idempotent.
figures:
	$(JULIA) --project=$(FIG_PROJECT) $(FIG_SCRIPT)

pdf: $(PDF)
html: $(HTML)
docx: $(DOCX)
epub: $(EPUB)
odt: $(ODT)

$(PDF): $(MD) $(BIB) figures
	$(PANDOC) $(MD) $(PANDOC_PDF) --output=$(PDF)

$(HTML): $(MD) $(BIB)
	$(PANDOC) $(MD) $(PANDOC_HTML) --output=$(HTML)

$(DOCX): $(MD) $(BIB)
	$(PANDOC) $(MD) $(PANDOC_COMMON) --to=docx --output=$(DOCX)

$(EPUB): $(MD) $(BIB)
	$(PANDOC) $(MD) $(PANDOC_COMMON) --to=epub --toc --output=$(EPUB)

$(ODT): $(MD) $(BIB)
	$(PANDOC) $(MD) $(PANDOC_COMMON) --to=odt --output=$(ODT)

# ---- Environment and tests --------------------------------------------------

instantiate:
	$(JULIA) --project=$(PROJECT) -e "using Pkg; Pkg.instantiate()"

test:
	$(JULIA) --project=$(PROJECT) -e "using Pkg; Pkg.test()"

# ---- Simulation runs --------------------------------------------------------

# Production run: configs/snowcrab.toml drives tracking, metrics and figures.
snowcrab:
	$(JULIA) --project=$(PROJECT) $(RUNNER) --config=snowcrab $(RUN_VERB)

# Cape Breton demonstration: small cohort against the keyless ocean store.
demo:
	$(JULIA) --project=$(PROJECT) $(RUNNER) --config=default $(RUN_VERB)

# Short unsaved run that checks the configuration still loads and tracks.
quick:
	$(JULIA) --project=$(PROJECT) $(RUNNER) --config=snowcrab --quick

# Redraw every figure and the dashboard from the stored snowcrab results.
viz:
	$(JULIA) --project=$(PROJECT) $(RUNNER) --config=snowcrab --viz

# Serve the dashboard directory for local viewing with automatic sidecar load.
serve:
	$(PYTHON) -m http.server 8000 --directory $(DASH_DIR)

# ---- Dashboard publication --------------------------------------------------
# Publishes interactive_larval_tracks.html (as index.html), its .data.zz
# sidecar, and .nojekyll to gh-pages using a temporary git worktree so the main
# working tree never leaves its current branch.

ifeq ($(OS),Windows_NT)
gh-pages:
	powershell -NoProfile -Command "$$ErrorActionPreference = 'Stop'; if (-not (Test-Path -LiteralPath '$(DASH_DIR)/$(DASH_HTML)')) { throw 'Missing $(DASH_DIR)/$(DASH_HTML); run make snowcrab or make viz first.' }; if (-not (Test-Path -LiteralPath '$(DASH_DIR)/$(DASH_DATA)')) { throw 'Missing $(DASH_DIR)/$(DASH_DATA); run make snowcrab or make viz first.' }; git ls-remote --exit-code --heads '$(GH_PAGES_REMOTE)' '$(PAGES_BRANCH)' *> $$null; $$rc = $$LASTEXITCODE; if ($$rc -ne 0 -and $$rc -ne 2) { throw ('git ls-remote failed with exit code ' + $$rc) }; if (Test-Path '$(GH_PAGES_DIR)') { Remove-Item -Recurse -Force '$(GH_PAGES_DIR)' }; git worktree prune; if ($$rc -eq 0) { git fetch '$(GH_PAGES_REMOTE)' '$(PAGES_BRANCH)'; if ($$LASTEXITCODE -ne 0) { exit $$LASTEXITCODE }; git worktree add --force --detach '$(GH_PAGES_DIR)' '$(GH_PAGES_REMOTE)/$(PAGES_BRANCH)' } else { git show-ref --verify --quiet 'refs/heads/$(PAGES_BRANCH)'; if ($$LASTEXITCODE -eq 0) { git worktree add --force '$(GH_PAGES_DIR)' '$(PAGES_BRANCH)' } else { Write-Host 'Creating orphan $(PAGES_BRANCH) branch'; git worktree add --force --orphan -b '$(PAGES_BRANCH)' '$(GH_PAGES_DIR)' } }; if ($$LASTEXITCODE -ne 0) { exit $$LASTEXITCODE }; Copy-Item -Force -LiteralPath '$(DASH_DIR)/$(DASH_HTML)' -Destination '$(GH_PAGES_DIR)/index.html'; Copy-Item -Force -LiteralPath '$(DASH_DIR)/$(DASH_DATA)' -Destination '$(GH_PAGES_DIR)/$(DASH_DATA)'; if (-not (Test-Path '$(GH_PAGES_DIR)/.nojekyll')) { New-Item -ItemType File -Path '$(GH_PAGES_DIR)/.nojekyll' | Out-Null }; Push-Location '$(GH_PAGES_DIR)'; git add 'index.html' '$(DASH_DATA)' '.nojekyll'; git diff --cached --quiet; if ($$LASTEXITCODE -ne 0) { git commit -m 'Publish TethysDrift larval dispersal dashboard'; if ($$LASTEXITCODE -ne 0) { Pop-Location; exit $$LASTEXITCODE } }; git push '$(GH_PAGES_REMOTE)' 'HEAD:$(PAGES_BRANCH)'; $$pushRc = $$LASTEXITCODE; Pop-Location; git worktree remove --force '$(GH_PAGES_DIR)'; exit $$pushRc"
else
gh-pages:
	@test -f '$(DASH_DIR)/$(DASH_HTML)' || { echo 'Missing $(DASH_DIR)/$(DASH_HTML); run make snowcrab or make viz first.' >&2; exit 1; }
	@test -f '$(DASH_DIR)/$(DASH_DATA)' || { echo 'Missing $(DASH_DIR)/$(DASH_DATA); run make snowcrab or make viz first.' >&2; exit 1; }
	@git ls-remote --exit-code --heads $(GH_PAGES_REMOTE) $(PAGES_BRANCH) >/dev/null 2>&1; rc=$$?; \
	if [ $$rc -eq 0 ]; then \
	  git fetch $(GH_PAGES_REMOTE) $(PAGES_BRANCH) || exit $$?; \
	  rm -rf $(GH_PAGES_DIR); git worktree prune; \
	  git worktree add --force --detach $(GH_PAGES_DIR) $(GH_PAGES_REMOTE)/$(PAGES_BRANCH) || exit $$?; \
	elif [ $$rc -eq 2 ]; then \
	  rm -rf $(GH_PAGES_DIR); git worktree prune; \
	  if git show-ref --verify --quiet refs/heads/$(PAGES_BRANCH); then \
	    git worktree add --force $(GH_PAGES_DIR) $(PAGES_BRANCH) || exit $$?; \
	  else \
	    echo "Creating orphan $(PAGES_BRANCH) branch"; \
	    git worktree add --force --orphan -b $(PAGES_BRANCH) $(GH_PAGES_DIR) || exit $$?; \
	  fi; \
	else \
	  echo "git ls-remote failed with exit code $$rc" >&2; exit $$rc; \
	fi
	@cp -f '$(DASH_DIR)/$(DASH_HTML)' '$(GH_PAGES_DIR)/index.html'
	@cp -f '$(DASH_DIR)/$(DASH_DATA)' '$(GH_PAGES_DIR)/$(DASH_DATA)'
	@touch '$(GH_PAGES_DIR)/.nojekyll'
	@cd $(GH_PAGES_DIR) && git add index.html $(DASH_DATA) .nojekyll && \
	  (git diff --cached --quiet || git commit -m "Publish TethysDrift larval dispersal dashboard") && \
	  git push $(GH_PAGES_REMOTE) HEAD:$(PAGES_BRANCH)
	@git worktree remove --force $(GH_PAGES_DIR)
endif

# ---- Utilities --------------------------------------------------------------

ifeq ($(OS),Windows_NT)
view: $(PDF)
	powershell -NoProfile -Command "Start-Process '$(PDF)'"

clean:
	powershell -NoProfile -Command "Remove-Item -Force -ErrorAction SilentlyContinue *.aux, *.bbl, *.bcf, *.blg, *.log, *.out, *.run.xml, *.spl, *.toc, *.lof, *.lot, *.fls, *.fdb_latexmk"
else
view: $(PDF)
	xdg-open $(PDF)

clean:
	rm -f *.aux *.bbl *.bcf *.blg *.log *.out *.run.xml *.spl *.toc *.lof *.lot *.fls *.fdb_latexmk
endif

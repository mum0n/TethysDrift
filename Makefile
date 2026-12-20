# =============================================================================
# TethysDrift manuscript build and simulation drivers
#
#   make            regenerate figures and build the PDF
#   make snowcrab   run the production snowcrab.toml simulation
#   make demo       run the Cape Breton default.toml demonstration
#   make quick      short unsaved snowcrab run (configuration check)
#   make viz        redraw the snowcrab figures from stored results
#   make test       run the Julia test suite
#   make gh-pages   publish the dashboard to the gh-pages branch
#   make serve      serve the dashboard directory on localhost:8000
#   make figures    regenerate the demonstration figures in media/
#   make pdf        build TethysDrift.pdf
#   make html       build a standalone HTML version
#   make docx       build a Word version
#   make epub       build an EPUB version
#   make odt        build an OpenDocument version
#   make view       open the PDF
#   make clean      remove LaTeX and pandoc intermediates
#
# Requirements: Julia (for figures and simulations), pandoc, and a LaTeX
# installation providing pdflatex (for the PDF target).
# =============================================================================

PAPER      = TethysDrift
MD         = $(PAPER).md
PDF        = $(PAPER).pdf
HTML       = $(PAPER).html
DOCX       = $(PAPER).docx
EPUB       = $(PAPER).epub
ODT        = $(PAPER).odt
BIB        = references.bib
FIGDIR     = media
FIG_SCRIPT = $(FIGDIR)/generate_figures.jl

PANDOC      ?= pandoc
PDFENGINE   ?= pdflatex
JULIA       ?= julia

# Simulation driver. RUN_VERB is the CLI verb: --all runs tracking, metrics and
# figures; --quick or --viz can be passed as `make snowcrab RUN_VERB=--quick`.
RUNNER      = TethysDriftRun.jl
RUN_VERB   ?= --all

# Dashboard publication. The output directory is [storage] output_dir in
# configs/snowcrab.toml, resolved against this package root.
DASH_DIR    ?= ../lakehouse/TethysDrift/snowcrab
DASH_HTML    = interactive_larval_tracks.html
DASH_DATA    = interactive_larval_tracks.data.zz
PAGES_BRANCH ?= gh-pages
MAIN_BRANCH  ?= main
PYTHON       ?= python

PANDOC_COMMON = --from=markdown+tex_math_dollars+tex_math_single_backslash --citeproc --bibliography=$(BIB)
PANDOC_PDF    = $(PANDOC_COMMON) --standalone --pdf-engine=$(PDFENGINE)
PANDOC_HTML   = $(PANDOC_COMMON) --standalone --to=html5 --mathjax --embed-resources

.PHONY: all figures pdf html docx epub odt view clean \
        snowcrab demo quick viz test instantiate serve gh-pages

all: pdf

# Figures are regenerated before the PDF so that the manuscript never embeds
# stale images. The Julia script is idempotent.
figures:
	$(JULIA) --project=. $(FIG_SCRIPT)

# ---- Simulation runs --------------------------------------------------------

# Production run: configs/snowcrab.toml drives tracking, metrics and figures.
snowcrab:
	$(JULIA) --project=. $(RUNNER) --config=snowcrab $(RUN_VERB)

# Cape Breton demonstration: small cohort against the keyless ocean store.
demo:
	$(JULIA) --project=. $(RUNNER) --config=default $(RUN_VERB)

# Short unsaved run that checks the configuration still loads and tracks.
quick:
	$(JULIA) --project=. $(RUNNER) --config=snowcrab --quick

# Redraw every figure and the dashboard from the stored snowcrab results.
viz:
	$(JULIA) --project=. $(RUNNER) --config=snowcrab --viz

# Serve the dashboard directory for local viewing with automatic sidecar load.
serve:
	$(PYTHON) -m http.server 8000 --directory $(DASH_DIR)

# ---- Environment and tests --------------------------------------------------

instantiate:
	$(JULIA) --project=. -e 'using Pkg; Pkg.instantiate()'

test:
	$(JULIA) --project=. -e 'using Pkg; Pkg.test()'

pdf: $(PDF)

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

html: $(HTML)
docx: $(DOCX)
epub: $(EPUB)
odt: $(ODT)

# ---- Dashboard publication --------------------------------------------------
# Follows README "Updating published results": copy the regenerated dashboard
# pair onto the orphan gh-pages branch, amend the published snapshot, push it
# with a lease, and return to main. The file checks run before the branch switch
# so a missing sidecar leaves the repository where it was.

ifeq ($(OS),Windows_NT)
COPY_FILE  = powershell -NoProfile -Command "Copy-Item -Force -LiteralPath '$(1)' -Destination '$(2)'"
CHECK_FILE = powershell -NoProfile -Command "if (-not (Test-Path -LiteralPath '$(1)')) { Write-Error 'Missing $(1)'; exit 1 }"
else
COPY_FILE  = cp -f '$(1)' '$(2)'
CHECK_FILE = test -f '$(1)' || { echo 'Missing $(1)'; exit 1; }
endif

gh-pages:
	$(call CHECK_FILE,$(DASH_DIR)/$(DASH_HTML))
	$(call CHECK_FILE,$(DASH_DIR)/$(DASH_DATA))
	git switch $(PAGES_BRANCH)
	$(call COPY_FILE,$(DASH_DIR)/$(DASH_HTML),index.html)
	$(call COPY_FILE,$(DASH_DIR)/$(DASH_DATA),$(DASH_DATA))
	git add index.html $(DASH_DATA)
	git commit --amend --no-edit
	git push --force-with-lease origin $(PAGES_BRANCH)
	git switch $(MAIN_BRANCH)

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

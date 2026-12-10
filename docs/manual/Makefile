# Build the GLoBES.jl manual: `make` computes the figure data with GLoBES.jl,
# draws the figures with matplotlib and typesets the manual with LuaLaTeX.

JULIA ?= julia --project=../..
PYTHON ?= python3
LATEX ?= lualatex -interaction=nonstopmode -halt-on-error

all: figures plots pdf

figures: figures/data/tour-output.txt figures/data/prob_nu.dat

figures/data/prob_nu.dat: figures/make_figures.jl
	$(JULIA) figures/make_figures.jl

# Keep only the program's output, not Julia's precompilation messages
figures/data/tour-output.txt: ../../examples/tour.jl
	mkdir -p figures/data
	$(JULIA) ../../examples/tour.jl 2>/dev/null | sed -n '/^P(/,$$p' > $@

plots: figures/make_plots.py figures/data/prob_nu.dat
	$(PYTHON) figures/make_plots.py

pdf:
	$(LATEX) globes-jl-manual.tex
	$(LATEX) globes-jl-manual.tex
	$(LATEX) globes-jl-manual.tex

clean:
	rm -f *.aux *.log *.out *.toc *.idx *.ind *.ilg chapters/*.aux

.PHONY: all figures plots pdf clean

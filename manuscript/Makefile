# Rebuild the figures and then the PDFs, from source.
#   make          the four figures and both PDFs
#   make figures  the figures alone
#   make clean    remove every build product

LATEX  = pdflatex -interaction=nonstopmode -halt-on-error
PYTHON ?= python
FIGS   = prl_fig1.png prl_fig2.png prl_fig3.png extended_data_fig1.png
DATA   = $(wildcard ../data/manuscript/*.json)

all: prl.pdf supplement.pdf

figures: $(FIGS)

$(FIGS): figures.py $(DATA) ../checks/stalling.py
	$(PYTHON) figures.py

prl.pdf: prl.tex prl_fig1.png prl_fig2.png prl_fig3.png
	$(LATEX) prl.tex
	$(LATEX) prl.tex

supplement.pdf: supplement.tex extended_data_fig1.png
	$(LATEX) supplement.tex
	$(LATEX) supplement.tex

clean:
	rm -f *.pdf *.png *.aux *.log *.out *.bbl *.blg *.synctex.gz

.PHONY: all figures clean

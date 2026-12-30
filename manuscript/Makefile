# Rebuild the Letter and its Supplemental Material from source.
#   make          both PDFs
#   make clean    remove every build product

LATEX = pdflatex -interaction=nonstopmode -halt-on-error

all: prl.pdf supplement.pdf

prl.pdf: prl.tex prl_fig1.png prl_fig2.png prl_fig3.png
	$(LATEX) prl.tex
	$(LATEX) prl.tex

supplement.pdf: supplement.tex extended_data_fig1.png
	$(LATEX) supplement.tex
	$(LATEX) supplement.tex

clean:
	rm -f *.pdf *.aux *.log *.out *.bbl *.blg *.synctex.gz

.PHONY: all clean

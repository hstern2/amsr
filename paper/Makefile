LATEXMK ?= latexmk
MAIN := main

.PHONY: pdf clean distclean

pdf:
	$(LATEXMK) -pdf -interaction=nonstopmode -halt-on-error $(MAIN).tex

clean:
	$(LATEXMK) -c $(MAIN).tex
	$(RM) acs-$(MAIN).bib $(MAIN).bbl

distclean:
	$(LATEXMK) -C $(MAIN).tex
	$(RM) acs-$(MAIN).bib $(MAIN).bbl

# AMSR manuscript

This directory contains the source for the AMSR manuscript. It uses the `achemso` document class configured for the *Journal of Chemical Information and Modeling* (`journal=jcisd8`). The working target is a JCIM Research Article; the shorter Application Note format remains an alternative if the paper ultimately emphasizes the software more than the representation and its validation.

## Build

The manuscript requires a TeX Live installation with `latexmk`, BibTeX, and `achemso`. From this directory, run:

```sh
make pdf
```

The compiled manuscript will be written to `main.pdf`. The PDF and all LaTeX working files are ignored by Git. To remove auxiliary build files while retaining the PDF, run:

```sh
make clean
```

To remove the PDF as well, run `make distclean`.

On macOS, install the compact BasicTeX distribution with Homebrew, then install the additional packages through TeX Live's package manager:

```sh
brew install --cask basictex
export PATH="/Library/TeX/texbin:$PATH"
sudo /Library/TeX/texbin/tlmgr update --self
sudo /Library/TeX/texbin/tlmgr install latexmk achemso
```

Open a new terminal afterward so `/Library/TeX/texbin` is on `PATH`. The full `mactex-no-gui` cask is an alternative, but do not mix packages from different TeX distributions.

## References with Zotero

The intended bibliography workflow is:

1. Install [Better BibTeX for Zotero](https://retorque.re/zotero-better-bibtex/installation/) if it is not already installed.
2. Create a Zotero collection named `AMSR` and add the manuscript's sources to it.
3. Right-click the collection and choose **Export Collection**.
4. Select **Better BibTeX**, enable **Keep updated**, and export to `paper/references.bib` in this repository.
5. Cite sources in `main.tex` with their stable Better BibTeX citation keys, for example `\cite{citationKey}`.
6. Rebuild the manuscript after adding or changing citations.

`references.bib` currently contains the initial references used by the draft. Import or reconcile these entries in Zotero before replacing the file with an automatic export.

## Figures

Keep manuscript figures in `figures/` and use repository-relative paths such as:

```tex
\includegraphics[width=\linewidth]{figures/example.pdf}
```

Prefer vector PDF artwork for new diagrams and plots when possible, and use high-resolution PNG for raster images. The current PNG figures are publication-resolution conversions of the SVG documentation assets in `docs/images/`.

## Benchmarks

`bench/` holds the scripts and results behind the Validation section.

- `graph_bench.py` -- round trip, string length, and speed over ChEMBL, FDA, and natural-product sets (`--lenient` for non-stringent mode).
- `random_bench.py` -- random token strings.
- `conf_bench.py` -- a small conformer round trip on `data/sdf` (supplementary; the paper uses the larger audits below).
- `ha/` -- summaries of the 20,000- and 120,000-conformer audits, run on a separate GPU host at AMSR commit `d77d805`.

Run the scripts from `bench/` with the project environment; `graph_bench.py` also needs `selfies` and `deepsmiles` installed.

## Remaining manuscript work

Items marked `TODO` in `main.tex` and `references.bib`: confirm the ConfSeq and MoTIF-X descriptions and author lists, confirm what the audit counts as an identity failure, re-run the full ChEMBL 35 round trip on the current commit, decide whether to keep the training-corpus paragraph in the Discussion, rewrite the Introduction and Discussion in the author's voice, and prepare a table-of-contents graphic.

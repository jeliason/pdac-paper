# PDAC paper workspace

[`main.tex`](main.tex) contains the manuscript, [`supplement.tex`](supplement.tex)
contains the independent Supplementary Information document, and
[`references.bib`](references.bib) contains the bibliography. From this
directory, compile both documents with:

```bash
latexmk -pdf main.tex
latexmk -pdf supplement.tex
```

[`outline.md`](outline.md) remains the working outline for the PDAC virtual
population application paper. The model description treats the Wang et al.
(iScience, 2022) and Zhang et al. (PNAS, 2026) models as the cumulative
foundation and reserves full mathematical exposition for new or materially
modified PDAC mechanisms.

The vpop2 methods paper is separate. Its synthetic benchmarks, likelihood
comparisons, and computational validation are intentionally not part of this
outline. A detailed PDAC-paper checklist will be created only after this outline
and the paper's central biological question are agreed.

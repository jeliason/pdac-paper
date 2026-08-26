# The manuscript, and the machinery that keeps it current

`plan.md` is the argument — what this paper claims and why. `checklist.md` is
the task list. This file is how the two turn into a PDF.

## The rule

**No number is typed into the manuscript by hand.** The fit is re-run; a draft
whose numbers were typed in has to be re-read sentence by sentence afterwards to
find out what moved, and that is the failure this arrangement prevents.

- every figure is a script in `figures/` taking `--artifacts DIR`
- every scalar the prose quotes comes from `numbers.json`, generated the same way
- LaTeX reads `numbers.tex` and writes `\pnum{corpus.rows}`, never `122`
- a key that was never generated **stops the LaTeX run**; it does not print `??`
  and it does not silently keep the last campaign's value

Re-pointing the paper at a new campaign is then one path and a rebuild.

## Using it

    make numbers                      # -> paper/numbers.json, paper/numbers.tex
    make figures                      # -> paper/figures/out/*.pdf
    make paper                        # regenerate numbers and figures

    make numbers ARTIFACTS=/path/to/campaign_2026-09     # after a refit

`ARTIFACTS` defaults to `$PAPER_ARTIFACTS`, then to
`artifacts/rockfish-mirror-2026-08/` — the read-only mirror, **not**
`campaign.yaml`'s `out:`. The prior is not bit-reproducible across machines, so
the laptop must never read a directory a local campaign run could also write.
See the mirror's `PROVENANCE.md`.

## After a refit

1. Re-pull the mirror from the new archive, or point `ARTIFACTS` at it.
2. `make paper`.
3. Read `numbers.json`'s diff. That diff **is** the list of sentences to re-read
   — and it is short, which is the point.

A stage that is missing is not an error: `make_numbers.py` prints what it
skipped and emits only the keys it could compute. The LaTeX side is what
refuses, when the manuscript asks for one that was never generated.

## Layout

    plan.md              the argument
    checklist.md         the task list
    artifacts.py         reading a campaign's artifact directory
    make_numbers.py      -> numbers.json, numbers.tex
    numbers.json         the record: value, formatted text, fingerprints  [tracked]
    numbers.tex          what LaTeX reads                                 [tracked]
    figures/style.py     shared rcParams, and the provenance stamp
    figures/fig_*.py     one script per figure
    figures/out/         generated PDFs                                   [ignored]

`numbers.json` is tracked on purpose: it is the record of which run produced
which number, which is most of what this repository is for.

Named `make_numbers.py` and not `numbers.py` because the latter shadows the
stdlib `numbers` module, which `statistics` imports — the file could not import
itself.

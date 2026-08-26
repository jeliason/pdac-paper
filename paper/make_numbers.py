"""Every scalar the manuscript quotes, generated from a campaign's artifacts.

    python paper/make_numbers.py --artifacts DIR

Writes ``paper/numbers.json`` (the record: value, formatted text, and where it
came from) and ``paper/numbers.tex`` (what LaTeX reads). The manuscript never
types a number; it writes ``\\pnum{corpus.rows}``, and a key that was never
generated is a LaTeX error rather than a stale number silently surviving a refit.

Named ``make_numbers.py`` and not ``numbers.py``: the latter shadows the
stdlib ``numbers`` module, and ``statistics`` imports it, so the file would fail
to import itself. The OUTPUTS are still ``numbers.json`` and ``numbers.tex``.

**Keys are ``section.name``, lowercase, hyphens between words and no
underscores.** An underscore in the argument to ``\\pnum`` is catcode 8 and
LaTeX stops with "Missing $ inserted", which is a confusing way to find out
about a naming convention -- so ``check_key`` refuses it here instead.

Corpus- and elicitation-side keys are properties of ``corpus/`` and
``parameters/``; they move only when those move. Fit-side keys move with every
campaign. Both are regenerated the same way, which is the point.
"""
from __future__ import annotations

import argparse
import collections
import json
import re
import statistics
from pathlib import Path

import artifacts as A

HERE = Path(__file__).resolve().parent
KEY = re.compile(r"^[a-z0-9]+(?:\.[a-z0-9]+(?:-[a-z0-9]+)*)+$")


class Numbers(dict):
    """``key -> {value, text}``, with the key convention enforced on insert."""

    def add(self, key: str, value, text: str | None = None) -> None:
        if not KEY.match(key):
            raise SystemExit(
                f"make_numbers.py: bad key {key!r}\n"
                "  section.name, lowercase, hyphens between words, no underscores\n"
                "  (an underscore reaches LaTeX as catcode 8 and stops the run)")
        if key in self:
            raise SystemExit(f"make_numbers.py: duplicate key {key!r}")
        self[key] = {"value": value, "text": text if text is not None else fmt(value)}


def fmt(v) -> str:
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, int):
        return f"{v:,}".replace(",", "\\,") if v >= 10000 else str(v)
    if isinstance(v, float):
        return f"{v:.3g}"
    return str(v)


# ---------------------------------------------------------------- the corpus

def corpus_numbers(art: A.Artifacts, n: Numbers) -> None:
    """From ``problem/rows.csv`` and the registry, not from any prose.

    These are the counts the first table of both papers prints, and three
    documents disagreed about them until they were read out of the archive on
    2026-08-19. ``n_cohorts`` in ``corpus/meta.json`` counts what the registry
    DECLARES; the rows count what CONTRIBUTES, and they differ by the cohorts
    whose every target is excluded. Both are reported, because "29 cohorts" and
    "28 cohorts" are each true of something.
    """
    rows = art.rows()
    meta = art.meta("corpus")
    n.add("corpus.rows", len(rows))
    n.add("corpus.targets", len(set(r["target_id"] for r in rows)))
    n.add("corpus.blocks", len(set(r["block"] for r in rows)))

    fitted = set(r["cohort_id"] for r in rows)
    n.add("corpus.cohorts-fitted", len(fitted))
    n.add("corpus.cohorts-declared", int(meta.get("n_cohorts", len(fitted))))

    # The rows and registry must come from the same frozen campaign. Reading the
    # live checkout here made an old posterior impossible to reproduce as soon
    # as a cohort was renamed or removed from the active corpus.
    reg = art.corpus()["cohorts"]["cohorts"]
    tag = {c["cohort_id"]: c.get("source_tag") for c in reg}
    unknown = sorted(fitted - set(tag))
    if unknown:
        raise SystemExit(f"rows name cohorts the registry does not declare: {unknown}")
    n.add("corpus.studies", len(set(tag[c] for c in fitted)))

    per_study = collections.Counter(tag[r["cohort_id"]] for r in rows)
    top_study, top_rows = per_study.most_common(1)[0]
    n.add("corpus.largest-study-rows", top_rows)
    n.add("corpus.largest-study", top_study.split("_")[0], top_study.split("_")[0])
    n.add("corpus.single-row-studies", sum(1 for c in per_study.values() if c == 1))

    per_block = collections.Counter(r["block"] for r in rows)
    n.add("corpus.largest-block-rows", per_block.most_common(1)[0][1])

    sizes = sorted({r["cohort_id"]: int(float(r["n"])) for r in rows if r["n"]}.values())
    n.add("corpus.cohort-n-min", sizes[0])
    n.add("corpus.cohort-n-median", int(statistics.median(sizes)))
    n.add("corpus.cohort-n-max", sizes[-1])

    for stat, count in collections.Counter(r["stat"] for r in rows).items():
        n.add(f"corpus.stat-{stat}", count)
    for scale, count in collections.Counter(r["scale"] for r in rows).items():
        n.add(f"corpus.scale-{scale}", count)

    by_arm = collections.Counter()
    scen = {c["cohort_id"]: c["scenarios"] for c in reg}
    for r in rows:
        for s in scen[r["cohort_id"]]:
            by_arm[s] += 1
    for arm, count in by_arm.items():
        n.add(f"corpus.arm-{arm.replace('_', '-')}", count)
    n.add("corpus.arms", len(by_arm))

    excluded = list((A.REPO / "corpus/excluded").glob("*.yaml"))
    n.add("corpus.excluded", len(excluded))


# ----------------------------------------------------------- the elicitation

def prior_numbers(art: A.Artifacts, n: Numbers) -> None:
    """The elicited population: role ladder, axes, loadings, hyperparameters."""
    import yaml

    meta = art.meta("prior")
    n.add("prior.params", int(meta["n_params"]))
    n.add("prior.logit-margins", int(meta["n_logit_margins"]))
    for name, value in meta.get("hyperparameters", {}).items():
        n.add(f"prior.{name.replace('_', '-')}", float(value))

    axes = yaml.safe_load((A.REPO / "parameters/omega_axes.yaml").read_text())["axes"]
    n.add("prior.axes", len(axes))

    entries = json.loads(
        (A.REPO / "parameters/elicitation/drivers/loadings.json").read_text())
    loaded = [e for e in entries if e.get("loadings")]
    n.add("prior.loaded-params", len(loaded))
    n.add("prior.unloaded-params", len(entries) - len(loaded))

    # The loading vocabulary is three strengths, and how much of the elicitation
    # actually reached for the strong one is a fact about the panel rather than
    # about the model -- so it belongs in the application paper's Table 2.
    strengths = collections.Counter(
        l["strength"] for e in loaded for l in e["loadings"])
    for word, count in sorted(strengths.items()):
        n.add(f"prior.loading-{word}", count)
    n.add("prior.loadings", sum(strengths.values()))


def basis_numbers(art: A.Artifacts, n: Numbers) -> None:
    """What the rows can determine, of what the model has.

    Reported here because the application paper needs the sentence "the corpus
    speaks to this many directions" to interpret which parameters moved. The
    SPECTRUM and its cumulative share are the methods paper's result; see
    ``paper/plan.md`` §1.
    """
    meta = art.meta("basis")
    n.add("basis.rank-mu", int(meta["k"]))
    n.add("basis.variance-captured", float(meta["variance_captured"]))
    if (art.root / "basis" / "basis_u.npz").is_file():
        n.add("basis.rank-u", int(art.npz("basis", "basis_u.npz")["B"].shape[1]))
    held = meta.get("held") or []
    n.add("basis.held", len(held))
    if held:
        n.add("basis.held-name", held[0].replace("_", " "))


# ------------------------------------------------------------------- the fit

def fit_numbers(art: A.Artifacts, n: Numbers) -> None:
    """Convergence, and the width move.

    Convergence is the METHODS paper's result and appears here only so the
    application paper can say "the fit converged" with a number behind it rather
    than a citation to a sentence. The width move is ours to interpret; see
    ``paper/plan.md`` §1 for the split that still has to be agreed.

    ``az.rhat`` and ``az.ess``, NOT ``az.summary``. Summary's columns are
    display-rounded to two significant figures -- ``round_to=None`` does not
    turn that off in arviz 1.3 -- so taking ``.max()`` of its ``r_hat`` reported
    1.00 against the 1.0252 the campaign's own log records. A number that is
    wrong in the third decimal and right in the first is exactly what generating
    them is supposed to catch.
    """
    import numpy as np

    idata = art.posterior()
    post = idata.posterior
    n.add("fit.chains", int(post.sizes["chain"]))
    n.add("fit.draws", int(post.sizes["draw"]))
    sampled = sum(int(post[v].shape[-1]) for v in ("mu_c", "u_c", "a", "b", "log_R")
                  if v in post.data_vars)
    n.add("fit.sampled-coords", sampled)

    import arviz as az
    conv = [v for v in ("mu_c", "u_c", "a", "b", "log_R") if v in post.data_vars]
    rhat = az.rhat(idata, var_names=conv)
    ess = az.ess(idata, var_names=conv)
    n.add("fit.rhat-max",
          float(max(np.asarray(rhat[v]).max() for v in conv)),
          f"{max(np.asarray(rhat[v]).max() for v in conv):.3f}")
    n.add("fit.ess-bulk-min", int(min(np.asarray(ess[v]).min() for v in conv)))
    n.add("fit.rhat-above-101",
          int(sum(int((np.asarray(rhat[v]) > 1.01).sum()) for v in conv)))

    _width_numbers(art, post, n)


def _width_numbers(art: A.Artifacts, post, n: Numbers) -> None:
    """omega against the elicited omega_0 -- the contested result, measured two ways.

    **Neither of these is yet the agreed "width shortfall" statistic.** That is
    an open decision with the methods paper (``paper/plan.md`` §1), deferred to
    the refit rather than settled on a fit about to be superseded. What is
    settled is that the number has to say which set of parameters it is over.

    ``omega_pop`` restores the width span's complement from its prior, so a
    median over all 271 parameters is close to 1 BY CONSTRUCTION -- the ~259
    coordinates the corpus cannot reach are prior, and they outvote the ones it
    can. That is ``width-ratio-all``, reported because it is the number someone
    computes first and it is misleading on its own.

    ``width-ratio-reached`` weights each parameter by the width basis's own
    ``reach`` -- how much of that parameter the 12 retained directions span,
    in [0, 1], summing to 23.8 of 271 here. It is a geometric mean, so it is a
    statement about the level the rows moved the widths to, over the parameters
    the rows can say anything about.
    """
    import numpy as np

    if not (art.has("prior") and "omega_pop" in post.data_vars):
        return
    omega_0 = art.npz("prior", "prior.npz")["omega_0"]
    omega = np.asarray(post["omega_pop"]).reshape(-1, omega_0.size)
    log_ratio = np.median(np.log(omega / omega_0), axis=0)

    ratio = np.exp(log_ratio)
    n.add("fit.width-ratio-all", float(np.median(ratio)))
    n.add("fit.width-narrowed", int((ratio < 1).sum()))
    n.add("fit.width-params", int(omega_0.size))

    if art.has("basis") and (art.root / "basis" / "basis_u.npz").is_file():
        reach = art.npz("basis", "basis_u.npz")["reach"]
        w = reach / reach.sum()
        n.add("fit.width-ratio-reached", float(np.exp(float(w @ log_ratio))))
        n.add("fit.width-reach-total", float(reach.sum()))


def emit_numbers(art: A.Artifacts, n: Numbers) -> None:
    """The deliverable's shape, and what selection did to it."""
    summary = json.loads((art.require("emit") / "summary.json").read_text())
    n.add("emit.populations", int(summary["n_populations"]))
    n.add("emit.patients", int(summary["n_patients"]))
    n.add("emit.params", int(summary["n_params"]))
    n.add("emit.gate", str(summary["gate"]), str(summary["gate"]))
    n.add("emit.fit-was-gated", bool(summary["fit_was_gated"]))
    elig = summary.get("eligibility", {})
    for k in ("median", "p5", "p95"):
        if k in elig:
            n.add(f"emit.eligible-{k}", float(elig[k]))
    eff = summary.get("effective_size", {})
    if "median" in eff:
        n.add("emit.effective-median", int(round(eff["median"])))


# ------------------------------------------------------------------ assembly

SECTIONS = [
    ("corpus", ("problem", "corpus"), corpus_numbers),
    ("prior", ("prior",), prior_numbers),
    ("basis", ("basis",), basis_numbers),
    ("fit", ("fit",), fit_numbers),
    ("emit", ("emit",), emit_numbers),
]


#: What a stage's own fingerprint should look like: a 16-hex content hash.
#: Three stages of the 2026-08 campaign do not write one -- ``gate`` writes
#: ``{"gate": {"auc":``, a JSON string sliced at 16 characters, and ``fit`` and
#: ``emit`` write shape summaries (``1000x4``, ``200x1000``). Nothing reads
#: those three stages, so no downstream staleness check is corrupted by it, but
#: a fingerprint that does not depend on content cannot detect a change -- so
#: this reports rather than escaping silently.
FINGERPRINT = re.compile(r"^[0-9a-f]{16}$")

#: LaTeX's special characters, and what they have to become in text mode.
TEX_SPECIAL = {"\\": r"\textbackslash{}", "{": r"\{", "}": r"\}", "$": r"\$",
               "&": r"\&", "#": r"\#", "^": r"\textasciicircum{}",
               "_": r"\_", "~": r"\textasciitilde{}", "%": r"\%"}


def tex_escape(s: str) -> str:
    """Make a string safe to write into ``numbers.tex``.

    Needed because a value can be text and not a number -- a study name, a gate
    mode, a fingerprint -- and one of them was a JSON fragment whose unbalanced
    braces ran LaTeX off the end of the file with "File ended while scanning use
    of \\pnumdef". That is a bad way to find out about an unescaped brace.
    """
    return "".join(TEX_SPECIAL.get(ch, ch) for ch in str(s))


def collect(art: A.Artifacts) -> tuple[Numbers, list[str], list[str]]:
    n, skipped, malformed = Numbers(), [], []
    for name, needs, fn in SECTIONS:
        missing = [s for s in needs if not art.has(s)]
        if missing:
            skipped.append(f"{name} (no {', '.join(missing)})")
            continue
        fn(art, n)
    for stage, fp in art.fingerprints().items():
        n.add(f"prov.{stage}", fp, f"\\texttt{{{tex_escape(fp)}}}")
        if not FINGERPRINT.match(fp):
            malformed.append(f"{stage}: {fp!r}")
    return n, skipped, malformed


TEX_HEADER = r"""% Generated by paper/make_numbers.py -- do not edit.
%
% \pnum{corpus.rows} expands to the number; a key that was never generated
% stops the run rather than printing ?? or, worse, a number from the last
% campaign. Regenerate with `make numbers` after any refit.
\makeatletter
\newcommand*\pnum[1]{%
  \@ifundefined{paper@num@#1}%
    {\PackageError{numbers}{no such key '#1' in paper/numbers.tex}%
      {Run `make numbers` against the campaign this draft quotes.}}%
    {\csname paper@num@#1\endcsname}}
\newcommand*\pnumdef[2]{\expandafter\gdef\csname paper@num@#1\endcsname{#2}}
\makeatother
"""


def write_tex(n: Numbers, path: Path) -> None:
    lines = [TEX_HEADER]
    section = None
    for key in sorted(n):
        head = key.split(".", 1)[0]
        if head != section:
            lines.append(f"\n% --- {head}")
            section = head
        lines.append(f"\\pnumdef{{{key}}}{{{n[key]['text']}}}")
    path.write_text("\n".join(lines) + "\n")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    A.add_argument(ap)
    ap.add_argument("--out", type=Path, default=HERE / "numbers.json")
    ap.add_argument("--tex", type=Path, default=HERE / "numbers.tex")
    args = ap.parse_args()

    art = A.resolve(args)
    n, skipped, malformed = collect(art)

    # Keep the tracked provenance portable when the mirror lives inside this
    # repository. External campaign directories remain absolute so the record
    # does not pretend they are relocatable.
    try:
        artifact_label = str(art.root.relative_to(A.REPO))
    except ValueError:
        artifact_label = str(art.root)

    args.out.write_text(json.dumps(
        {"artifacts": artifact_label, "fingerprints": art.fingerprints(),
         "skipped": skipped, "malformed_fingerprints": malformed,
         "numbers": dict(sorted(n.items()))},
        indent=2) + "\n")
    write_tex(n, args.tex)

    print(f"{len(n)} numbers from {art.root}")
    for s in skipped:
        print(f"  skipped: {s}")
    for m in malformed:
        print(f"  WARNING  not a content fingerprint -- {m}")
    print(f"  -> {args.out.relative_to(A.REPO)}")
    print(f"  -> {args.tex.relative_to(A.REPO)}")


if __name__ == "__main__":
    main()

# extraction

The target tables `staged_extraction.py` reads: which quantities to extract,
from which source, into which scenario.

**Not under `corpus/`, deliberately.** The campaign fingerprints the corpus with
`sha256_dir`, which walks every file under it — so a CSV sitting there would mark
the corpus rung stale on every bookkeeping edit, for a file no target reads.
These arrived here on 2026-08-19 when `notes/` was dropped; they were never
notes, they are inputs.

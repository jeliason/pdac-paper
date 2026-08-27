# PDAC model and repository reduction audit

Status: working audit for `popellab/qspio-pdac` at production commit
`84f54737b0736bb5b142d67f76451415c966ed39` (2026-08-21).

**Sampler caveat (2026-08-21):** the archived posterior cited by the earlier
reduction audit was produced before a vpop sampler change and must be rerun.
Posterior shifts, contractions, and predictive coverage in this document are
tentative triage evidence only. Structural facts—assembly, dosing, direct target
mappings, and algebraic redundancy—remain valid. Final reduction decisions must
use sampler-independent ablations followed by a reduced-model fit with the
updated sampler. See `paper/model-cut-register.md` for the decision contract.

This document separates two kinds of reduction:

1. **Repository reduction**, which can preserve the exact current model and its
   outputs while making the repository substantially faster to clone.
2. **Biological model reduction**, which changes the model structure and therefore
   requires regeneration, recalibration, and validation.

The production paper run should remain pinned to the commit above. Model reduction
should proceed on a separate branch and must not use held-out endpoints to select
mechanisms.

## Current reduction-branch state (2026-08-24)

C01–C06, C08, C11–C14 are now structurally implemented on the reduction
branch; C07 was explicitly retained. The current model has 143 SimBiology
species, 267 reactions, and 437 assembled parameters. C11 replaced
three source-attribution reactions for the same bulk IL-6 state with one
effective iCAF-scaled source. A five-arm trace found the diagnosis flux split
to be 61.1% cancer, 27.2% iCAF, and 11.7% TAM, while the effective absorbing
rate varied by only about 1% across arms and through day 365. A ten-simulation
nominal check found negligible target and tumour movement; the direct
activated-stellate-cell culture anchor remains attached through a fixed
coordinate transform. Cancer- and TAM-derived IL-6 are acknowledged biology,
but source attribution is outside the evidentiary scope of this paper model.

C13 removed the urelumab scenario and the dedicated CXCL13–TLA–CD137 branch.
The 23 patient-level marker values and related submodel anchors are preserved
under the excluded corpus for a possible later-timepoint extension. The
GVAX-gated bulk CD8 proliferation term remains in `gvax_module`; it does not
require explicit TLA states. A frozen-binary, eight-simulation retained-arm
check found ≤2.09% endpoint movement in the two treated arms and a 4.99%
maximum over untreated 365-day progression. This is a refit criterion, not an
equivalence or posterior claim.

All completed cuts remain provisional until the updated-sampler refit recovers
the held-in calibration targets and treatment contrasts. Nominal checks are
used only to expose hidden dependencies; no population-equivalence ensemble is
required for a scope decision.

## Current model surface

The assembled model contains 177 species, 333 reactions, 541 parameters, and 11
compartments. The current scenario set covers baseline/clinical progression,
long-term behavior, GVAX, GVAX + nivolumab, GVAX + nivolumab + urelumab, and SBRT.
It does not dose durvalumab/anti-PD-L1, tremelimumab/anti-CTLA-4, anti-CD47,
cabozantinib, or nab-paclitaxel.

## Reduction candidates

These are candidates for ablation tests, not conclusions that a mechanism can be
deleted without a refit.

| Priority | Candidate | Evidence for reduction | What should remain | Required test |
| --- | --- | --- | --- | --- |
| 1 | Nivolumab APC-priming costimulation edge (`alpha_PD1_costim`) | The older reduction audit found this edge weakly identified relative to the tumor-synapse PD-1 mechanism. A basal-preserving nominal check showed it is nevertheless load-bearing for current GVAX+nivolumab composition contrasts. | Effective basal `N_div_costim`, core PD-1 tumor-synapse effect, and `k_reinvig`. | Removed for refit after folding the untreated factor into `N_div_costim`; restore only a fixed PD-1→CD28 coupling if the updated sampler cannot recover treated composition. |
| 1 | CCL5/CCR5 Treg recruitment | No direct full-model CCL5 target is present; only a submodel anchor for `k_CCL5_sec_iCAF`. The assembled module adds one species, four reactions, and six matching parameters. Its one-directional Treg-recruitment effect also omits documented context-dependent effector-T-cell recruitment. | Other supported Treg recruitment and trafficking mechanisms. | Removed after posterior-independent functional and structural audits; defer a balanced CCL5 extension unless a future question directly interrogates the axis. |
| 1 | apCAF antigen sink and apCAF-specific Th-to-Treg conversion | Elyada supplies only pooled, donor-imbalanced directional evidence for apCAF abundance; these two functional effects are not separately constrained. | The apCAF population and its validation-only abundance rail. | Remove the two functional reactions while retaining apCAF state dynamics, then refit. |
| 1 | NK/XCL1 and CXCL9/CXCR3 recruitment branch | No in-scope intervention requires the branch; only one direct NK target existed, while the module carried many weakly anchored parameters and several causal claims. | Retained T-cell/APC recruitment and expansion; the excluded NK evidence remains available for a later-timepoint extension. | Structurally removed. The updated-sampler refit must recover treated CD4/Treg composition; if it fails, restore only the smallest supported recruitment layer. |
| 1 | Macrophage CD47/SIRP-alpha and macrophage-PD-1 synapse detail | No anti-CD47 scenario or observable powers this detail. The current macrophage-cancer synapse contributes 17 species, 13 reactions, and roughly nine matching parameters. | An effective M1 phagocytosis mechanism. | Replace with an effective phagocytosis term and refit macrophage/tumor targets. |
| 1 | CXCL13/TLA organizer and urelumab branch | The CD8 sequestration was not gated by the modeled organizer, and the available evidence was marker-only with no retained tumour/outcome endpoint. | GVAX-gated bulk CD8 proliferation remains without explicit TLA states. | Completed structurally; full evidence preserved as an excluded later-timepoint extension. |
| 2 | Three separately fitted IL-6 sources | One bulk IL-6 target cannot identify separate iCAF, cancer-cell, and TAM source strengths. The traced source ratios were nearly invariant and the nominal collapse was materially neutral. | One effective iCAF-scaled source; retain the stellate-cell culture anchor through a fixed coordinate transform. | Completed structurally; refit IL-6 and stromal targets with the updated sampler. |
| 2 | Separate CD4 and CD8 GVAX epitope-spread intensities | Completed structurally: the targets do not identify an independent lineage ratio. The nominal merge changed treated CD4/Treg outputs enough to require refitting. | GVAX-driven expansion/epitope spreading itself, represented by one shared amplitude. | Refit with the updated sampler and require recovery of CD4/Treg and CD8 treatment targets before final acceptance. |

Two tempting cuts are specifically not recommended at this stage:

- Do not remove GVAX-driven CD8 expansion wholesale. In the earlier audit, the
  median prediction undershot the then-current CD8 fold-change targets even though
  uncertainty intervals covered them.
- Do not remove the core tumor-synapse PD-1 mechanism. Treat `k_reinvig`
  cautiously because it is externally anchored and may be important to
  long-term behavior. Urelumab/CD137 was removed as a separate scope decision.

## Code that is outside the assembled model

The following module files appear not to be assembled by the current build and can
be considered for a code-only cleanup after build and test references are checked:

- `core/modules/nabpaclitaxel_module.m`
- `core/modules/cabozantinib_module.m`
- `core/modules/cabozantinib_pk_module.m`
- `core/modules/TCR_RO_module.m` (the active assembly uses TCR kinetic proofreading)

The assembly also creates anti-PD-L1 and anti-CTLA-4 PK/binding machinery even though
neither drug is dosed by a current scenario. Names involving these two drugs account
for 22 species, 27 reactions, and 26 parameters in the assembled model. Removing
them should be behavior-preserving for the current scenario set if their
concentrations are exactly zero, but it still changes the generated model and must
be verified numerically.

## Proposed ablation sequence

Each step should start from the same accepted baseline, change one coherent module,
and run the full calibration workflow before the next decision.

1. Freeze the production paper model and its environment at `84f54737`.
2. Remove unassembled module files and verify that the generated model, tests, and
   current outputs are byte-for-byte or numerically unchanged.
3. Make zero-dose checkpoint assembly conditional and verify all current scenarios
   are unchanged.
4. Test the apCAF functional cut independently; CCL5/CCR5 is complete.
5. Test the nivolumab APC-costimulation edge.
6. Replace the macrophage checkpoint synapse with effective phagocytosis.
7. TLA/urelumab removal is complete; preserve it only as a future extension.
8. IL-6 source collapse and shared GVAX epitope spreading are complete; test
   the remaining CD137 nuisance-kinetic collapse separately.
9. Select changes using calibration fit, identifiability, predictive stability, and
   parsimony. Only after the structure is frozen should held-out endpoints be
   evaluated.

For each candidate, record parameter count, effective dimension/identifiability,
calibration score, posterior predictive checks, scenario contrasts, runtime, and
the biological claims that remain supported.

## Git history audit

The local checkout has about 9 GB on disk, but most of that is ignored working data:
approximately 4.5 GB in `figures`, 2.3 GB in `work`, and 1.7 GB in `.venv`. These do
not explain a fresh clone. The `.git` directory is about 127 MB, with approximately
116 MB in packs across 1,989 commits.

The historical pack is dominated by content that is not part of the lean current
model repository, including:

- `scripts/plausible_patients_durva.mat` (about 30 MB packed),
- historical PNG outputs (about 47 MB packed in aggregate),
- a restriction-classifier pickle (about 15 MB packed), and
- histories of generated comparison YAML, SBML, and C++ artifacts.

Disposable rewrite tests gave these approximate packed repository sizes:

| Strategy | Packed size | Tradeoff |
| --- | ---: | --- |
| Keep current history | 116 MB | No disruption, but slowest clone. |
| Remove all historical blobs over 1 MiB | 26 MB | Preserves most history, but leaves unrelated historical paths and requires rewriting all affected refs. |
| Keep model-repository paths and strip blobs over 1 MiB | 12 MB | Retains a filtered history, but its rewritten commits no longer match the historical archive. |
| Create one fresh root from the exact current tree | 0.6 MB | Fastest and clearest; detailed ancestry moves to the historical archive. |

The recommended option is the fresh root. The full pre-split history is already
preserved by `jeliason/pdac-build` at the split ancestor `5af4f073`. The qspio-pdac
commits after that point are principally repository-split and pruning commits, so
their durable value can be captured in a short provenance note and a backup bundle.

For a genuinely lean clone, rewriting `main` is not sufficient if another remote ref
keeps the old object graph reachable. At execution time, the live remote had already
dropped its old pruning branches; only two WIP tags remained. The safe operation is:

1. Create and verify a local bundle containing every current ref.
2. Create a fresh root commit from the exact current `main` tree, with provenance
   pointing to the old qspio-pdac tip and `jeliason/pdac-build` archive.
3. Force-push `main` using an exact lease.
4. Delete or explicitly archive any old remote branches and WIP tags that remain.
5. Re-clone and verify model-tree identity, tests, and the sub-megabyte pack size.
6. Ask collaborators to re-clone rather than merge the unrelated new root into old
   checkouts.

## History-rewrite result

The history rewrite was completed on 2026-08-21 after explicit approval.

- Old `main`: `84f54737b0736bb5b142d67f76451415c966ed39`
- New root `main`: `444d032aa3cdb88bc7a3790506f8640237be4b64`
- Tree for both commits: `1ed12022569b698e6a5e9159cf39d000b432aac2`
- New reachable commit count: 1
- Fresh-clone Git pack: approximately 611 KiB
- Fresh checkout including working tree: approximately 3.8 MB
- Backup bundle: `/Users/joeleliason/Projects/qspio-pdac-prehistory-20260821.bundle`
- Bundle SHA-256: `7816661d74009008e6a77fef242a66da63de9cc55490ef5635e63418ed4d619e`

The bundle was verified as a complete history. The two WIP tags were removed, the
remote now exposes only `main`, and both the repository ruleset and legacy branch
protection were verified active after the rewrite with force pushes disabled.

# Six biological questions for the fitted PDAC model

Executable settings: [protocol_final_six_v1.json](protocols/protocol_final_six_v1.json).
Execution instructions: [reproducibility guide](../REPRODUCING_MECHANISM_EXPERIMENTS.md).

All six experiments use the same 100 released posterior populations, with 25
from each of the four fitting runs. Each population starts with 60 unique,
diagnosis-eligible patients. Every comparison restarts from the same complete
diagnosis state for that patient. Selection does not use treatment outcomes.
The analysis compares nested groups of 20, 40 and 60 patients before expanding
comparisons featured in the paper to 125 and then 250 patients per population.

Readouts are at days 21 and 90 after diagnosis. Treatment schedules stay fixed:
Cy on day 6, GVAX on day 7 and nivolumab on day 6. Interventions to model
parameters or progenitor supply begin at diagnosis. There is no surgery or
redosing. Later outcomes are projections under these same schedules.

## 1. Do early measurements hide later treatment effects?

**Why:** Small differences in immune-cell measurements at day 21 might accompany
larger differences in cancer control later. We want to see when treatment
responses separate and whether cell numbers capture that separation.

**Run:** Untreated, Cy alone, Cy+GVAX and Cy+GVAX+nivolumab in every patient.
Compare treatment arms within patients at both horizons and inspect their
trajectories between those times.

**Read out:** Live cancer cells, physical tumor volume, CD8/Treg balance,
functional and exhausted CD8 cells, killing per cancer cell, and integrated
cancer growth and death. Compare cancer-cell changes with volume changes to
separate changes in cancer burden from changes in tissue composition.

## 2. What changes when collagen production is reduced?

**Why:** Collagen can impede immune access while also restraining cancer growth
in the model. Reducing collagen may change both processes, so a smaller tumor
volume alone does not explain its effect on cancer cells.

**Run:** Halve myCAF collagen production, with Cy alone and with Cy+GVAX.
Repeat the intervention while holding only collagen's multiplier on cancer
growth capacity at the matched original trajectory. Collagen, tumor volume,
immune access and the rest of the model continue to evolve.

**Read out:** Cancer cells and volume, collagen, immune access and actual entry,
CD8 killing, growth capacity and cumulative growth/death. The replay tests how
much of the response depends on releasing collagen's modeled growth restraint.
An original-model self-replay checks the numerical implementation.

## 3. Which stromal barrier matters, and do the interventions combine?

**Why:** Opening physical space and reducing chemical exclusion may have
different effects. Better access also needs a circulating supply of T cells.

**Run:** Compare original settings, halved collagen production, a 90% reduction
in both cancer-cell and iCAF CXCL12 production, and their combination. Run each
with Cy alone and Cy+GVAX. Compare the combination with each intervention alone,
as well as with the original settings.

**Read out:** Cancer cells, volume, collagen, CXCL12, the entry-access factor,
actual CD8 entry, circulating CD8 cells and cancer killing. This distinguishes
opening an entry route from delivering more cells through it, and tests whether
the interventions provide complementary benefits.

## 4. Does changing CAF state differ from removing CAFs?

**Why:** CAFs contribute to collagen, inflammatory signals and cancer growth
support. Shifting their state may have a different balance of effects from
reducing their abundance.

**Run:** Shift toward iCAF by halving iCAF-to-myCAF transition and doubling the
reverse transition. Test the opposite shift separately. Compare both with a
fourfold increase in death rates of all three activated CAF types. Run with Cy
alone and Cy+GVAX. Repeat the iCAF shift while holding only additive CAF growth
support at the matched original trajectory.

**Read out:** Cancer cells and volume, CAF states and abundance, CAF support for
cancer growth, collagen, cytokines, immune access and killing. The replay asks
whether reduced cancer growth support explains the iCAF-shift response. Include
an original-model self-replay control.

## 5. Does reducing macrophage recruitment differ from changing their state?

**Why:** Macrophages can contribute to both cancer killing and stromal remodeling.
Reducing their recruitment may therefore differ from favoring an M1 state.

**Run:** Reduce recruitment by 90%, or separately increase the M2-to-M1
transition coefficient fourfold. Compare both with original settings, with Cy
alone and Cy+GVAX. These multipliers define mechanism tests, rather than matched
therapeutic doses.

**Read out:** Cancer cells, M1/M2 counts, recruitment and transition fluxes,
macrophage cancer killing, collagen degradation, cytokines and CD8 killing.
These measurements connect the net cancer response to the macrophage functions
that changed.

## 6. Why does nivolumab benefit vary across populations?

**Why:** The initial posterior screen found a wide range of later cancer
responses despite small early changes in immune-cell ratios. We want to test
which modeled mechanisms explain that variation and whether progenitor
maintenance changes the response.

**Run:** Compare Cy+GVAX with added nivolumab under original settings and three
separate types of diagnostic intervention:

- Replay the GVAX PD-1 gate only in cancer killing. Drug engagement,
  reinvigoration and the other PD-1-dependent routes remain active.
- Replay the GVAX progenitor-space factor in all four functional-to-progenitor
  routes. Other feedback continues to evolve.
- Add independent progenitor renewal or external supply, each at the original
  progenitor capacity and at 25 times its density limit. Include capacity-only
  controls. With lambda equal to the original non-drug progenitor exit rate,
  renewal adds `2 lambda P max(0, 1-P/K)` cells/day and external supply adds
  `4 lambda K max(0, 1-P/K)` cells/day. New cells enter only the progenitor pool.

The two replay tests include GVAX self-replays. The source variants are
structural sensitivity tests with specified rates, without refitting the model.
Compare each variant with its own GVAX control, with the original treatment arm,
and with its capacity-only control where applicable.

**Read out:** Cancer burden, killing per cancer cell, functional CD8 abundance,
progenitor/terminal counts and all lineage flows. Separating net intervention
benefit from added-nivolumab benefit prevents a larger progenitor pool from
being mistaken for a stronger drug response.

## Checks and reporting

The isolated diagnostic executable uses dense finite-difference Jacobians and
a one-hour maximum solver step. Production-executable controls test numerical
agreement. Replay exports and progenitor source fluxes are corrected to the
actual altered equations before budget checks. Numerical discrepancies and
failed simulations remain in the record. Primary summaries conservatively
exclude a patient's entire question design when a branch fails or a numerical
control exceeds tolerance. Completed contrasts remain available separately.

Summarize paired patients within each posterior population, then compare those
population summaries across the posterior. Preserve assignment multiplicities
for a weighted sensitivity. Cancer percentages are undefined when the comparison
has fewer than one cancer cell. Keep absolute differences and sub-cell flags.

Before writing final claims, review flagged cases and fixed-seed passing controls
at one-hour, half-hour and quarter-hour maximum steps, check patient-count
stability, and expand the featured comparisons. The fitted production model
remains unchanged throughout.

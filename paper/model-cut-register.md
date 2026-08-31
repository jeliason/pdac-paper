# PDAC paper-model cut register

Status: evidence register for the full model at `qspio-pdac` root commit
`444d032aa3cdb88bc7a3790506f8640237be4b64`. The archived 2026-08-18 fit used
48 targets and 122 rows, but its posterior was produced by a vpop sampler that
has since changed and must be rerun. All posterior-derived evidence below is
therefore explicitly **tentative**. This register decides the scope of the next
paper-model refit. It does not use held-out clinical endpoints.

## Implementation status (2026-08-22)

C01–C04 were implemented in `qspio-pdac` commit `57ef59a` on the pushed
`reduce/c01-c04` branch:

- C01 removed the 22 anti-PD-L1/anti-CTLA-4 drug species, 27 reactions, and
  26 assembled parameters registered below. Endogenous PD-1/PD-L1/PD-L2 and
  CD28/CD80/CD86/CTLA-4 signaling, plus nivolumab, remain assembled.
- C02 removed the four unassembled cabozantinib, nab-paclitaxel, and `TCR_RO`
  source modules and their unused parameter/dosing support.
- C03 removed the inactive entinostat and anti-CD47 branches while retaining
  drug-free MDSC suppression and basal CD47/SIRPα/macrophage-PD-1 phagocytosis.
- C04 archived the SBRT and treated long-horizon scenarios from the active
  model repository; untreated long-horizon progression remains.

After C01–C04, the model assembled with 155 species, 306 reactions, and 515
parameters. Five retained MATLAB scenarios shared 275 outputs with the full
model and had no added outputs; active trajectories differed by less than
0.1% of their trajectory scale (larger relative values occurred only for
numerical-zero anti-PD-1 complexes in undosed arms). All five retained
MATLAB↔C++ parity tests and all three fast repository tests passed. The stale
qualitative suite that imported the deleted `tests.scenarios._cpp_helper` has
now been removed from the model repository. Model-intrinsic
evolve-to-diagnosis and MATLAB↔C++ parity tests remain there; corpus-facing
reduction evidence and its report checks live in `pdac-paper`.

C05 has now been removed structurally. The screening audit set
`k_CCR5_Treg_rec = 0` for the same 128 accepted between-patient prior draws in
all five paper arms, without reading the archived joint posterior. Across 5,756
target-by-patient comparisons for the 45 targets with an observational-SD
proxy, the median absolute change was 0.0000270 SD and the 95th percentile was
0.00179 SD. The three targets without reported spread each had a p95 relative
change below 0.021%. The
largest central arm-contrast change was 1.12%; the day-90 and day-365 tumor
p95 changes were 0.0882% and 0.0456%, respectively; and all 640 ablated arm
simulations solved. C05 therefore passes every screening threshold. This is
evidence to remove the mechanism before refitting, not evidence that CCR5
biology is unimportant in PDAC. The complete result and its executable harness
are retained in Git history with the superseded fit artifacts.

The structural audit then compared the regenerated reduced binary with an
immutable build of commit `57ef59a` on the same 128 patients and five arms.
The cut removed one SimBiology species, four reactions, six assembled
quantities, and five natural sampled parameters, leaving 154 species, 302
reactions, and 509 parameters. Across the same 5,756 standardized comparisons,
the median/p95 changes were 0.0000272/0.00182 observational SD; the largest
central contrast change was 1.10%, with no sign changes or solver failures.
The result and its generator are retained in Git history with the superseded
fit artifacts.

CCL5 remains deferred biology, not rejected biology. PDAC studies support both
CCL5/CCR5-mediated Treg recruitment (Wang et al., 2017,
doi:10.1038/onc.2016.458) and treatment-context-dependent effector recruitment
(Huffman et al., 2020, doi:10.1172/jci.insight.137263). A future CCL5 extension
should represent competing regulatory and effector recruitment, relevant
cellular sources, and treatment context together; the paper model does not
retain the prior one-directional suppressive approximation.

C14 has now been removed structurally for the next reduced-model refit. Before
deletion, one elicited-prior-centre patient was run in the five paper arms with
the entire NK/XCL1/CXCL9/CXCR3 branch on and off: ten local simulations total,
with no posterior or virtual-population ensemble. The check deliberately did
not establish equivalence. It exposed a real dependency: after excluding the
direct NK-fraction target, target changes had median/p95 0.0351/0.7507
observational SD. The largest relevant treated-composition shifts were about
14–16% for CD4 and 16–18% for Treg. Untreated tumour burden moved only 0.344%
at day 90 and 1.345% at day 365, and all solves completed. These treated-arm
shifts are explicit refit criteria, not a reason to retain an otherwise
weakly identified 20-plus-parameter branch.

The structural cut removed four SimBiology species, fourteen reactions, and
twenty-nine assembled parameters, leaving 150 species, 288 reactions, and 480
parameters. The direct NK target moved to the excluded corpus; its primary-human
evidence and nine C14 submodel targets remain as provenance for a later-timepoint
immune-recruitment extension. Twenty-one natural prior rows and their active
population-variation hooks were removed. After the subsequent target audit, the
live corpus has 37 targets and 89 fitted rows.
The reduced model passed the three fast repository tests, all seven
evolve-to-diagnosis assertions, one baseline C++ smoke run, and all five
MATLAB↔C++ parity cases.

The updated-sampler refit now decides adequacy. Keep the reduced structure if it
recovers the held-in treated CD4/Treg composition and other calibration targets.
If it does not, add back the smallest supported recruitment layer implicated by
the failure rather than restoring the full ancestral NK/XCL1/CXCL9/CXCR3 module.

C12 has now been merged structurally for that same refit. The two independently
sampled CD4 and CD8 GVAX epitope-spreading amplitudes were replaced by one
shared `f_epitope_spread` parameter in both commitment reactions. Its initial
median is the geometric mean of the retired medians, `sqrt(4*6) = 4.899`, which
is the neutral midpoint on their common log scale; the lognormal width remains
0.5. This preserves the vaccine-broadening mechanism while dropping an
unidentified lineage-specific ratio.

The ten-simulation prior-centre check in `paper/c12-nominal-check.json` found
exactly zero change in untreated tumour burden and modest CD8 target movement,
but CD4 and Treg arm contrasts changed by about 16–35%. The merge therefore did
not pass the optional nominal-equivalence screen. Those shifts are expected to
be absorbed, if the shared parameterization is adequate, by the updated-sampler
refit; recovery of the held-in CD4/Treg and CD8 treatment targets is the
prespecified acceptance criterion. Structurally, C12 removes one assembled and
one natural sampled parameter, leaving 150 species, 288 reactions, and 479
SimBiology parameters. The regenerated model passed the three fast repository
tests, all seven evolve-to-diagnosis assertions, one baseline C++ smoke run,
and all five MATLAB↔C++ parity cases.

C11 has now been collapsed structurally for the updated-sampler refit. The
three reactions producing the same bulk `V_T.IL6` state from cancer cells,
iCAFs, and TAMs were replaced by one effective iCAF-scaled source. At the
prior-centre diagnosis state, the source-flux fractions were 61.1% cancer,
27.2% iCAF, and 11.7% TAM. Those fractions, and therefore the effective
absorbing rate, were nearly invariant across the five paper arms and through
day 365: the required rate ranged only from about `1.098e-9` to `1.110e-9`.
The retained coordinate is initialized at `1.1036219419e-9`, preserving total
diagnosis source flux. Its direct activated-stellate-cell culture anchor is
retained through a fixed 3.676852 coordinate transform and was regenerated as
one submodel-prior component with zero MCMC divergences.

The ten-simulation check in `paper/c11-nominal-check.json` found median/p95
target movement of 0.00031/0.00272 observational SD and untreated tumour
changes of 0.169%/0.077% at days 90/365. All solves succeeded. The only formal
5% contrast failure was a 46.8% relative change in a nearly zero
GVAX+nivolumab-minus-GVAX Treg contrast (the full contrast was only about
78,600 cells); direct Treg targets changed by less than 0.05%. This is a
pathological relative denominator, not a material dependency. Structurally,
C11 removes two reactions, two assembled parameters, and two natural sampled
parameters, leaving 150 SimBiology species, 284 reactions, and 474 parameters.
Cancer- and TAM-derived IL-6 remain acknowledged biology, but the paper model
does not claim source attribution from a single bulk IL-6 observable.

C13 has now been removed structurally as a paper-scope decision. The urelumab
scenario, four-compartment drug PK, and dedicated CXCL13–TLA–CD137 branch were
retired together. The live evidence consisted of 23 patient measurements
forming three within-TLA CD137-fraction targets plus one cross-arm TLA-count
comparison; it did not constrain a retained bulk-tumour or outcome endpoint.
The Arm-C readout had also influenced construction of the durable activation
latch, so it was not an untouched model-selection holdout. Its evidence and
submodel targets remain under `corpus/excluded/c13_urelumab` as provenance for
a possible later-timepoint extension.

The cut removes seven species, seventeen reactions, thirty-seven assembled
parameters, and nineteen natural sampled parameters, leaving 143 species, 267
reactions, and 437 assembled parameters. The GVAX-gated bulk CD8 proliferation
term `k_CD8_T_vac_pro` remains, relocated from `tla_module.m` to
`gvax_module.m`; it no longer requires or implies explicit TLA states. The
eight-simulation structural check in `paper/c13-structural-check.json` compared
the frozen pre-C13 and regenerated binaries for one archived-prior-centre
patient in the four retained arms. All solves succeeded. Median endpoint
movement among nine focus states was 0.882%; maxima were 2.09% for GVAX, 2.00%
for GVAX+nivolumab, and 4.99% over untreated 365-day progression. This is a
hidden-dependency/refit diagnostic, not posterior or equivalence evidence.

## Inclusion rule

A mechanism belongs in the assembled paper model only if at least one of these
is true:

1. it represents an intervention that the paper actually simulates;
2. it is uniquely required by a calibration observable that the paper needs;
3. removing it materially changes a central calibrated prediction or arm
   contrast and the change cannot be absorbed by a simpler retained mechanism;
4. a causal claim in the paper explicitly requires it.

Literature plausibility, presence in an ancestral indication model, a submodel
prior, or possible future use is not sufficient. Exclusion means “outside the
scope of this application,” not “biologically false.”

The audit also flags **partial or sign-incomplete mechanisms**: pathways for
which the implementation includes one documented consequence while omitting
competing effects that could change the net interpretation. Such a flag raises
the burden for core inclusion. It does not trigger automatic expansion; absent
a direct intervention, observable, or causal claim, the preferred disposition
is to defer the whole pathway rather than add unconstrained branches.

Possible dispositions are:

- **core** — assembled, calibrated, tested, and reported;
- **extension** — potentially useful for a different intervention or question,
  preserved outside the paper model;
- **archive** — recoverable from history but not maintained as active code.

## Evidence classes and the obsolete-sampler caveat

The register separates three evidence classes:

1. **Structural evidence**, which remains valid now: assembly calls, scenario
   dosing, model counts, direct observable mappings, and whether a mechanism is
   mathematically inactive.
2. **Sensitivity-basis evidence**, which does not come from posterior sampling
   but remains tied to the current corpus, emulator, and operating region. It is
   useful for triage, not a deletion decision.
3. **Posterior evidence**, which is provisional until the vpop sampler rerun:
   population-center movement, width movement, and posterior-predictive
   coverage.

No mechanism will be retained or deleted because of class 3 evidence alone.
Those numbers are recorded so the new-sampler result has a precise comparison,
not because the archived posterior is accepted as final.

## What the archived fit can and cannot establish

The current sensitivity basis gives two useful diagnostics for each sampled
parameter:

- **center reach**: how strongly the retained calibration directions span that
  parameter's population center;
- **width reach** and **posterior/prior width ratio**: whether the data can speak
  to its between-patient variation.

These are triage evidence, not an ablation. Near-zero reach and a width ratio
near 1 mean the fit did not learn that parameter; they do not prove that setting
the mechanism to zero leaves every output unchanged. The unresolved candidates
therefore require the trajectory ablation specified below.

Direct-observable coverage below means the observed transformed statistic lies
inside the archived fit's pointwise 90% posterior-predictive interval. Every
such coverage statement is tentative pending the sampler rerun.

## Summary decision register

All center shifts, width ratios, and posterior-predictive coverage statements in
this table come from the obsolete-sampler archive and are tentative. Structural
counts, intervention scope, target mappings, and sensitivity-basis reach do not
depend on that posterior.

| ID | Candidate | Intervention in scope? | Unique direct evidence | Existing materiality/identification evidence | Simpler absorber | Claim lost if excluded | Disposition |
| --- | --- | --- | --- | --- | --- | --- | --- |
| C01 | Anti-PD-L1 and anti-CTLA-4 drug PK/binding | No | None | Drug concentrations were zero in every retained scenario. Removing the drug-specific machinery deleted 22 species, 27 reactions, and 26 assembled parameters. Five retained scenarios shared all 275 expected outputs with the full model, with active trajectories differing by less than 0.1% of trajectory scale. | Drug and drug-bound states were removed; endogenous checkpoint signaling and nivolumab remain. | Durvalumab and tremelimumab predictions. | **Completed in `57ef59a`; archived outside the active paper model and structurally verified.** |
| C02 | Unassembled cabozantinib, nab-paclitaxel, cabozantinib-PK, and `TCR_RO` modules | No | None | The four source modules were not called by assembly and were absent from generated MATLAB/SBML/C++ structure. | None needed. | Ability to reactivate unfinished therapies by uncommenting a line. | **Completed in `57ef59a`; unassembled source modules and unused parameter/dosing support removed.** |
| C03 | Disabled entinostat and anti-CD47 drug hooks | No | None | `MDSC_module(..., inostat=0)` did not assemble the entinostat block; `aCD47=0` did not assemble anti-CD47 drug binding. Removal therefore did not alter active trajectories. | Drug-free MDSC suppression and basal CD47/SIRPα/macrophage-PD-1 phagocytosis remain. | Future entinostat or anti-CD47 simulations. | **Completed in `57ef59a`; inactive treatment branches removed while drug-free biology was retained.** |
| C04 | SBRT scenario and treated long-horizon clinical scenarios | SBRT is named but not modeled; long-term treated clinical care is incomplete | No fitted SBRT target; no surgery/adjuvant-treatment mechanism | The SBRT YAML stated that radiation was absent and would be absorbed into immunotherapy effects. Archiving these scenarios changed no model equations. | Untreated long-horizon progression and short-horizon treated pharmacodynamics remain. | SBRT or treated OS/DFS/RECIST claims, which the model cannot currently support. | **Completed in `57ef59a`; unsupported scenarios archived and paper scope restricted accordingly.** |
| C05 | CCL5/CCR5-specific Treg recruitment | No CCR5/CCL5 intervention | None; Treg targets observe only total Treg levels/fractions | Both posterior-independent audits passed. The structural 128-patient comparison gave target median/p95 0.0000272/0.00182 observational SD, maximum central arm-contrast change 1.10%, untreated tumor p95 below 0.09%, no sign changes, and no solver failures. The removed approximation was also sign-incomplete: it represented Treg recruitment but not documented context-dependent effector recruitment. | Basal Treg influx, local Treg proliferation, and TGFβ-mediated Th→Treg conversion. | CCR5 blockade, source-specific CCL5 predictions, and context-dependent regulatory versus effector recruitment. | **Removed from the paper model; balanced biology deferred to a future extension.** |
| C06 | apCAF antigen sink and apCAF-specific Th→Treg conversion | No | None; the validation-only apCAF abundance evidence does not observe either function | The separate P1 sink, absolute apCAF-count gate, and duplicate conversion reaction were collapsed into one antigen-gated contribution to the existing Th→Treg flux, proportional to apCAF fraction. This retains the antigen-specific tolerogenic biology while reducing four sampled functional coordinates to one. A ten-simulation prior-centre diagnostic passed: target median/p95 changes were 0.012/0.118 observational SD, all central arm-contrast changes were ≤2.7% with signs preserved, untreated tumor changed 0.87%/2.25% at days 90/365, and all solves succeeded. | Existing Th→Treg reaction plus one effective `k_apCAF_iTreg` strength; `P1_50_apCAF` is fixed pending an operating-range trace. | Separate predictions for apCAF antigen clearance, contact saturation, and independently varying presentation threshold; antigen-specific apCAF Treg induction remains. | **Biologically coherent redesign completed for updated-sampler refit; favorable nominal evidence is not population equivalence.** |
| C07 | apCAF population as a third CAF subtype | No | Elyada's pooled apCAF fraction is validation-only, not a calibration row | apCAFs retain a distinct, literature-supported antigen-specific Treg function through C06. Elyada provides a directional upper validation rail for abundance, but its donor imbalance prevents a patient-level likelihood. | None without erasing the three-way CAF composition and the retained apCAF immune link. | Reporting a three-way CAF composition, antigen-specific apCAF tolerance, and any future apCAF intervention. | **Retain/defer. Do not alter apCAF, myCAF, or iCAF population dynamics in this reduction tranche.** |
| C08 | Nivolumab-sensitive APC priming-costimulation edge (`alpha_PD1_costim`) | Nivolumab is in scope, but this particular edge is not uniquely interrogated | None; no Zheng arm observable isolates APC costimulation | A naive `alpha=0` ablation confounded edge removal with a twofold basal-costimulation increase. The corrected ten-simulation check folded the documented untreated factor into `N_div_costim` (3→1.5105): untreated tumor then changed only 0.26%/0.80% at days 90/365, but the GVAX+nivolumab differential remained load-bearing—CD4 changed sign and CD8/Treg contrasts shrank about 66%/100%. This defines a stringent refit criterion rather than unique support for the edge. | Effective basal `N_div_costim`, tumor PD-1 suppression/release, and externally anchored Tpex reinvigoration. | Claim that nivolumab specifically enhances APC/CD28 priming. | **Structurally removed for updated-sampler refit. Recovery of nivolumab-treated composition is required; if it fails, restore a fixed Hui-2017 PD-1→CD28 coupling as the smallest causal layer.** |
| C09 | Explicit CD8 checkpoint synapse microphysics | Nivolumab is in scope; PD-L1 and CTLA-4 therapies are not | CD8/exhaustion treatment targets observe downstream cell states, not the 62 complex species | The cancer and APC synapse compartments contribute 62 species and 56 reactions. Only six matching parameters are sampled; their center reach is 0.041–0.132, width reach 0.016–0.061, and widths remain essentially prior. | One effective tumor PD-1 inhibition/occupancy law plus basal APC costimulation; omit a separate nivolumab APC edge unless C08 fails. | Predictions for individual PD-L1/PD-L2/CD80/CD86/CTLA-4 complexes and unmodeled checkpoint drugs. | **Collapse after C01/C08.** This is a refactor followed by refit, not a literal zeroing. |
| C10 | Macrophage CD47/SIRPα/macrophage-PD-1 synapse | No anti-CD47 intervention | None; macrophage targets observe M1/M2/TAM abundance, not phagocytic checkpoint complexes | Adds 17 species and 13 reactions. Its synapse-specific parameters are not among the 271 inferred population parameters. | One effective M1 phagocytosis coefficient, retaining IL-10 suppression if needed. | Anti-CD47 and macrophage-checkpoint occupancy predictions. | **Collapse, subject to tumor-growth and M1/M2 ablation.** |
| C11 | Three independently fitted IL-6 sources | No source-selective intervention | One bulk tumor IL-6 target; no source-resolved observable | A five-arm source trace attributed 61.1%/27.2%/11.7% of diagnosis flux to cancer/iCAF/TAM and found the required effective absorber stable to about 1% across arms and through day 365. The ten-simulation functional collapse moved targets by only 0.00031/0.00272 median/p95 observational SD and untreated tumour by 0.169%/0.077% at days 90/365; the sole formal contrast failure used a nearly zero Treg denominator. | One effective iCAF-scaled source initialized to preserve total diagnosis flux; the direct stellate-cell culture anchor is retained by a fixed coordinate transform. | Source attribution of total IL-6 to cancer, iCAF, and TAM; all downstream bulk IL-6 biology remains. | **Structurally merged for the updated-sampler refit; source-specific IL-6 biology is acknowledged but not claimed.** |
| C12 | Separate CD4 and CD8 GVAX epitope-spreading amplitudes | GVAX is in scope | CD4 and CD8 treatment targets exist, but none uniquely identifies two independent spreading amplitudes | Center reach 0.030/0.045 and width reach 0.028/0.025 support the redundancy concern. A ten-simulation prior-centre diagnostic left untreated tumour exactly unchanged and moved CD8 readouts modestly, but changed CD4/Treg treatment contrasts by about 16–35%; it therefore establishes a refit requirement, not nominal equivalence. | One shared spreading amplitude, initialized at the geometric mean of the retired medians. | Independent patient variation in CD4 versus CD8 epitope spreading. | **Structurally merged for the updated-sampler refit; final adequacy requires recovery of CD4/Treg and CD8 treatment targets.** |
| C13 | Urelumab PK plus CXCL13/TLA/CD137 functional branch | No after the scope cut | Three within-TLA CD137-fraction targets (23 patient values) plus one cross-arm TLA-count comparison; no retained tumour-response or survival target. The Arm-C marker had already influenced latch design and was not an untouched holdout. | Structural deletion removed 7 species, 17 reactions, 37 assembled parameters, and 19 sampled parameters. The eight-simulation retained-arm check had median focus-state movement 0.882%, treated maxima ≤2.09%, and a 4.99% maximum at untreated day 365; all solves succeeded. | No absorber for the retired arm. The independently supported GVAX-gated bulk CD8 proliferation term remains in `gvax_module`. | Urelumab and within-TLA CD137 biomarker predictions; later-timepoint TLA biology remains acknowledged outside the live model. | **Structurally removed for the updated-sampler refit; full evidence preserved under `corpus/excluded/c13_urelumab`.** |
| C14 | NK/XCL1 and CXCL9/CXCR3 recruitment branch | No NK- or chemokine-directed intervention | The sole direct NK target has been deferred with its primary-human provenance; no XCL1/CXCL9 target exists. | A ten-simulation prior-centre check exposed treated CD4/Treg dependencies (roughly 14–18%) while untreated tumour changed 0.34%/1.35% at days 90/365. This is a refit requirement, not equivalence evidence. Structural deletion removed 4 species, 14 reactions, and 29 assembled parameters; all smoke, diagnosis, and parity checks passed. | Retained baseline T-cell/APC recruitment and expansion; if refit fails, add the smallest supported recruitment layer rather than the ancestral branch. | NK-specific killing, IFNγ, XCL1→cDC1, and CXCR3 recruitment predictions; later-timepoint recruitment biology is deferred. | **Structurally removed for the updated-sampler refit; final adequacy depends on recovering held-in treated composition targets.** |

Counts in overlapping mechanisms are not additive. For example, drug-bound
checkpoint states are included in both C01 and the larger C09 checkpoint
refactor.

## Reduction evidence workflow

The full model is the immutable reference, but a large simulation screen is not
the default decision maker. First decide whether the mechanism is in paper scope
and whether its causal implementation is complete enough to defend. Then use one
nominal on/off comparison only to expose hidden dependencies before structural
deletion. Regenerate, smoke-test, and refit the reduced model with the updated
sampler. A population ablation is reserved for a genuinely unresolved decision
that hinges on pre-refit invariance; it is not required merely because a
mechanism can be zeroed.

### Evaluation set

For the nominal dependency check and, only when justified, a fixed
provenance-recorded design-space sample, evaluate:

- all 47 live calibration targets at their registered readout times;
- untreated tumor doubling and the prespecified untreated long-horizon outputs;
- GVAX versus baseline and GVAX+nivolumab versus GVAX day-21 contrasts for CD4,
  CD8, exhausted CD8, Treg, M1, and M2;
- solver failure rate and runtime.

Do not evaluate held-out clinical endpoints during model selection.

### Materiality thresholds

A zeroing/removal is provisionally immaterial when all of the following hold:

1. the median absolute target change is below 0.10 observational SD;
2. the 95th percentile absolute target change is below 0.25 observational SD;
3. no central arm contrast changes sign or changes by more than 5% on its
   natural scale;
4. untreated day-90 and day-365 tumor outputs change by less than 5%;
5. no new qualitative-test or solver failure appears.

These thresholds are optional screening rules, not a prerequisite for a
scope-driven cut and not evidence of equivalence after a structural refit. A
candidate may fail the screen and still proceed to reduced-model calibration
when the removed effect is expected to be absorbed by simpler retained biology;
the failure becomes a prespecified refit criterion.

### Refit decision

After the individually immaterial cuts and clearly redundant merges are
combined, regenerate the model, prior, pool, emulator, and fit with the updated
vpop sampler. This is the first posterior allowed to support final disposition
or manuscript claims. Keep the reduced model unless it produces a material
held-in calibration loss, destroys a prespecified treatment ordering, or
becomes numerically unstable. If it fails, add back the smallest causal layer
implicated by the ablations rather than the entire ancestral module.

Held-out endpoints are opened only after the reduced structure is frozen.

## Recommended first tranche

The first reduction branch should contain only the least controversial changes:

1. C01–C04: complete — unused drugs/modules and unsupported scenarios removed;
2. C06: complete — collapse apCAF functional duplication into one fraction-gated antigen-specific Treg contribution (C05 is complete);
3. C08: complete — absorb nominal basal costimulation and remove the extra nivolumab APC-costimulation edge;
4. C11–C12: complete — IL-6 sources and GVAX spreading amplitudes merged;
5. C13: complete — urelumab/TLA extension removed, with bulk GVAX CD8 expansion retained.

C09 and C10 should remain separate commits because they change a large
mechanistic story. C07 is retained/deferred: apCAF abundance is directly
observed, the population is biologically non-negligible, and C06 now gives it a
minimal coherent function without changing myCAF/iCAF or CAF population dynamics.

## Group-facing language

For every removal, use this formulation in the decision log and manuscript:

> The mechanism is biologically plausible but was not uniquely interrogated by
> the interventions or observables in this application. It was therefore
> excluded from the calibrated paper model and retained only as historical or
> extension provenance.

This register assigns the burden of proof to inclusion in an inferential model,
without asserting that excluded biology is unimportant in PDAC generally.

# Primary measurement-discrepancy model

**Decision date:** 2026-08-26  
**Status:** Frozen primary design, agreed before implementation in Maple or
vpop and before refitting the PDAC application.

This note records the statistical decision separately from the measurement-
context vocabulary in
[`measurement-context-schema-audit-2026-08-25.md`](measurement-context-schema-audit-2026-08-25.md).
The schema may record more factual detail than the primary statistical model
uses. Recording a measurement feature does not by itself justify assigning that
feature a discrepancy effect.

## Primary assumption

The primary model assumes that measurement protocols may systematically shift
the reported level of a quantity, but do not independently stretch or compress
between-patient differences on the internal readout channel.

This is a deliberate identifiability choice for the present corpus. The
literature targets are heterogeneous and mostly unpaired: the same patients and
biological quantity are generally not measured under multiple protocols. Such
data provide little direct information for separating biological population
width from protocol-specific rescaling of patient differences.

## Retained model

Biological between-patient variability remains

\[
\log \omega_j = \log \omega_{0j} + s + u_j,
\qquad \sum_j u_j=0.
\]

Here \(s\) changes the overall level of biological heterogeneity and \(u_j\)
describes the relative width pattern across mechanistic parameters. The
zero-sum constraint prevents the relative-width terms from hiding a second
global-width parameter.

For target \(t\) from publication \(d(t)\), the corrected patient-level readout
on its internal channel is

\[
\widetilde u_{it}=u_{it}+\gamma_t+\eta_{d(t)}.
\]

The internal channel is logarithmic for positive readouts and logit for
fractions. Consequently, \(\gamma_t\) is a multiplicative correction for a
positive quantity and an odds-scale correction for a fraction. It can change a
natural-unit mean and standard deviation together, but it cannot independently
reshape the patient distribution on the internal channel.

The primary context-structured location correction is

\[
\gamma=\tau_\gamma\sum_{f\in\mathcal F_\gamma}\sqrt{w_f}X_f z_f,
\qquad z_f\sim\mathcal N(0,I),
\]

where \(X_f\) is reference-coded from a predeclared categorical measurement
field. Equivalently,

\[
\gamma\sim\mathcal N(0,K_\gamma),
\qquad
K_\gamma=\tau_\gamma^2
\sum_{f\in\mathcal F_\gamma}w_fX_fX_f^{\mathsf T}.
\]

The active fields, references, and weights are frozen as follows:

| Active field | Reference level | Weight |
|---|---|---:|
| `assay_modality` | `mihc` | \(1/3\) |
| `specimen_material` | `tissue_section` | \(1/3\) |
| `preservation` | `ffpe` | \(1/3\) |

For the PDAC application, the fixed overall scale is
\(\tau_\gamma=0.29\) on the internal log/logit channel. This is an explicit
continuity prior from the retired additive location correction, not an estimate
from the measurement literature or from the new fit. A target differing from
all three references therefore has correction SD 0.29 (a 1.34-fold or odds
shift per SD), while a target differing in one field has SD
\(0.29/\sqrt{3}=0.167\) (1.18-fold or odds shift per SD). The pinned
\(\gamma=0\) comparison and prior-scale sensitivity remain required because the
current corpus cannot identify this scale independently of the biological
population centers.

Thus \(\mathcal F_\gamma\) contains exactly these three fields and
\(\sum_f w_f=1\). The weights allocate one fixed *prior variance* budget; they
are not likelihood weights and do not change how strongly a target counts as
evidence. A target departing from the references in one, two, or three active
fields has context-correction variance \(\tau_\gamma^2/3\),
\(2\tau_\gamma^2/3\), or \(\tau_\gamma^2\), respectively. A target at all three
reference levels has no \(\gamma\) contribution, although its publication
uncertainty remains represented by \(\eta_d\).

Within an active field, all modeled non-reference levels are exchangeable a
priori. Each has an independent, zero-mean Gaussian effect with the same
field-specific variance \(\tau_\gamma^2/3\). This asserts equal prior
root-mean-square departure from the field's reference, not equal realized
corrections or biological equivalence among levels. Two distinct non-reference
levels therefore differ with prior standard deviation
\(\tau_\gamma\sqrt{2/3}\) through that field. Level-specific distances or
ordered similarities are not introduced without paired measurements that can
justify them; a predeclared alternative is a sensitivity analysis.

The number of enum levels does not divide a field's weight. Each target occupies
at most one level of a field, so adding another allowed assay category neither
widens an existing target's prior nor shrinks existing level effects.

Each active-field effect is global across the corpus: targets with the same
modeled non-reference level share that field contribution without further
partitioning by specimen compartment, analyte pool, quantity kind, study, or
any other recorded field. This is a deliberately lean main-effects model.
`specimen_compartment` and `analyte_pool` remain factual metadata but are
inactive in the primary discrepancy model.

For fitting, concatenate the explicitly weighted reference-coded columns,

\[
X_\gamma=
\left[\sqrt{w_1}X_1\mid\cdots\mid\sqrt{w_F}X_F\right],
\qquad
\gamma=\tau_\gamma X_\gamma\alpha_\gamma,
\qquad
\alpha_\gamma\sim\mathcal N(0,I).
\]

This direct representation is the primary computational parameterization.
Do not replace it preemptively with an eigendecomposition or another rotated
factor of \(K_\gamma\). The covariance remains a derived audit quantity,
\(K_\gamma=\tau_\gamma^2X_\gamma X_\gamma^{\mathsf T}\).

The publication effect remains

\[
\eta_d\sim\mathcal N(0,\tau_\eta^2),
\]

with a small fixed nonzero \(\tau_\eta\). It is marginalized into the joint row
covariance rather than sampled as another fitted target correction. It
represents unstructured uncertainty shared by targets from one publication; it
is not an estimated assay effect.

## Terms not included in the primary model

### No scale correction \(\kappa\)

Set \(\kappa_t=1\) for every target. A scale correction and the global
biological-width parameter can have nearly the same local effect:

\[
\log(\text{reported width}_t)
\approx \text{constant}_t+s+\log\kappa_t.
\]

The previous reference coding removed an explicit corpus-wide \(\kappa\)
intercept, but every target still had a private scale-correction direction.
Allocation between \(s\) and those corrections would therefore have been
substantially prior-driven. Removing \(\kappa\) also removes its pivot and the
entire scale-discrepancy hierarchy.

### No target-specific discrepancy \(\epsilon_t\)

Do not include

\[
\epsilon_t\sim\mathcal N(0,\tau_{\mathrm{target}}^2)
\]

in the primary location model. Its intended role was to cover protocol details
not represented by the categorical fields and to prevent complete pooling of
targets with identical recorded context. In this corpus, however, it would
give every target a private correction, weaken the reference anchors, and let
unexplained target failures disappear into a catch-all term.

An unexplained target-specific mismatch should remain visible in posterior
predictive checks. A small target-specific term may be considered later as a
predeclared sensitivity analysis, not added automatically as insurance.

## Why \(s\) and \(u\) remain

Removing \(s\) while retaining centered \(u\) would fix the geometric-average
population width at its elicited value: the data could make one parameter wider
only by making others narrower. Removing the centering and asking \(u\) to
represent both effects would merely hide the global-width direction in the
average of the \(u_j\). The explicit \(s+u\) decomposition is therefore the
leaner and more interpretable biological-width model.

## Interpretation limits

The context effects are a prior-sharing construction. They say that targets
measured in similar ways are expected *a priori* to have similar location
corrections. The corpus generally cannot identify a protocol field as the
physical cause of a discrepancy, and the manuscript must not describe these
terms as learned causal assay biases.

Location discrepancy remains partially confounded with biological population
centers. Species corrections and explicitly declared assay-conversion factors
may also overlap with a location correction. Those terms require their own
scientific justification and identifiability audit; simplifying the general
measurement model does not identify them automatically.

## Guardrails for the context model

1. Preserve the complete enum vocabulary as factual metadata, but activate only
   `assay_modality`, `specimen_material`, and `preservation` in the primary
   discrepancy model.
2. Keep their reference levels and equal weights fixed before fitting. The PDAC
   application fixes \(\tau_\gamma=0.29\) as the documented continuity prior
   above; changing it is a predeclared sensitivity analysis, not fit tuning.
3. Keep the weights summing to one so recording or activating additional fields
   in a sensitivity analysis cannot silently increase the total prior variance.
4. Do not infer effects for `unknown` or `not_applicable`. A sentinel in an
   active field contributes zero for that field and never creates a shared or
   target-private coefficient. Flag `unknown` active-field values during the
   pre-fit audit rather than adding uncertainty automatically.
5. Check the observed design matrix for a constant or nearly constant direction
   assembled from non-reference columns. Reference coding alone does not
   guarantee that the realized corpus lacks such a direction.
6. Treat a singleton category as a regularized context effect only when the
   category itself is scientifically justified. Do not add categories merely
   to explain one target.

## Primary comparisons and diagnostics

The primary analysis should compare:

1. no general measurement discrepancy, \(\gamma=0\);
2. the predeclared context-structured \(\gamma\) model;
3. sensitivity to the overall \(\gamma\) prior scale and scientifically
   reasonable reference choices.

Posterior predictive checks should report target-level and study-level
failures rather than only an aggregate fit measure. The population/discrepancy
diagnostic should directly compare the prior-standardized row effect of \(s\),

\[
V^{-1/2}\frac{\partial\tau}{\partial s}\tau_s,
\]

with the row-effect space of the retained location discrepancy. Although the
direct \(s\)-versus-\(\kappa\) competition is removed, this check documents any
remaining indirect population/discrepancy confounding.

## Criteria for reconsidering excluded terms

Consider a \(\kappa\) extension only if all of the following hold:

- posterior predictive checks show persistent width failures;
- the failures align with predeclared measurement context rather than isolated
  targets;
- plausible movements in \(s\) and \(u\) cannot reproduce them;
- local identifiability diagnostics show that the proposed \(\kappa\) direction
  is meaningfully distinguishable from biological-width directions; and
- preferably, paired or bridging measurements provide direct information about
  protocol-specific compression or expansion.

Consider a small \(\epsilon_\gamma\) sensitivity model only if unexplained
target-specific heterogeneity remains after source review, observable review,
the study effect, and the context-structured model. Its effect on biological
inference must be reported explicitly.

## Order of work

1. Reconcile the manuscript and supplement to the frozen active fields, equal
   allocation, and exchangeable-level assumption.
2. Update Maple and migrate only active targets.
3. Audit the realized, pre-fit design: which targets share each main effect,
   singleton levels, redundant columns, reference support, rank of
   \(X_\gamma\), and any exact or near-constant direction in its column space.
   This audit may expose a schema or coding error but must not alter, center,
   rotate, drop, or tune fields or weights to improve fit.
4. Implement the model and dedicated aliasing diagnostics in vpop.
5. Refit and evaluate the predeclared no-discrepancy and sensitivity analyses.

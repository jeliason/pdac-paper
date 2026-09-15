# Excluded submodel evidence

These extraction records are retained as scientific provenance. They do not
constrain the active prior. Exclusion can reflect removed model scope, a
mismatch between the measured and modeled quantity, or reuse of calibration
evidence; it does not imply that the source study is invalid.

The table summarizes the historical decisions. Numerical experiments, former
parameter values, and module reactivation history remain in Git history. The
YAML records retain source identifiers, extracted values, and assumptions.

## Reasons for exclusion

Filenames below omit the common `_PDAC_deriv001.yaml` suffix unless specified.

| Record or group | Reason |
| --- | --- |
| NK/XCL1/CXCL9/CXCR3 records | The corresponding C14 recruitment modules were removed in August 2026. Earlier reactivations are historical. |
| `c13_urelumab/`, `cd137_division_dose_response` | Removed C13 treatment scope; the older division-destiny target also used a retired parameter. |
| `VEGF_norm_50` | Inactive vascular-normalization mechanism. |
| `TGFb_50` | The generic parameter was replaced by context-specific thresholds. |
| `CXCL13_50_TLA` | B-cell chemotaxis against measured CXCL13 is not the model's phenomenological niche-formation threshold. |
| `CXCL9_50_Trec` | Real-concentration chemotaxis data did not match the model's effective chemokine scale; the module was subsequently removed. |
| `APC0_cDC1_T`, `APC0_cDC2_T` | Realized tissue density was equated with a recruitment-target parameter, omitting migration and maturation losses. Tissue densities are represented in the whole-model corpus. |
| `k_C1_growth_kim2017`, `k_C1_growth_intrinsic` | Cell-line and organoid proliferation measure intrinsic growth, whereas the parameter represents effective in-vivo tumor growth. |
| `k_C1_growth` | Reuses Ahn 2017 doubling-time evidence already scored by the clinical-progression likelihood. It must not inform both the prior and that calibration row. |
| `q_CD8_T_in` | Mouse melanoma OT1-transfer kinetics did not translate adequately to human PDAC trafficking. |
| `k_M1_pol_PDAC_deriv002.yaml` | The strict iNOS/CD163 marker definition was incompatible with the broader macrophage panels used for calibration. |
| `p1_50` | Transgenic 2C-TCR cytolysis against a strong agonist was not representative of endogenous PDAC TCR sensitivity. |
| `f_stroma_max_torphy2018` | Stromal area includes extracellular matrix and other cells; it cannot directly identify a CAF-to-cancer cell-count ratio. |
| `K_C_exh` | Viral inoculum in pfu does not identify tumor burden in cells; the observed dose-response slope also differed from the model's fixed Hill slope. |
| `EC50_P1_mature` | Bulk ovalbumin dose in culture is not the modeled free-antigen concentration in the injection depot. |

Other archived candidates, including `NO_50_Teff` and `rho_Treg_max`, retain
their extraction assumptions in their YAML records. Their presence here does
not establish an active parameter prior or a recommendation to reuse them.

## Reuse

Reassess model scope, units, quantity definitions, and overlap with the clinical
corpus before promoting a record. Reintroduction may require a new observation
model or independent translation data; moving a file alone is insufficient.
The current submodel preparation entry point is
[`scripts/regen_submodel_priors.py`](../../../scripts/regen_submodel_priors.py).
See the root [submodel-prior instructions](../../../README.md#submodel-prior-fitting)
for regeneration. Historical source exclusions must be reviewed before refitting.

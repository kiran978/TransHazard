# R6I — Manuscript results and interpretation

**Status: exploratory, not validated.** No new fitting, label release or independent approval in R6I.

## Data and endpoint flow

| Stage | Count |
|---|---:|
| Canonical candidate pairs | 47 |
| Exact numerical pairs | 40 |
| Censored pairs | 7 |
| Point-test candidates | 29 |
| Structure-complete point-test pairs | 27 |
| EC50 modelled pairs | 21 |
| Other reported LC50 pairs | 4 |
| Yuan mortality LC50 pairs | 2 |
| Approved labels | 0 |

The 47-pair register includes 40 exact and seven censored pairs. Of the 29 provisional point-test pairs, two lack resolved product graphs (BIX-01 and BIX-02). Twenty-one EC50 pairs and six LC50 pairs have reference graphs. LC50 strata were not modelled because only four reported LC50 pairs (two groups) and two Yuan mortality pairs (one group) were available. No released labels. The archived graph registry is not authentication of tested material.

## Model comparison on the same original 21 pairs

All values below are from the user’s Windows R6H console (RDKit 2026.09.2, scikit-learn 1.7.2); individual local OOF files have not yet been checked in this session. Archived predictions were independently recomputed in a separate environment. Do not mix model metrics across environments. The training sets and grouping components can change when new pairs enter; this is a fixed evaluation-cohort sensitivity analysis, not identical folds or external validation.

### study+connectivity

| Model | 21 pairs MAE / RMSE | 22 pairs MAE / RMSE | 24 pairs MAE / RMSE |
|---|---:|---:|---:|
| Group-median baseline | 0.7142 / 0.9883 | 0.7957 / 1.0916 | 0.8161 / 1.1173 |
| Random forest QSAR | 0.6846 / 0.9986 | 0.7586 / 1.0947 | 0.7106 / 1.0793 |
| Read-across | 0.6264 / 0.8061 | 0.6369 / 0.8890 | 0.7872 / 1.1184 |
| Cross-fitted q-RASAR-style ridge | 0.6722 / 0.9606 | 0.8486 / 1.0619 | 0.7330 / 1.0689 |

### study+connectivity+scaffold

| Model | 21 pairs MAE / RMSE | 22 pairs MAE / RMSE | 24 pairs MAE / RMSE |
|---|---:|---:|---:|
| Group-median baseline | 0.7138 / 0.9877 | 0.7112 / 0.9868 | 0.7098 / 0.9902 |
| Random forest QSAR | 0.6371 / 0.9096 | 0.6494 / 0.9403 | 0.5918 / 0.8754 |
| Read-across | 0.7398 / 0.9517 | 0.7155 / 0.9369 | 0.7446 / 0.9570 |
| Cross-fitted q-RASAR-style ridge | 0.6390 / 0.8880 | 0.6153 / 0.8634 | 0.5925 / 0.8385 |

## Coverage and expansion

| Dataset | Study/connectivity groups (full cohort) | Scaffold groups (full cohort) | Mean max similarity (original 21, study split) | Max similarity | Fraction ≥0.50 |
|---|---:|---:|---:|---:|---:|
| 21 | 6 | 4 | 0.1663 | 0.3250 | 0% |
| 22 | 7 | 4 | 0.1891 | 0.4157 | 0% |
| 24 | 7 | 4 | 0.1931 | 0.4157 | 0% |

Coverage values above are from the archived OOF audit (RDKit 2025.09.4, scikit-learn 1.8.0); verify against the local files before freezing a single-environment manuscript. Scaffold-aware original-cohort coverage was unchanged (mean 0.1172, max 0.1499). The cutoff 0.50 is a heuristic diagnostic, not a calibrated domain.

R6H.1 added one primary-abstract parathion/paraoxon comparison and two secondary regulatory diuron-product transcriptions. The latter were grouped conservatively with an existing program and must remain sensitivity-only; an original corrigendum remains uninspected. R6H.2 screened 18 comparisons (13 censored, four exact cross-study, one stereo representation HOLD); none met the round’s matched exact intake criteria. The two aldicarb candidate graphs had maximum pair similarity 0.185249 in 134 repeated comparisons across overlapping reference sets. This is a structural diagnostic, not OOF model performance.

## Results narrative for manuscript

The exploratory analysis included 21 provisional 48-h reported EC50 parent–transformation-product pairs. Under leave-one-component-out study/connectivity grouping, read-across yielded MAE and RMSE of 0.6264 and 0.8061 log10 molar potency-ratio units, respectively, compared with 0.7142 and 0.9883 for the group-median baseline. Under the more restrictive scaffold grouping, random forest had the lowest MAE (0.6371), while the q-RASAR-style ridge yielded the lowest RMSE (0.8880). Model ranking therefore depended on the grouping strategy. The primary-abstract and secondary-source additions did not lower the study/connectivity MAE of any of the four models on the original 21-pair evaluation cohort. Under scaffold grouping, the secondary sensitivity analysis decreased random-forest and q-RASAR-style errors, but these improvements were conditional on the grouping and evidence tier. No held-out original pair reached the diagnostic similarity cutoff of 0.50 in any of the three archived experiments. Taken together, the results support a feasibility and reliability stress test rather than a validated prospective prediction model.

## Methods notes for integration

Use log10(parent molar concentration/product molar concentration), so a positive value denotes a more potent transformation product. For equal mass units, add log10(MW_product/MW_parent) to log10(parent mass concentration/product mass concentration). Keep author-reported EC50 and LC50 strata separate; do not imply every EC50 is independently verified immobilization. Fixed models: group median of group medians; group-weighted RF (300 trees, max depth 3, min leaf 2, max features 0.7); read-across (up to three groups, one highest-similarity neighbor per group, similarity weighting); ridge alpha 10 on descriptors, differences, within-pair and cross-fitted read-across features. Pair similarity is mean corresponding parent/product non-chiral Morgan Tanimoto (radius 2, 2048 bits). Grouping merges shared chemical connectivity and study-program blocks; stricter grouping also merges shared nonempty Murcko scaffolds. Outer split membership checked; internal cross-fit design documented in archived code. No prospective external validation, no hyperparameter selection in R6I.

## Claims and limitations

- Retain as main result: original cohort, reported endpoint, provisional structures and evidence. Do not call all pairs independently verified or guideline compliant.
- Retain sensitivity: fixed 21-pair comparison of 22/24-pair fitted datasets; 24 is not an approved primary dataset.
- Limitations: small sample size, six/four connected groups, 10 of 21 pairs from Iwafune, unresolved source/assay identity, no established domain, non-chiral representations, unavailable raw controls, uninspected diuron correction.
- Do not claim novelty of individual chemical transformations, statistically significant superiority, successful prospective prediction, a validated regulatory QSAR, or approval by independent reviewer.
- No manuscript file has been edited in R6I. The latest manuscript must be supplied for actual revision. Before public upload, redact private reviewer materials and inspect source sharing permissions.

## Provenance

Source files: archived_source/results (three original output directories plus fixed-cohort comparison), archived_audit (recomputed metrics and split checks), Windows_console_metrics.csv (user console transcription), R6H1_new_evidence.csv and R6H2_Evidence_Register.csv (source URLs and limitations). The R6H2 search was targeted, not systematic. No additional source recovery occurred in this stage.

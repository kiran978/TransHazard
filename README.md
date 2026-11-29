# TransHazard

Reliability-aware QSAR and quantitative read-across of aquatic toxicity shifts in chemical transformation products.

## Current scientific snapshot (R6Iâ€“R6K)
The manuscript-facing analysis uses a frozen exploratory archive: 47 canonical comparisons, 29 point-test candidates, 27 structure-complete pairs, and three overlapping EC50 cohorts (21 baseline, 22 primary-abstract expansion, 24 secondary sensitivity). Grouped out-of-fold evaluation compares group median, random forest, read-across and cross-fitted q-RASAR. The archived audit passed for 976 prediction records, 244 split records and 48 metric records (repeated modelling scenarios, not independent observations).

**Scientific status:** exploratory; zero independently approved labels; prospective predictive use is not established. The 0.50 pair-similarity threshold is a diagnostic, not a validated applicability domain. Windows console metrics are a separate environment and are not the basis of the manuscript figures.

## Important sign convention
Current R6 analyses use `log10(C_parent,molar / C_product,molar)`: positive means the transformation product is more potent by the reported assay point estimate. The historical pipeline below uses the opposite convention. Do not mix its outputs with the current results.

## Current release staging
- [Frozen audit status](final_release/summary/R6I_STATUS.json)
- [Baseline metrics from the archived out-of-fold audit](final_release/summary/baseline_metrics.csv)
- [Release intake and inventory policy](final_release/README.md)

The [final reproducibility payload](final_release/README.md) contains frozen results, source scripts, supplementary tables, eight final figures and SHA-256 checksums. The payload hashes and archived scientific audit passed locally. Remote integrity should be checked before tagging or depositing to Zenodo.

## Historical development snapshot
The original README is preserved in [docs/LEGACY_README.md](docs/LEGACY_README.md). Existing data, blank review forms, code, tests and validation protocol are retained for traceability. The historical guarded training CLI is distinct from the final exploratory analysis. Historical candidate files are not the final modelling dataset.

## Data rights
Do not redistribute source publications or licensed supplements without permission, confidential reviewer records, personal information or credentials. Keep provisional evidence and eligibility flags intact.

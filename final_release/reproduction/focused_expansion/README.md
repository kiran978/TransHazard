# TransHazard R6H.2 — Focused expansion, scientific stop decision

**EXPLORATORY — NOT VALIDATED. No reviewer decisions or scientific releases changed.**

## Scope and result

A targeted literature search (not a systematic review) produced 18 candidate comparisons with numbers or bounds: 4 exact cross-study comparisons, 13 censored comparisons, and 1 same-study stereoisomer comparison that the existing non-chiral model cannot represent distinctly. No new matched exact point pair met this round's conservative intake rule. Existing historical cross-study records were not retrospectively reclassified. The original 21 EC50 pairs and the prior 22/24-pair expansion experiments remain unchanged. The original targets of 30–50 pairs and at least 10 independent groups were not reached. No model was refitted.

### Source details

- EPA aldicarb assessment (2015), printed p. 80: 410, 696 and 280 ppb for parent, sulfoxide and sulfone respectively. The three records come from distinct studies. An alternative parent value of 583 ppb was not substituted. Text extraction checked; page image access failed.
- APVMA chlorantraniliprole public release summary, pp. 43–44: two exact metabolite values and three lower bounds, from separate regulatory tests. These are not newly matched assays.
- Difenoconazole manuscript, DOI 10.1016/j.jhazmat.2021.126303, section 3.7: four individual transformation products with EC50 >10 mg/L. Parent described in range 1–10 mg/L; neither endpoint imputed. PDF text accessible; screenshot failed.
- Day and Maguire report (1989), Table 1, PDF pages 17–18: both parent estimates and isomer 3 estimates retained in reported order; no arbitrary pairing or averaging of replicate estimates. Other environmental isomers and four breakdown products are censored. Original page images checked. This is a representation limitation for the existing non-chiral features; no stereo-specific model was fitted.
- Previous Neuwoehner diuron sensitivity records remain secondary transcriptions; the original article lists a corrigendum (Aquatic Toxicology 100(4):377, DOI 10.1016/j.aquatox.2010.08.009). The corrected content has not been inspected; do not promote the secondary experiment to primary evidence or a final model.

## Reproduction (Windows PowerShell)

From the extracted package folder run:

```powershell
py -3.10 .\run_r6h2_diagnostic.py
Get-Content .\R6H2_STATUS.json -Raw
```

Needs pandas and RDKit; no network or additional installation if the earlier pipeline ran. The diagnostic is structure-only and does not read toxicity values for modelling. It compares two aldicarb candidate pairs to 21, 22 and 24 frozen reference pairs, excluding shared connectivity if present. It uses the same pair similarity as the existing model (mean of parent and product Morgan Tanimoto; radius 2, 2048 bits, non-chiral). These provisional name-derived graphs do not authenticate tested material. The comparison is not an out-of-fold prediction, a model applicability-domain test or proof of independent assays. 134 comparisons are repeated across three overlapping reference sets, not 134 independent observations. Max similarity 0.185249, zero comparisons >=0.50. No conclusions about other screened compounds' graph similarities can be drawn.

Archived comparison CSV is copied from the earlier container run, not the user's Windows results; preserve the user's separately supplied Windows numbers for final manuscript reporting. The three snapshots are from archived runs and do not contain model targets. All new comparisons are evidence-only, and the prior models are unchanged.

## Next action

Close the bounded expansion round; use existing modelling and sensitivity results to finish the manuscript. If additional primary matched exact pairs later become available, they can be evaluated in a separate prospective extension. No claim of validated prospective prediction or successful model improvement.

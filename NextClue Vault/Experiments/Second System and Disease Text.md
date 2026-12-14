---
tags: [experiment]
---
# Second System and Disease Text

2026-12-13. Goals:
- ways for the questions to lead to the right answer
- a bigger question pool if needed
- other systems alongside the Bayesian one
- more checks
- a test of whether more data about the disease itself helps confirm the diagnosis
- `freq_shrink` on by default

Clean design (`--matchmaker split`), dev split only, history on, `cost_slack` 0, 15 questions. Tuning: 60 patients, seed 31. Confirmation: 145 patients, seed 21. `freq_shrink` 5 is now the default ([[Making Questions Help]]), so it's in every arm.

## What was added (all off by default)
- **Second system, `sim_weight`**: Resnik best-match similarity between the "yes" symptoms and each disease (Phenomizer-style). Information content is −log(share of diseases with the term). The gene score becomes log P + w × similarity. Code: `Belief.unit_similarity`, `gene_similarity`, `gene_scores` in `model.py`.
- **Disease text, `text_annotations`**: `nextclue/textmine.py` finds HPO names and exact synonyms (41,338 phrases, depth ≥ 3) in the local Mondo disease definitions (`data/disease_info.pkl`). It matches the longest phrase first and skips negations ("without seizures"). That adds 26,945 terms over 7,280 diseases, at `text_freq` 0.4. It takes 6 s. Terms a disease already has (or implies) are skipped. Local data only.
- **Bigger question pool**: `question_pool_units` 75, `candidate_questions` 600 (were 25 / 300).
- **Agreement check**: each step logs `sim_top`, the similarity-only top gene. "Confirmed" = confident (≥ 0.5) and `sim_top` equals the top gene. `scripts/question_metrics.py` prints its coverage and precision.

## Tuning (60 patients, top-1 / top-3 / top-10 after 15 q)
| Arm | Top-1 | Top-3 | Top-10 | Precision confident | Precision confident + agree |
|---|---|---|---|---|---|
| Baseline (`freq_shrink` 5) | 53.3 | 68.3 | 81.7 | 56.1 | 65.0 |
| Bigger pool | 53.3 | 66.7 | 81.7 | 56.8 | 66.7 |
| Similarity 0.5 | 50.0 | 71.7 | 85.0 | 56.1 | 56.5 |
| Similarity 1 | 48.3 | 73.3 | 85.0 | 56.1 | 56.5 |
| **Disease text** | **55.0** | 68.3 | 80.0 | 61.9 | **69.2** |
| Orphanet links (`gene_links` all) | 50.0 | 68.3 | 81.7 | 61.3 | 70.0 |
| Text + Orphanet | 41.7 | 63.3 | 81.7 | 59.4 | 66.7 |

The rebuilt baseline matched the earlier `freq_shrink` 5 run row for row, which confirms the `knowledge.pkl` rebuild.

## Confirmation (145 patients, paired vs `freq_shrink` 5 alone)
| | Top-1 | Top-3 | Top-10 | Confident (precision) | Confident + agree (precision) |
|---|---|---|---|---|---|
| Start, text | 39.3 | 57.2 | 80.0 | 26.9% (59.0) | 16.6% (**75.0**) |
| 15 q, `freq_shrink` 5 | 42.8 | 61.4 | 79.3 | 64.8% (46.8) | – |
| 15 q, + text | 44.8 (+2.1 [−2.8, +6.9]) | 64.8 | 82.1 | 68.3% (49.5) | 38.6% (**62.5**) |
| 15 q, + text + similarity 1 | 44.1 (+1.4 [−3.4, +6.9]) | 63.4 | 80.7 | 68.3% (49.5) | 40.0% (62.1) |

Files: `results/final/q_text_split.csv`, `q_textsim_split.csv`, `q_fs5_split.csv`.

## Verdict
- **No accuracy gain is significant**, so defaults stay off. Disease text is the best of them (+2.1 top-1, +3.4 top-3, +2.8 top-10).
- **The similarity ranking alone is weak** (about 31% top-1), so blending it in doesn't help. As an independent **check** it's useful, though: when both systems agree, the confident call is right 62.5% instead of 49.5% (75% at the first visit). That's the best "confirm the diagnosis" signal found so far.
- The bigger question pool changes nothing. The good questions were already in the top 25 explanations.
- Orphanet's extra gene links don't help questions. With text, they hurt (both add terms the simulator doesn't reflect).
## Online disease data: Orphanet (2026-12-14)
Downloaded from orphadata.com (CC BY 4.0) into `data/orphanet/`:
- `en_product4.xml` (45.7 MB): clinical signs with frequency classes
- `en_product9_prev.xml` (15.4 MB): prevalence classes

Code: `nextclue/orphanet.py`.

**How the data was used.** HPO's own ORPHA: annotations already come from the clinical-signs file. So the new information is copying Orphanet's profile onto the OMIM entry for the same disease.
- **`orphanet_signs`**: copies Orphanet's symptoms onto the matching OMIM entry, using Mondo exact matches. That's 60,418 terms; 2,132 diseases gained terms.
- **Frequency classes** become: Obligate / Very frequent 0.9, Frequent 0.55, Occasional 0.17, Very rare 0.025.
- **`prevalence_weight` w**: the prior is multiplied by (prevalence / median)^w. Prevalence comes from the class midpoints, per million. 5,684 diseases have a figure; the median is the "<1 / 1,000,000" class.

| Arm (60 patients) | Top-1 start → 15 q | Top-3 at 15 q | Top-10 at 15 q | Precision confident |
|---|---|---|---|---|
| Baseline | 43.3 → 53.3 | 68.3 | 81.7 | 56.1 |
| Orphanet signs | 40.0 → 45.0 | 63.3 | 80.0 | 45.9 |
| Prevalence 0.25 | 43.3 → 41.7 | 63.3 | 81.7 | 48.6 |
| Prevalence 0.5 | 36.7 → 50.0 | 61.7 | 78.3 | 60.0 |
| Signs + prevalence 0.25 | 38.3 → 48.3 | 70.0 | 83.3 | 48.6 |
| Signs + disease text | 40.0 → 45.0 | 65.0 | 85.0 | 47.2 |

**Verdict: no gain.** None beat the baseline, so none was run on 145 patients, and all stay off.
- **Likely reasons for the signs:**
  - Orphanet marks many features "very frequent" (0.9). That brings back the over-confident "no" penalty that frequency shrinkage fixed.
  - Profiles copied onto OMIM entries also blur sister diseases that share one Orphanet group.
- **Prevalence:** every benchmark patient has a rare published disease, so a prior favouring more prevalent diseases can only hurt here. With real clinic patients it might help.
- **Caveat:** Orphanet data can't be removed paper by paper, so any gain would also have been partly a leak.

Related: [[Making Questions Help]], [[Question Picker]], [[Knowledge Base]], [[Config Values]], [[Matched-Patient Leak and Add-ons]]

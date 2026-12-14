---
tags: [experiment]
---
# Making Questions Help

2026-12-13. Hypothesis: questions should help, because the model can confirm the diagnosis from what is expected. The task: try different ways to use the questions, in the clean design ([[Matched-Patient Leak and Add-ons]]: `--matchmaker split`). Dev split only, paired seeds, test split untouched. Tuning: 60 patients, seed 31. Confirmation: 145 patients, seed 21. History on, `cost_slack` 0, 15 questions. Metrics: `scripts/question_metrics.py` (top-1/3/10, median rank, precision when confident ≥ 0.5).

## 1. Diagnosis: what pushed the true gene down
From the clean 145-patient run:
- **Almost every answer is simulated:** 2,050 of 2,175. Only 125 come from the patient's own record. Of the simulated answers, 1,575 are "no".
- **The worst damage hits diseases with the richest profiles:** top-10 falls from 94% to 66%. So thin knowledge isn't the cause.
- **Calibration check:** HPO frequency vs how often other patients with the disease actually have the feature (`phenotype.hpoa` vs Phenopacket Store), counting only patients whose record says yes or no:

| Annotated frequency | Observed P(yes) | Pairs |
|---|---|---|
| ~0.2 | 0.23 | 49k |
| ~0.5 | 0.51 | 27k |
| ~0.8 | 0.79 | 18k |
| ~1.0 | **0.76** | **198k** |
| none (`default_freq` 0.6) | 0.62 | 58k |

- **The culprit is frequency 1.0.** Most of those annotations are counts like "1/1" or "2/2" from single case reports. The model treats the feature as obligatory, so one "no" costs the disease about 6.5×. A few "no" answers to such features can knock the true disease out.

## 2. What was tried (60 patients, 15 questions)
| Variant | Top-1 | Top-3 | Top-10 | Median rank | Precision when confident |
|---|---|---|---|---|---|
| Baseline (start → 15 q) | 45.0 → 45.0% | 61.7 → 61.7% | 83.3 → 80.0% | 2 → 2 | 70 → 53% |
| Fairer simulator: unmentioned = "unknown" (`--unmentioned-weight 0`) | 36.7% | 55.0% | 83.3% | 2.5 | 55% |
| **Confirmation mode** (`picker` confirm): the leaders' most characteristic features | 48.3% | 58.3% | 71.7% | 2 | **69%** |
| Hybrid (most informative among the leaders' features) | 40.0% | 60.0% | 78.3% | 2 | 46% |
| Softer asked "no" (`asked_false_negative` 0.4) | 45.0% | 65.0% | 70.0% | 2 | 48% |
| Stronger asked "yes" (`asked_false_positive` 0.002, a LIRICAL-strength yes) | 38.3% | 50.0% | 65.0% | 3.5 | 45% |
| Cap on "no" evidence (`no_evidence_cap` 2 nats) | 35.0% | 60.0% | 81.7% | 2.5 | 29% |
| Unmentioned = unknown + confirm | 40.0% | 56.7% | 80.0% | 2 | 63% |
| Unmentioned = unknown + hybrid | 40.0% | 58.3% | 83.3% | 2.5 | 58% |
| **Frequency shrinkage** `freq_shrink` 2 | 45.0% | 55.0% | 81.7% | 2 | 54% |
| **`freq_shrink` 5** | **53.3%** | **68.3%** | 81.7% | **1** | 56% |
| `freq_shrink` 10 | 50.0% | 66.7% | 78.3% | 1.5 | 49% |
| `freq_shrink` 2 + confirm | 45.0% | 60.0% | 73.3% | 2 | 69% |
| `freq_shrink` 2 + unmentioned = unknown | 43.3% | 61.7% | 81.7% | 2 | 63% |

- **Frequency shrinkage** (`freq_shrink` n): a count a/b becomes (a + n × 0.6)/(b + n), so 1/1 → 0.73 with n = 5. Only shrinkage turned the curve upward. It was picked at n = 5 on these 60 patients.
- **Confirmation mode** raises precision when confident (69% vs 53%) but costs top-10.
- Noise and cap tweaks don't help: they also make the model overconfident.

## 3. Confirmation on 145 patients (`freq_shrink` 5 vs baseline, paired)
`results/final/q_fs5_split.csv` vs `q_mm_split.csv`:

| | Start | 5 q | 10 q | 15 q |
|---|---|---|---|---|
| Baseline top-1 / top-3 / top-10 | 37.9 / 57.9 / 82.1% | 33.1 / 57.2 / 81.4% | 36.6 / 56.6 / 73.1% | 37.9 / 52.4 / 71.0% |
| `freq_shrink` 5 | 39.3 / 56.6 / 80.0% | 39.3 / 62.1 / 79.3% | 40.7 / 61.4 / 77.9% | **42.8 / 61.4 / 79.3%** |

Paired bootstrap (95%):

| | Top-1 | Top-3 | Top-10 |
|---|---|---|---|
| Shrink 15 q vs baseline 15 q | +4.8 [−2.8, +13.1] | **+9.0 [+0.7, +17.2]** | +8.3 [−0.7, +16.6] |
| Questions with shrink (15 q vs start) | +3.4 [−3.4, +11.0] | +4.8 [−2.1, +11.7] | −0.7 [−7.6, +6.2] |
| Questions without shrink (15 q vs start) | +0.0 [−8.3, +8.3] | −5.5 [−13.8, +2.8] | **−11.0 [−19.3, −2.8]** |

## Verdict
- **Found and fixed:** the questions were *hurting* because single-case-report counts made features look obligatory. With shrinkage they no longer hurt: top-10 is flat instead of −11, and top-3 after questions is significantly better than before (+9.0).
- **Not shown yet:** that questions *raise* top-1. +3.4 points over 15 questions, not significant on 145 patients. The 60-patient gain (+10) shrank on the larger set, as tuned results do.
- The intuition ("confirm what's expected") works only as well as the expectations. Confirmation mode gives more trustworthy confident calls, but not more correct ones.
- **Now on by default** (decided 2026-12-13): `freq_shrink` 5, `knowledge.pkl` rebuilt, website restarted. The rebuilt baseline reproduces the `freq_shrink` 5 run exactly. Follow-up: [[Second System and Disease Text]].

## Next ideas
- Learn per-disease frequencies from half A's patients for the answer model, instead of one global shrink.
- Ask about tests and imaging with high specificity (cost tiers in [[Question Picker]]).
- More patients: a pre-registered 145-patient rerun on the test split, once a final setup is chosen.

Related: [[Question Picker]], [[Simulator]], [[Knowledge Base]], [[Config Values]], [[Matched-Patient Leak and Add-ons]]

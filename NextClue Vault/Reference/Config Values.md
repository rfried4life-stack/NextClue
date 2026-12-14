---
tags: [reference]
---
# Config Values

Every tunable number, from `nextclue/config.py` (as of 2026-12-11). Tune on dev only ([[Tuning Log]]). Try a value without editing code with `--set name=value`.

## Knowledge
| Name | Value | Meaning |
|---|---|---|
| `default_freq` | 0.6 | Frequency when HPO gives none |
| `backoff_beta` | 0.5 | Credit per step when only a parent term is annotated |
| `backoff_max_steps` / `backoff_min_depth` | 3 / 2 | Limits on backing off |
| `backoff_mode` | "beta" | "ratio" = LIRICAL-style bg(term)/bg(parent) credit. Worse on dev, see [[Learning from LIRICAL]] |
| `ratio_min_depth` | 1 | "ratio" mode: the broadest parent allowed |
| `backoff_for_no` | True | False = a "no" counts only against diseases annotated with that term (worse on dev) |
| `leak` | 0.01 | Minimum chance of a symptom from another cause |
| `background_scale` | 1.0 | Per-symptom leak = max(leak, scale × average frequency) |
| `use_age` / `yes_age_floor` | True / 0.2 | Age-aware "no"; a "yes" before onset is still possible |

## Answer noise
| Name | Value |
|---|---|
| `answer_false_negative` | 0.15 |
| `answer_false_positive` | 0.02 |

## Prior over explanations
| Name | Value | Note |
|---|---|---|
| `p_unsolved` | 0.25 | |
| `p_two_causes` | 0.10 | Tuned (was 0.05) |
| `p_three_causes` | 0.05 | Tuned |
| `inheritance_mismatch` | 0.02 | Zygosity doesn't fit inheritance |
| `top_k_for_pairs` / `max_pairs` | 30 / 5000 | |
| `triple_seed_pairs` / `max_triples` | 100 / 3000 | |

## New diseases
| Name | Value | Note |
|---|---|---|
| `p_new_disease` | 0.25 | Tuned (was 0.15) |
| `expansion_factor` | 0.2 | Known gene, new disease |
| `new_disease_scale` | 2.0 | Generic profile |
| `organ_boost` / `organ_miss` | 3.0 / 0.7 | Mouse and tissue evidence |
| `matchmaker_pseudocount` | 0.5 | Tuned (was 2.0) |

## Questions
| Name | Value |
|---|---|
| `candidate_questions` | 300 |
| `p_unknown_answer` | 0.3 |
| `stop_confidence` | 0.9 |
| `max_questions` | 10 (benchmarks often use `--max-q 15`) |
| `question_pool_units` | 25 (leading explanations that supply questions) |
| `cost_weight` | 0.0 (off; gain ÷ cost^weight when on) |
| `demographic_filter` | False |
| `cost_slack` | **0.4** (2026-12-13): cheapest question within 40% of the best gain; 0 = most informative |
| `freq_shrink` | **5** (on by default since 2026-12-13; build-time): count frequencies a/b → (a + n × default_freq)/(b + n). Top-3 +9.0 after 15 q on 145 patients ([[Making Questions Help]]). Old build: `data/knowledge_noshrink.pkl` |
| `sim_weight` | 0 (off): blends Resnik best-match similarity into gene scores (log P + w × sim). 0.5 / 1 tested: no clean gain ([[Second System and Disease Text]]) |
| `orphanet_signs` | False: copy Orphanet clinical signs onto matching OMIM entries. 60 patients: 45.0 vs 53.3 top-1 at 15 q |
| `prevalence_weight` | 0 (off): prior × (Orphanet prevalence / median)^w. 0.25 / 0.5 tested: worse |
| `text_annotations` | False: add HPO terms mined from local Mondo disease definitions, at `text_freq` 0.4. +2.1 top-1 after 15 q, not significant |
| `picker` | "ig": "confirm" / "hybrid" ask about the leading `confirm_units` (3) explanations' characteristic features |
| `asked_false_negative`, `asked_false_positive` | −1 (same as recorded): separate noise for answered questions. 0.4 / 0.002 tested: no gain |
| `no_evidence_cap` | 0 (off): max nats "no" answers can put against one explanation. 2 tested: worse precision |
| `gene_links` | "mendelian": "all" adds POLYGENIC + UNKNOWN gene links (+2,675 diseases). +15.2 top-1 at the first visit, possibly partly a leak ([[More Common Diseases]]) |
| `common_weight` | 1: prior weight of the 30 common diseases (Mondo not rare + ICD-10). 3 tested: no effect (no patients have them) |
| `gene_profile_weight` | 0 (off): a new disease in a known gene borrows this fraction of the gene's known symptom probabilities. 0.5 tested: no clean gain, 4–5× slower ([[Matched-Patient Leak and Add-ons]]) |
| `constraint_known` | False: also weight known-disease units by gnomAD LOEUF constraint. Tested: no clean gain |
| `cost_slack_questions` | 0 (off): if N > 0, use `cost_slack` only for the first N questions. Tested 15/25: no gain at equal effort ([[Question System Improvements]]) |
| `demo_weight` / `demo_parts` | 0.0 (off) / sex,age,vital: weight diseases by how typical the patient's sex, age and vital status are |

## Medical history
| Name | Value | Note |
|---|---|---|
| `use_history` | False | Onset age + past problems |
| `history_parts` | both | both / onset / terms |
| `onset_mismatch` | 0.2 | Weight for diseases whose onset window doesn't fit |

See [[Question System Improvements]].

Related: [[Bayesian Model]], [[New Disease Detection]], [[Question Picker]]

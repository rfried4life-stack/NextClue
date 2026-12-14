---
tags: [experiment]
---
# Learning from LIRICAL

Can NextClue borrow LIRICAL's method to beat both tools? Tried on 2026-12-11 on the dev split. Exploratory, **not pre-registered**. Full write-up: `README.md`, "Learning from LIRICAL". Script: `scripts/lirical_ideas.py` (see [[Script Map]]).

## Setup
- The 200 dev patients from [[Head-to-Head]], symptoms only.
- LIRICAL used our own HPO data (`data_same`), so its **data** adds nothing new. Only its **method** was borrowed.
- LIRICAL's license is non-commercial, so the ideas were rebuilt from its public docs, not its code.

## What was tried
1. **LIRICAL-style partial matches** (`backoff_mode = "ratio"`, see [[Config Values]]). A broader annotated term counts in proportion to bg(term)/bg(parent). **Worse** on every arm, e.g. first visit 35.8% → 30.7% top-1.
2. **Why NextClue trails on full symptom lists.** In the 28 patients LIRICAL gets right and NextClue misses, the main cause is the **recorded-absent symptoms**: about 97 log-points against the right disease, in total.
   - Switching off back-off for "no" answers (`backoff_for_no`): worse.
   - A softer "no" (`answer_false_negative` 0.5): all recorded 58.5% → 64.5%, but after questions 74.5% → 70.5%. Not adopted.
3. **Ensemble**: log P_NextClue + w × ln10 × log10 LR_LIRICAL, with w chosen by 5-fold cross-validation.
4. **Gene background rate** (the DNA side): not tested. The [[Simulator]] picks decoy genes evenly, so it can't judge it fairly. LIRICAL's per-gene file (`background-hg38.tsv`, inside its jar) also falls under its non-commercial license.

## Results (top-1)
| Symptoms given | LIRICAL | NextClue | Ensemble | Ensemble vs LIRICAL |
|---|---|---|---|---|
| Leaky, first visit | 44.1% | 35.8% | 47.1% | +3.0 [+0.2, +6.1] |
| Leaky, after questions | 72.8% | 74.5% | 76.5% | +3.8 [+0.5, +7.2] |
| Leaky, all recorded | 70.9% | 58.5% | 70.5% | −0.4 [−2.8, +1.8] |
| **Leak-free, first visit** | 3.8% | 1.0% | 3.5% | −0.2 [−1.1, +0.8] |
| **Leak-free, all recorded** | 8.7% | 5.0% | 7.5% | −1.2 [−2.7, +0.0] |

"Leak-free" here means all 200 patients' papers were removed at once from both tools' data (5,069 annotation rows). LIRICAL used `tools/lirical/lirical-cli-2.4.2/data_leakfree`. Only the arms built from the record were used; the after-questions answers were simulated from leaky profiles. See [[Data Leaks]].

## Verdict
- **Nothing beats both tools once the leak is removed.** The ensemble's gain only exists while the patient's paper is in the data.
- **Leak-free, LIRICAL still beats NextClue** on symptoms alone (+3.7 points, interval [+0.7, +7.0]). That small, real gap is the next thing to understand. See [[Open Questions]].
- The new settings stay as options, with the old defaults, so NextClue's behavior is unchanged.

Results: `compare/dev_exam/lirical_ideas.md`, `compare/dev_leakfree/lirical_ideas.md`.

## Why LIRICAL is ahead leak-free (2026-12-12)
Scripts: `scripts/lirical_gap.py` (head-to-head with different settings and gene grouping), `scripts/leakfree_compare.py` (two question-test runs, paired). See [[Script Map]].

- **Not the cause:** scoring a gene by its best disease, or OMIM + DECIPHER only (LIRICAL's set). About 30% of true diseases have no annotations left leak-free, for both tools.
- **The cause:** NextClue caps the evidence from one matched symptom at about 25–50×, through `leak` 0.01 and `answer_false_positive` 0.02. LIRICAL rewards rare, specific matches far more. Smaller effects: `default_freq` 0.6 vs LIRICAL's 100%, and LIRICAL's proportional partial matches.
- **Head-to-head, leak-free, LIRICAL-like settings** (`default_freq` 1.0, ratio, `leak` 0.001, `answer_false_positive` 0.002): first visit 4.2% vs LIRICAL 3.8%; all recorded 6.2% vs 8.7% (top-3 14.6% vs 12.3%). Tuned on these same patients.
- **Checked on the 172 patients of the [[Leak-Free Question Test]]:**
  - DNA + all recorded: 46.5% → **56.4%** (+9.9 [+3.5, +16.3]).
  - DNA + questions: 51.7% → 52.3% (no change).
  - Symptoms after questions: 5.2% → **1.2%** (−4.1, significant).
- **Second run, only `default_freq` 1.0 + ratio:** no gain anywhere, and symptoms after questions still drop (0.6%). So the floors improve list scoring, and the other two hurt the [[Question Picker]].
- **Defaults unchanged.** The DNA-first use ([[Direction]]) sees no change. Next test: the floors alone.

Results: `results/lirical_like_questions.csv`, `results/lirical_like2_questions.csv`, `compare/dev_leakfree/lirical_gap_*.csv`.

## What LIRICAL has that NextClue lacks (2026-12-13)
| LIRICAL feature | NextClue today | Tested? |
|---|---|---|
| Symptom likelihood ratio = frequency ÷ background frequency, **no floor**, so a rare specific match can count hundreds of times | Capped at ~25–50× by `leak` 0.01 and `answer_false_positive` 0.02 | Yes, the main cause of the gap. Removing the cap helps list ranking but hurts the [[Question Picker]] |
| Unannotated frequency = 100% | `default_freq` 0.6 | Yes, no gain alone |
| Partial matches in proportion to how specific the terms are | Fixed 0.5 per step | Yes, worse |
| **Per-gene background rate** in the genotype score: genes that often carry rare variants in healthy people (e.g. TTN) need more evidence | Variant score × inheritance fit ÷ number of diseases; no gene background | **No.** The [[Simulator]] picks decoy genes evenly, so it can't be judged; its file is non-commercial |
| Built-in variant annotation (Jannovar transcripts + Exomiser's gnomAD frequencies and pathogenicity scores) | Protein effect needs VEP; gnomAD, CADD and REVEL only if already in the VCF ([[Variants and VCF]]) | No |
| Published, outside-validated benchmark and clinical use | Self-benchmarked only | n/a |

**LIRICAL's data (2026-12-13):** no patient-level clinic data and no training. Symptom knowledge is HPO, the same as NextClue's. ClinVar pathogenic variants get LR 1000. gnomAD frequencies feed a per-gene background score, e.g. MUC4 20.7 and TTN 9.5. The paper (Robinson et al., AJHG 2020) reports 92.9% top-3 on 384 published case reports with variants spiked into VCFs. Whether those papers' annotations were removed first is unchecked; see [[Data Leaks]].

NextClue has what LIRICAL lacks: questions, the age-aware "no", noisy answers, two or three causes, an "unsolved" option and new-disease detection.
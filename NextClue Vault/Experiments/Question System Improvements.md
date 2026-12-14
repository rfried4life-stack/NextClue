---
tags: [experiment]
---
# Question System Improvements

Goal (2026-12-12): raise leak-free **DNA + questions** top-1 from 51.7% to **at least 75%**, ask cheaper questions first, tailor questions to age and sex, and test whether **medical history** helps. All runs are leak-free with cohort answers ([[Leak-Free Question Test]] design), on dev genes only.

> **Correction (2026-12-13):** every accuracy gain on this page comes from a design where matched patients and simulated answers share the same published patients. In a clean design, questions add 0 top-1. The **effort** comparisons (cost tiers, `cost_slack`) still describe what gets asked, but the accuracy numbers here are inflated. See [[Matched-Patient Leak and Add-ons]].

## What was added
- **Question cost** (`nextclue/costs.py`). Each symptom gets an effort tier:

  | Tier | Meaning | Examples |
  |---|---|---|
  | 1 | Ask or look | seizures, short stature, broad forehead |
  | 3 | Basic test | blood or urine levels, ECG for heart rhythm, hearing test |
  | 10 | Specialist test or imaging | brain MRI, heart structure, kidney cysts, tumors |
  | 30 | Biopsy | muscle fiber changes, inclusion bodies |

  It comes from the HPO branch plus word lists. Of the 19,700 phenotype terms: 11,684 are tier 1, 3,835 tier 3, 4,063 tier 10 and 117 tier 30. `cost_weight` > 0 picks the question with the most information per unit of effort (gain ÷ cost^weight).
- **Demographic tailoring.**
  - `demographic_filter`: never asks about the other sex's anatomy, or about things that can't be judged yet (menopause under 35, intellectual disability under 2, and so on).
  - The wording says "your child" for anyone under 16, and the question stem matches the tier ("Does a basic test show…").
- **Medical history** (`use_history`, with `history_parts` = both / onset / terms):
  - **Onset age:** diseases whose usual onset window doesn't fit the age the symptoms began are down-weighted (`onset_mismatch` 0.2). See [[Bayesian Model]].
  - **Past problems:** recorded features whose own onset is at least 6 months before the visit are given as already-known "yes" answers. See [[Simulator]].
  - In Phenopacket Store, 5,137 of 8,926 usable cases have an onset age and 2,826 have at least one dated feature. The HPO "past medical history" branch is never used.
  - `--onset-leakfree` also removes the patient's own paper from the disease onset data.
- **Wider question pool:** `question_pool_units` (default 25) = how many leading explanations supply candidate questions.
- [[Website]]: medical history inputs, question wording and cost label, running "effort so far".

## Floors-only test (172 patients, seed 21)
Only `leak` 0.001 and `answer_false_positive` 0.002. **Hurts:** DNA + questions 51.7% → 40.1% (−11.6, significant). DNA + all recorded 46.5% → 44.2%. Symptoms + questions 5.2% → 2.3%. Kept at 0.01 / 0.02. See [[Learning from LIRICAL]].

## Tuning runs (60 patients, seed 31, DNA + questions, top-1 at the end)
Base = 15 questions, no history: **48.3%** (mean effort 39). Noisy: ±10 points.

| Change | Top-1 end | Difference | Effort |
|---|---|---|---|
| Floors lowered | 43.3% | −5.0 | 40 |
| Demographic filter | 46.7% | −1.7 | 39 |
| Cost weight 0.5 | 43.3% | −5.0 | 15 |
| Cost weight 1.0 | 43.3% | −5.0 | 15 |
| History (both) | 56.7% | +8.3 | 40 |
| History: onset age only | 45.0% | −3.3 | 39 |
| History: past problems only | 58.3% | +10.0 | 37 |
| History + cost 1.0, 30 questions | 56.7% | +8.3 | 31 |
| History + cost 1.0, 40 questions | 58.3% | +10.0 | 42 |
| History, 30 questions | 65.0% | +16.7 * | 81 |
| History, 30 questions, pool 80 | 68.3% | +20.0 * | 84 |
| History + cost 0.5, 60 questions | 61.7% | +13.3 | 74 |
| **History, 60 questions** | **75.0%** | **+26.7 *** | 160 |

\* = the interval excludes zero.

**Reading:**
- **Past problems help** (about +10). The onset-age filter alone does not.
- **More questions help most.** 75% on this set needed up to 60 questions and about 4× the effort.
- **Cheap-first costs accuracy.** At the same question count it cuts effort by about 60% but loses about 5 points. Cheap questions are less informative, so cheap-first only pays when more questions are allowed.
- **The demographic filter** barely changes accuracy. It exists to stop impossible questions, not to raise the score.

## Final check (172 patients, seed 21, `--onset-leakfree`)
DNA + questions, top-1. Base = 15 questions, no history.

| Setup | Top-1 start | Top-1 end | Top-10 end | vs base | Effort |
|---|---|---|---|---|---|
| Base | 40.7% | 50.0% | 77.9% | | 39 |
| **History, 60 questions** | 39.0% | **65.1%** | 83.1% | **+15.1 *** [+7.0, +23.3] | 155 |
| Past problems, 60 questions, pool 80 | 40.7% | 60.5% | 82.0% | +10.5 * | 158 |
| History + cost 0.5, 60 questions | 39.0% | 54.1% | 79.1% | +4.1 | 75 |

**Verdict: 75% not reached.** The best setup, history + up to 60 questions, gets **65.1%**: +15 points, significant, but at about 4× the effort. The 75% on the 60-patient tuning set was partly luck from that small sample. Cheap-first at weight 0.5 halves the effort but keeps only +4 of the gain. The defaults stay off for the benchmark; the website uses any history the user enters.

## Round 2 (2026-12-13): what each input adds, and cutting effort
Leak-free, 172 dev patients, seed 21, `--onset-leakfree`. Read off with `scripts/effort_curve.py`.

| Inputs | Top-1 | Top-10 | Effort |
|---|---|---|---|
| Symptoms + 15 questions (no genes) | 5.2% | 13.4% | 40 |
| Symptoms + history + 15 questions (no genes) | 5.2% | 17.4% | 41 |
| Genes + 3 starting symptoms | 40.7% | 84.9% | 0 |
| Genes + every recorded symptom | 45.9% | 84.9% | 0 |
| Genes + 15 questions | 50.0% | 77.9% | 39 |
| Genes + history + 15 questions | 51.7% | 81.4% | 39 |
| + demographics, 15 questions | 49.4% | 80.2% | 39 |
| + **cheapest near-best question** (`cost_slack` 0.4), 15 questions | 51.2% | 82.0% | **17** |
| Genes + history + 60 questions | **65.1%** | 83.1% | 155 |

- **Gene candidates:** the biggest input by far, about 10× top-1.
- **Questions:** +9 to +24 points, depending on the budget.
- **Medical history:** small at 15 questions (+1.7), bigger with more questions.
- **Demographics** (sex, age at visit, deceased; learned from other papers' patients): +2.3 before any question (significant), none after. Off.
- **Ethnicity:** **not testable.** It only affects variant-frequency filtering of a real VCF; the benchmark uses synthetic candidates, and records have no structured ancestry. Consanguinity is in 11 records.
- **Effort:** `cost_slack` 0.4 matches accuracy at 15 questions with **56% less effort**, so it's now the default. It plateaus at about 55% past 30 questions, while the plain picker reaches 65% at 60.
- **NextClue never stops early:** confidence never reaches 90%, so effort = budget × average cost.

Also tried on 60 tuning patients (vs history alone, 56.7%), none adopted:

| Change | Top-1 | Effort |
|---|---|---|
| Demographics, weight 1 / 0.5 | 55.0% / 58.3% | 37 / 39 |
| Assume noisier answers (fp 0.05, fn 0.25) | 48.3% | 38 |
| `cost_slack` 0.2 / 0.4 | 48.3% / 50.0% | 22 / 17 |
| `p_new_disease` 0.03 / 0.10 / 0.40 / 0.55 (now 0.25) | 38.3% / 48.3% / 56.7% / 55.0% | ~39 |

**Why the rest fail:**
- About 17% of patients have the true gene outside the top 10 from the start; the model usually calls these "new disease".
- Lowering the new-disease prior makes them worse, because "new disease in the true gene" is a safety net.
- Patients whose answers come from only one other published patient: 54% top-1.

## Cheap first, then informative (2026-12-13)
`cost_slack_questions` N uses `cost_slack` 0.4 for the first N questions, then the plain picker. 172 patients, seed 21, history on, `results/final/q_hx_switch15.csv` / `q_hx_switch25.csv`:

| Setup | Questions | Top-1 | Top-10 | Effort |
|---|---|---|---|---|
| Plain | 35 | 59.3% | 83.7% | 91 |
| Switch after 25 | 40 | 58.1% | 83.7% | 85 |
| Plain | 40 | 62.2% | 85.5% | 104 |
| Switch after 25 | 50 | 60.5% | 87.2% | 115 |
| Plain | 60 | **65.1%** | 83.1% | 155 |
| Switch after 25 | 60 | 61.6% | 85.5% | 144 |
| Switch after 15 | 60 | 56.4% | 79.7% | 148 |
| Cheap only (slack 0.4) | 60 | 55.2% | 82.0% | 91 |

- At equal effort the switch is no better than the plain picker. At 60 questions, switching after 25 gives −3.5 [−10.5, +3.5] (not significant); after 15 gives −8.7 [−15.1, −1.7] (significant).
- The curves jitter by about ±2 between budgets (plain dips from 62.2% at 40 to 61.0% at 50), so small gaps are noise.
- **Decision:** `cost_slack_questions` stays 0 (off). The trade-off is one dial: `cost_slack` 0.4 for a cheap first pass (about 55%), 0 for the most accurate answer (65% at 60 questions).

Related: [[Question Picker]], [[Learning from LIRICAL]], [[Config Values]]

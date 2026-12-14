---
tags: [experiment]
---
# Matched-Patient Leak and Add-ons

2026-12-13. The question: are there other ways to find the disease besides questions, usable as zero-effort add-ons? Plus how NextClue's loops compare with LIRICAL's setup. Exploratory, dev split only.

**Main finding: a third leak.** In the leak-free question test, the answers to questions came partly from the same published patients that build the "matched patients" profile. With the two kept apart, **questions no longer improve top-1**. The DNA + questions gains in [[Leak-Free Question Test]] and [[Question System Improvements]] (+9.9, and 65.1% vs 50.0%) are not valid evidence. See also [[Data Leaks]].

## The leak
- An unrecorded symptom is answered from **other published patients with the same disease** (`Cohort.answerer`, [[Simulator]] cohort mode).
- **Matched patients** (`matchmaker`, [[New Disease Detection]]) are up to 2 other published patients with a variant in the same gene, drawn from **the same pool**.
- So the [[Question Picker]] asks about a symptom it found in a matched patient's record, and the simulator answers it from that same record. The answer agrees by construction.

## Clean design: `--matchmaker split`
- Answers come only from half A of the other papers (hash of the paper id).
- Matched patients come only from half B, the same rule for every gene.
- History on, `cost_slack` 0. Seed 21, all 145 genes that have half-A patients, 15 questions. Results: `results/final/q_mm_split*.csv`.

| Matched patients | Start | 5 q | 10 q | 15 q | Top-10 start → 15 q |
|---|---|---|---|---|---|
| Half B (clean) | 37.9% | 33.1% | 36.6% | **37.9%** | 82.1% → 71.0% |
| None | 35.9% | 28.3% | 31.0% | 31.0% | 80.7% → 61.4% |
| Any other paper (leaky) | 43.4% | 43.4% | 51.7% | 57.2% | 91.7% → 86.9% |

- Leaky vs clean after 15 questions: **+19.3 [+11.7, +26.9]**, all of it from the overlap.
- **In the clean design questions add 0 top-1, and top-10 falls by 11 points.** With no matched patients, they cost 4.9 points.
- 60-patient tuning runs (seed 31) agree: clean 45.0% → 45.0% at 15 q and 43.3% at 30 q; leaky 51.7% → 61.7%.

**Caveat: the simulated answers may be too negative.** The pre-registered simulator counts a symptom a paper didn't mention as half an absence. True features of the disease then often come back "no". So this result says that **this benchmark can't show the questions help**. It doesn't prove they can't. Real-patient answers, or a better-calibrated simulator, are needed. See [[Open Questions]].

## Other ways than questions (zero effort)
Ranked by top-1 at the first visit, before any question. Only the start is used, because no answers are involved there and the leak doesn't apply.

| Source | Effect at start | Status |
|---|---|---|
| Gene candidates (sequencing) | ~10× top-1 (5% → 41–51%) | In use |
| **Matched patients** from all other papers | **+7.5** (35.9% → 43.4%, 145 patients) | In use. Legitimate at the start: other papers' patients with the same gene, independent of this patient |
| Matched patients, only half the papers | +2.1 (fewer genes have a match) | More published patients means more benefit |
| Demographics (sex, age, deceased) | +2.3 (172 patients) | Option `demo_weight`, off. No gain after questions |
| Medical history (onset age, past features) | small | Option `use_history` |
| **Gene profile for "new disease"** (`gene_profile_weight` 0.5): a new disease in a known gene borrows half of the gene's known symptom probabilities | 60 patients: 56.7% → 60.0% at 15 q in the leaky design; clean (`disjoint`) 36.7% → 35.0% | **No gain.** Off. Runs 4–5× slower |
| **Gene constraint on known diseases** (`constraint_known`): LOEUF prior, a stand-in for LIRICAL's gene background | leaky 56.7% → 48.3%; clean 36.7% → 36.7% | **No gain.** Off |
| Ethnicity, consanguinity | — | Not testable ([[Question System Improvements]]) |

So the honest best setup today: **gene candidates + matched patients (+ demographics), no questions**. It gives about 43% top-1 and 92% top-10 with zero question effort. No question budget has been shown to beat it in a clean test.

## NextClue's loops vs LIRICAL
**NextClue** (`nextclue/runner.py`, `model.py`, `questions.py`):
1. **Session loop:** start symptoms, then for k = 1..budget: `choose_question` → answer → `set_answer` → `update`. Greedy: it looks one question ahead.
2. **`update()` recomputes everything** from all answers at every step:
   - every single cause (~500 units)
   - pairs: the 30 best genes × every unit, capped at 5,000
   - triples: the 100 best pairs × every unit, capped at 3,000
   
   It isn't incremental: step k costs ∝ hypotheses × k answers, so a 60-question session does ~30× the work of one update with all answers. Singles could be made incremental; pairs and triples can't easily, because the leading set changes.
3. **`choose_question()`:**
   - pool = the symptoms of the 25 leading units, plus their parents (for new-disease units, organ systems and matched-patient symptoms)
   - prefilter to the 300 terms that vary most across the 50 leading units
   - exact expected information gain over the ≤1,500 hypotheses that carry 99.9% of the probability
4. **New-disease profiles** loop in Python over terms × ancestors × matched profiles. This is the slowest part (gene profile: 1,661 s vs 315 s for 60 patients).

**LIRICAL** (from its published docs; no code was read):
- **No loop.** It makes one pass over every disease:
  - flat pretest probability
  - × a likelihood ratio per observed symptom (frequency ÷ background, with partial matches through ancestors)
  - × one per excluded symptom
  - × a genotype likelihood ratio: predicted pathogenic alleles vs the gene's background rate, for the disease's inheritance mode
- Genes are ranked by their best disease.
- One cause only. No "unsolved" or "new disease" option. No questions. No answer-noise floor.

**Mapping.** NextClue's single-cause `update` is essentially LIRICAL's likelihood-ratio product. The differences:
- floors (`leak`, `answer_false_positive`) cap each symptom's weight; this is the main reason LIRICAL ranks better from symptoms ([[Learning from LIRICAL]])
- noisy-OR for two or three causes
- new-disease units, which win most correct calls: the top gene is a "new disease" unit in 65 of the 112 hits at 60 questions (leaky run)
- the question loop on top

The question loop is what LIRICAL lacks, and it now has no clean evidence behind it. LIRICAL's genotype background rate is still untested; the constraint stand-in gave nothing.

## Changes
- `scripts/leakfree_benchmark.py --matchmaker any|disjoint|off|split|split_any|split_off` (default `any`, as before).
- Config `gene_profile_weight` (0 = off) and `constraint_known` (False); the [[Question Picker]] pool also takes the gene's known-disease symptoms when the gene profile is on. Defaults unchanged.
- Test `test_gene_profile_and_constraint`.

Related: [[Data Leaks]], [[Leak-Free Question Test]], [[Question System Improvements]], [[Learning from LIRICAL]], [[Config Values]]

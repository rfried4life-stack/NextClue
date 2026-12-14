---
tags: [experiment, preregistered]
---
# Leak-Free Question Test

**Experiment 1** of the [[Pre-registration]]: do NextClue's questions help once both [[Data Leaks]] are removed? Run 2026-12-11.

> **Correction (2026-12-13):** the DNA arms below gave the model matched patients from the same papers that simulate the answers. With those kept apart, DNA + questions gain **0** top-1 (145 patients). The DNA-arm gains (+9.9 over start, +13.4 over random) are not valid evidence. The symptoms-only arms used no matched patients and are unaffected. See [[Matched-Patient Leak and Add-ons]].

## Design
- **Patients:** 172 dev single-cause patients, one per gene (seed 21). Each patient's disease has at least one patient from another paper to answer from.
- **Leak-free:**
  - **Knowledge:** leave-one-paper-out.
  - **Answers:** cohort mode, from other papers' patients.
  - **Matchmaking:** excludes same-paper patients.
- **Points compared:** the start (3 symptoms), after 15 NextClue questions, after 15 random questions, and every recorded symptom at once.

**Pass line (primary, symptoms only).** Both must hold:
- (a) after questions minus start ≥ 10 points, with the 95% interval above 0
- (b) after questions minus random questions > 0, with the 95% interval above 0

## Results
| Top-1 | Start | After 15 NextClue Qs | After 15 random Qs | Every recorded symptom |
|---|---|---|---|---|
| **Symptoms only (primary)** | 2.6% | 5.2% | 1.7% | 5.8% |
| With DNA candidates | 41.9% | 51.7% | 38.4% | 46.5% |

- **Primary: FAIL.**
  - (a) +2.6 points [−0.9, +6.1], not met.
  - (b) +3.5 [+0.0, +7.0], not met: the lower bound doesn't exclude 0.
- **With DNA (secondary): a clear gain.**
  - +9.9 over the start [+2.9, +16.9]
  - +13.4 over random questions [+5.2, +21.5]
  - It also beats being given every recorded symptom.
- **Unknown answers:** on average 0.4 of 15.

**Control:** the same run with the paper kept gives 37% / 57%, so the collapse isn't a bug. See [[Data Leaks]].

## Pre-committed consequence
The symptoms-only questions are not shown to help, so the project pivots to DNA-first use (reverse phenotyping) instead of re-tuning until it passes. See [[Direction]].

Files: `results/leakfree_questions.csv`, `results/control_full_kb.csv`. Code: `scripts/leakfree_benchmark.py`, `leakfree_score.py`, `leakfree_control.py`.

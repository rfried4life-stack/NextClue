---
tags: [system]
---
# Multiple Causes

About 5% of solved exomes have two diagnoses (Posey et al., NEJM 2017). NextClue considers one, two or three causes at once. See [[Bayesian Model]] for the hypotheses.

## Two causes (fixed 2026-12-10)
In 20 of 30 failed two-cause patients, one gene won alone at 90–100%. Two causes:
1. **A benchmark artifact.** A merged patient kept every "absent" symptom from both case reports. Report A's "no hypertonia" came from a patient who didn't have disease B.
   - **Fix:** an exclusion is kept only if the other disease rarely (< 5%) causes that symptom. Otherwise it becomes unrecorded (`merge_cases` in `nextclue/simulate.py`).
2. **The second cause was never considered.** Pairs were formed only among the top 30 genes, and a second cause that explains only a few symptoms ranks lower than that.
   - **Fix:** each of the top 30 is paired with **every** candidate, keeping the best 5,000.

**Effect** (200 dev patients): both genes in the top 5 went from 53% to **83%**, and the exact pair ranked first from 27% to **63%**. Still 0% false second causes in single-cause patients. Part of the gain comes from the fairer simulation, not only the model.

## Three causes (2026-12-11)
`p_three_causes` was tried at 0.01, 0.03 and 0.06; 0.05 was chosen. Single-cause patients were unaffected (97.3% top-1).

| After 15 questions | 1 cause | 2 causes | 3 causes |
|---|---|---|---|
| All causal genes in the top 5 | 99.3% | 84.0% | 42.2% |
| Exact set named | 97.3% | 62.7% | 8.9% |
| Reached 90% with every named gene right | 135/135 | 49/49 | 29/30 |
| ...and no cause missed | 135 | 36 | 2 |

**The weakness:** with two or three diseases, it often becomes confident **before naming the last cause**. 3 starting symptoms and 15 questions rarely say enough about a third disease. The [[Website]] therefore names the next most likely gene and points to unexplained symptoms. See [[Open Questions]].

Related: [[Tuning Log]], [[Benchmark Design]]

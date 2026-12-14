---
tags: [system]
---
# Recommended Questions

A box above each question on the [[Website]] says how many more questions are likely needed to reach 90% confidence, with a likely range. If similar patients usually never got there, it says so and suggests tests or a specialist exam instead.

- **Code:** `nextclue/pacing.py`. The fitted table is in `data/pacing.json`.
- **Fitting:** `py scripts/fit_pacing.py results/<run>.csv` after a run with `--max-q 15`.
- **Clinic mix:** patient types are re-weighted to 85% one cause, 6% two, 0.5% three and 8.5% new disease.

## Accuracy
On held-out benchmark patients who reached 90%:

| | Within ±1 question | True number inside the stated range |
|---|---|---|
| Fitted table (current) | 51% | 74% |
| First version (information theory) | 15% | 44% |

**Caveat:** fitted on simulated (leaky) patients. See [[Data Leaks]] and [[Open Questions]].

Related: [[Question Picker]], [[Tuning Log]]

---
tags: [experiment, preregistered]
---
# Data Amount Experiment

**Experiment 2** of the [[Pre-registration]]: would training on more patient data make NextClue more accurate? Run 2026-12-11.

## Design
- **Two pools of papers,** split by a hash of the PMID:
  - **A:** test patients and their answers.
  - **L:** learning.
- **Removed:** for each disease, every HPO annotation citing an L paper that contributes usable patients of that disease.
- **Re-learned** from the patients in 0%, 25%, 50% or 100% of L (nested):
  f = (had + f_hpo) / (had + without + 0.5 × didn't mention + 1)
- A new symptom is added if at least 1 learning patient had it.
- **Reference arm:** plain HPO with only the test patient's paper removed.
- **Patients:** 86 (seed 22). Answers come from other A papers.

**Pass line:** if 100% beats 50% with the 95% interval above 0, more data still helps.

## Results (symptoms only, top-1 after 15 questions)
| Profiles from | Start | After questions | Every recorded symptom |
|---|---|---|---|
| 0% of learning papers | 3.5% | 7.0% | 3.5% |
| 25% | 2.3% | 7.0% | 3.5% |
| 50% | 3.5% | 9.3% | 4.7% |
| 100% | 3.5% | 7.0% | 4.7% |
| Plain HPO | 5.2% | 2.3% | 7.0% |

**Verdict: flattened.** 100% vs 50% = −2.3 [−7.0, +2.3]. More of this kind of data is not the bottleneck.

## Caveats
- **Near the floor (3–9%):** at that level a real difference is hard to see.
- **Only 86 patients,** so the intervals are wide.

## Two design fixes (before any full run)
Found in a 3-patient smoke test and logged as deviations in [[Pre-registration]]:
1. Remove only L papers that contribute usable patients of that disease. Otherwise 100% couldn't restore everything.
2. Add a new symptom with ≥ 1 patient (not 2). Otherwise single-case-report diseases were left with nothing.

Files: `results/data_amount.csv`. Related: [[Data Leaks]], [[Direction]]

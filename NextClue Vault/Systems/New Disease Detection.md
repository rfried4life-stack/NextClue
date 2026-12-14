---
tags: [system]
---
# New Disease Detection

Every candidate gene also gets a **"new disease in this gene"** explanation (`disease = -1` in `nextclue/model.py`). This covers patients whose disease hasn't been described yet.

## Prior
- **Variant score × gene constraint** (gnomAD LOEUF). A gene that healthy people almost never carry broken copies of is a stronger candidate.
- **Base rate:** `p_new_disease` = 0.25 of the single-cause prior (tuned from 0.15).
- **Known disease genes** get only `expansion_factor` = 0.2 of that weight. A known gene causing a different disease is the less likely case.

## Symptom profile
1. **Matchmaking.** Other patients with variants in the same gene, at most 2 (roughly a real GeneMatcher hit). This is the strongest evidence. Close-but-not-exact symptoms get partial credit; `matchmaker_pseudocount` = 0.5.
2. **Mouse knockouts and tissue expression.** These say which organ systems the gene affects: × `organ_boost` 3 there, × `organ_miss` 0.7 elsewhere.
3. **Otherwise** a generic profile: 2 × each symptom's background rate.

## Test: leave one gene out
`--holdout` patients have their true gene's known diseases hidden, as if it hadn't been discovered.

| 200 dev patients (`results/dev_tuned_200.csv`) | nextclue | no_new |
|---|---|---|
| Hidden gene ranked #1 | 50% | 0% |
| Hidden gene in top 5 | 85% | 0% |
| Flagged "possibly new" | 58% | 0% |
| Confident and wrong | 1.7% | 11.7% |
| False "new" in ordinary patients | 1.8% | 0% |

## What code can't do
Proving a new disease takes more patients, lab experiments and publication. NextClue's job is to raise the flag and point to the gene. After that:
- submit the gene to **GeneMatcher / Matchmaker Exchange**
- **reanalyze** unsolved cases as HPO updates
- add **RNA-seq** or **long-read sequencing**

**2026-12-13:**
- Matched patients help legitimately at the first visit: +7.5 top-1.
- In the question benchmark, though, they shared patients with the simulated answers, which inflated the question gains.
- The option `gene_profile_weight` lets a new disease in a known gene borrow that gene's known symptoms. It gave no clean gain and is off.

See [[Matched-Patient Leak and Add-ons]].

Related: [[Tuning Log]], [[Data Sources]]

---
tags: [system]
---
# Simulator

Simulated patients for the benchmark. Each one is built from a real published case and answers NextClue's questions. Code: `nextclue/simulate.py`.

- **Recorded symptoms** are answered from the case report. Answer noise is applied: P("no" | present) 0.15, P("yes" | absent) 0.02.
- **Unrecorded symptoms** are answered according to the mode:

| Mode | Unrecorded symptom answered as | Bias |
|---|---|---|
| `exam` (old default) | Drawn from the true disease's HPO frequency at the patient's age | **Leaky:** the answer comes from the same knowledge the model uses. See [[Data Leaks]] |
| `sparse` | Mostly "unknown" | Pessimistic |
| `closed` | "no" | Many of those "no"s are wrong |
| `cohort` (2026-12-10) | From **other published patients** with the same disease, other papers | Leak-free; used by the [[Leak-Free Question Test]] |

**Cohort answer:** P(yes) = (had + 0.25) / (had + recorded without + 0.5 × didn't mention + 0.5). If no other patient informs the symptom, the answer is "unknown". "Didn't mention" counts as half an absence, because papers rarely list what a patient did **not** have. `--unmentioned-weight 0` (2026-12-13) counts only recorded present or excluded; a symptom nobody recorded either way gets "unknown". That didn't make questions help ([[Making Questions Help]]).

## Medical history (2026-12-12)
A simulated patient carries the age their disease began and the onset age of each dated feature. `history_terms` returns recorded features that began at least 6 months before the visit. With `use_history` they become known "yes" answers before any question. See [[Question System Improvements]].

## Multi-cause patients
Two or three single-cause cases are merged. An exclusion survives only if the other disease rarely (< 5%) causes that symptom. See [[Multiple Causes]].

## Candidate genes
`nextclue/genotype.py` makes synthetic candidates: the true gene(s), 150 decoys, and 100 genes with no known disease.

Related: [[Benchmark Design]]

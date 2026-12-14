---
tags: [experiment]
---
# Benchmark Design

How NextClue is tested. Code: `scripts/run_benchmark.py` and `scripts/summarize.py`.

## Patients
- **Source:** published cases from **Phenopacket Store**. Each has symptoms, sometimes excluded symptoms, age, sex and the causal gene. See [[Data Sources]].
- **Dev/test split by gene:** crc32(gene) even = dev, odd = test. Tuning never sees test genes.
- **The test split is untouched.** Final runs happen once each, and there's no tuning after them. See [[Ground Rules]].
- **Patient types:** single cause, two or three causes (merged cases), and hidden-gene "new disease" patients (`--holdout`). See [[Simulator]].
- Each patient starts with 3 symptoms and gets up to 10–15 questions.

## Strategies compared
| Strategy | What it is |
|---|---|
| `nextclue` | Full model: DNA candidates + information-gain questions |
| `pheno_only` | Symptoms only, no DNA (ranks every disease) |
| `random` / `pheno_random` | Random questions instead of information gain |
| `static` / `pheno_static` | Given every recorded symptom at once, no questions |
| `no_age`, `no_pairs`, `no_new` | Ablations: age-aware "no", multi-cause search, new-disease search turned off |

## Hypotheses (Phase 1)
- **H1:** DNA finds the right gene in fewer questions than symptoms alone.
- **H2:** Information-gain questions beat random questions.
- **H3:** The age-aware "no" helps, most of all for young children.
- **H4:** Multi-cause search finds both genes without inventing second causes.
- **H5:** How unrecorded symptoms are treated changes the results (exam / sparse / closed).
- **H6:** For undescribed diseases, it points to the right gene or flags "possibly new".

## Metrics
- top-1, top-5, mean reciprocal rank, and 95% bootstrap intervals
- false second-cause rate and false "new" rate
- calibration (ECE)
- questions needed to reach 90%

**Ties count as broken at random:** if the true gene ties with 3 others for first place, it counts as ¼ of a top-1 hit.

## Big caveat
Every result from before 2026-12-11 used the leaky knowledge base, and exam mode adds a second leak. See [[Data Leaks]].

Related: [[Tuning Log]], [[Commands]]

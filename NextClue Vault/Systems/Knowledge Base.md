---
tags: [system]
---
# Knowledge Base

What NextClue "knows" about each disease: which symptoms it causes, how often, from what age, and which symptoms it rules out. Built from HPO ([[Data Sources]]) by `scripts/build_knowledge.py` into `data/knowledge.pkl`. Code: `nextclue/knowledge.py`.

## What's in it
- **F** (disease × symptom): the frequency of each symptom in each disease.
  - An annotation without a frequency gets `default_freq` = 0.6 ([[Config Values]]).
  - Frequencies are carried up to every parent term (`propagate`), so "seizure" also counts as "abnormality of the nervous system".
- **O** (disease × symptom): typical onset, used by the age-aware "no" ([[Bayesian Model]]).
- **NOT annotations:** symptoms a disease is known not to cause. They set the probability to 0.
- **Inheritance** (dominant, recessive, X-linked) per disease, used for the zygosity check.
- **Units:** each (disease, gene) pair from `genes_to_disease.txt`.

## Backing off
If only a broader term is annotated, the asked symptom gets partial credit, `backoff_beta` = 0.5 per step, up to 3 steps. It never backs off to very broad terms (depth < 2).

## Modified copies (2026-12-10)
`Knowledge.with_annotations(ann, nots)` returns a copy with some diseases' annotations replaced. Only those rows change, through sparse matrices. This powers the leak-free experiments:
- **Leave-one-paper-out.** `RawAnnotations.without_papers` (`nextclue/leakfree.py`) drops every annotation citing the patient's paper, including annotations that cite it alongside other sources. See [[Data Leaks]].
- **Learned profiles.** `learned_annotations` rebuilds a disease's frequencies from patient records. See [[Data Amount Experiment]].

**Checks:**
- A rebuild with the refactored `parse_hpoa` + `propagate` is identical to the stored `knowledge.pkl`. The build takes 63 s.
- Overriding with the original annotations changes nothing. Removing a paper changes only the rows of diseases that cite it.

## Gene links and rarity (2026-12-13)
- Only **MENDELIAN** gene → disease links are used by default.
- `gene_links` "all" also adds POLYGENIC and UNKNOWN links: +2,675 diseases, mostly Orphanet's entries for Mendelian disorders, plus susceptibility entries.
- `common_weight` sets the prior for the 30 common diseases (Mondo: not tagged rare + ICD-10).
- Both are applied by `nextclue.rarity.apply_disease_options`; both are off.
- See [[More Common Diseases]].

## Why it matters
The leak-free test showed that for many rare diseases, this knowledge **is** essentially one case report. When that paper is the patient's own, the model has already seen the answer. See [[Data Leaks]].

Related: [[Bayesian Model]], [[Simulator]], [[Script Map]]

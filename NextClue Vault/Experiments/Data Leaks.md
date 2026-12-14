---
tags: [experiment, key-finding]
---
# Data Leaks

The most important finding so far: **two leaks inflated every symptoms-only result**, NextClue's and the competitors'.

> **2026-12-13: a third leak, in the DNA + questions test.** Simulated answers and the matched-patient profiles came from the same published patients. Kept apart, the questions add nothing. See [[Matched-Patient Leak and Add-ons]].

## Leak 1: the patient's own paper is in the disease knowledge
- HPO's disease annotations cite the patient's own paper (PMID) in **76% of cases** (6,745 of 8,926).
- For many rare diseases, that paper *is* most of what's known. The model has already "read" the patient.
- **Fix:** leave-one-paper-out. Remove every annotation that cites the patient's paper (`nextclue/leakfree.py`, [[Knowledge Base]]).

## Leak 2: simulated answers come from the same knowledge
- In exam mode, a symptom the paper didn't record is answered by drawing from the true disease's HPO frequency. That's the same table the model scores with, so the answers carry the diagnosis.
- **Sign:** in the [[Head-to-Head]], exam answers lifted NextClue and LIRICAL to ~70%, above every real recorded symptom (52–66%). They lifted Exomiser, which scores from other data, much less.
- **Fix:** cohort answers, drawn from other published patients with the same disease, from other papers ([[Simulator]]).

## How big: the control (2026-12-11)
The same 172 patients through the identical pipeline, with only the paper removal switched:

| Symptoms-only top-1 | Own paper kept | Own paper removed |
|---|---|---|
| 3 symptoms | 37.1% | 2.6% |
| Every recorded symptom | 56.7% | 5.8% |

- **The drop is real, not a bug.** Only 4.7% of diseases lost all their annotations; the median had 86 left.
- **With DNA candidates the drop is smaller** (86.6% → 41.9% at the start), because the DNA narrows the field.

## Second finding: diseases look different from paper to paper
With the leaky knowledge, answers from **other** patients *lowered* accuracy, from 37% to 30% (87% to 73% with DNA). A profile built from one case report doesn't carry over to the next patient. See [[Open Questions]].

## What it means
- Any symptoms-only benchmark on Phenopacket Store that doesn't remove the patient's paper measures memory more than diagnosis.
- Published results for other tools may be affected the same way. **Not checked.**

Related: [[Leak-Free Question Test]], [[Data Amount Experiment]], [[Direction]]

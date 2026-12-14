---
tags: [index]
---
# NextClue

NextClue is a research prototype for **rare-disease diagnosis**. It's given a patient's symptoms (HPO terms), age, sex, and candidate genes or a VCF. It asks the **most informative next question**, then ranks the explanations: unsolved, one, two or three causes, or a disease nobody has described yet.

> **Research prototype.** Not a medical device. Not for decisions about real patients.

The code lives one folder up, in the repository root. `README.md` there is the full technical write-up, and this vault is the map to it.

## Where it stands (2026-12-11)
- **The leak-free test changed the picture.** Once the patient's own paper is removed from the disease knowledge, symptoms-only accuracy falls from 37–57% to 3–6%. Most of the earlier symptoms-only accuracy was the model having "read" the patient already. See [[Data Leaks]] and [[Leak-Free Question Test]].
- **Symptoms-only questions FAIL the pre-registered pass line.** Questions **after a DNA test** help significantly: +9.9 points over the start, +13.4 over random questions.
- **The pre-committed pivot is to DNA-first use (reverse phenotyping).** See [[Direction]].
- **2026-12-12:** with DNA, medical history + 60 questions reach 65.1% top-1 vs 50.0% base (+15.1, significant, ~4× the effort). The 75% goal wasn't reached. See [[Question System Improvements]].
- **2026-12-13:** gene candidates are the biggest input (~10× top-1). The new default `cost_slack` 0.4 keeps accuracy at 56% less question effort. Demographics help only before questions; ethnicity isn't testable with this data. Cheap questions first, then informative ones, gave no gain at equal effort.
- **2026-12-13, correction: a third leak.** The DNA + questions gains above came from simulated answers drawn from the same published patients as the matched-patient profiles. With the two kept apart (145 patients), questions add **0** top-1 (37.9% → 37.9%). The best clean setup is gene candidates + matched patients with no questions: about 43% top-1. Extra add-ons (a gene profile for new diseases, gene constraint) didn't help. See [[Matched-Patient Leak and Add-ons]].
- **More of the same patient data doesn't help.** See [[Data Amount Experiment]].
- **Against LIRICAL and Exomiser:** LIRICAL ranks better from symptoms alone, and NextClue beats Exomiser on few symptoms. See [[Head-to-Head]].
- **Borrowing from LIRICAL didn't beat both tools leak-free.** A NextClue + LIRICAL ensemble wins only while the patient's paper is in the data. See [[Learning from LIRICAL]].

## Systems
How the program works.
- [[Knowledge Base]]: disease × symptom matrices from HPO, frequencies, onset, NOT annotations, leave-one-paper-out copies
- [[Bayesian Model]]: hypotheses over 0–3 causes, noisy-OR symptoms, priors, gene-set confidence
- [[Question Picker]]: the next question by expected information gain
- [[Multiple Causes]]: two- and three-cause search, and what it gets right and wrong
- [[New Disease Detection]]: "new disease in this gene", matchmaking, mouse and tissue evidence
- [[Variants and VCF]]: VCF to candidate genes, ClinVar, ancestry-aware frequency, the exact variant
- [[Recommended Questions]]: the pacing table that says how many more questions are likely needed
- [[Website]]: the local web app, `py web/server.py`
- [[Disease Info and Care Guide]]: MONDO descriptions, general care guide, ClinicalTrials.gov
- [[Simulator]]: simulated patients that answer questions (exam, sparse, closed, cohort)

## Experiments
How well it works, and how we know.
- [[Benchmark Design]]: Phenopacket Store patients, the dev/test split, the strategies and hypotheses
- [[Tuning Log]]: every setting tried on the dev split and why the chosen one won
- [[Head-to-Head]]: NextClue vs LIRICAL vs Exomiser on identical patients
- [[Data Leaks]]: the two leaks that inflated every symptoms-only number
- [[Making Questions Help]]: why questions hurt (case-report counts look obligatory), frequency shrinkage (now default), confirmation mode
- [[Second System and Disease Text]]: similarity ranking, disease-definition text, bigger question pool, the "both agree" check
- [[More Common Diseases]]: extra gene links (+2,675 diseases) and a common-disease prior; no accuracy loss
- [[Matched-Patient Leak and Add-ons]]: the third leak (DNA + questions), zero-effort add-ons, NextClue's loops vs LIRICAL
- [[Leak-Free Question Test]]: pre-registered Experiment 1 (FAIL on the primary measure)
- [[Data Amount Experiment]]: pre-registered Experiment 2 (flattened)
- [[Pre-registration]]: what was fixed in advance, deviations, and results
- [[Question System Improvements]]: question cost, age/sex tailoring, medical history, and the push for 75%
- [[Learning from LIRICAL]]: borrowing LIRICAL's method, and a NextClue + LIRICAL ensemble (no leak-free gain)

## Reference
- [[Direction]]: where the project goes next, and why
- [[Open Questions]]: known weaknesses and undecided choices
- [[Script Map]]: every file and what it does
- [[Commands]]: how to set up, run, test and benchmark
- [[Config Values]]: every tunable number and its current value
- [[Data Sources]]: every dataset, its version and license
- [[External Tools]]: Java, LIRICAL and Exomiser in `tools/`, and the fixes they needed
- [[Ground Rules]]: what NextClue does and doesn't do, privacy, scope
- [[Glossary]]: HPO, VCF, top-1, ECE, noisy-OR and the rest
- [[Changelog]]: what was done, newest first

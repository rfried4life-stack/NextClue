---
tags: [reference]
---
# Glossary

- **HPO (Human Phenotype Ontology):** a standard list of symptoms ("terms", e.g. HP:0001250 Seizure), arranged from broad to specific. Also gives each disease's symptoms and their frequencies. See [[Knowledge Base]].
- **Annotation:** one fact in HPO, "disease X has symptom Y, in Z% of patients", citing a source (often a paper's PMID).
- **NOT annotation:** "disease X does not cause symptom Y".
- **Phenopacket:** a standard file describing one patient: symptoms, age, sex, gene. **Phenopacket Store** is a public collection of them from published papers.
- **PMID:** a paper's PubMed id.
- **VCF:** the standard file of a patient's DNA variants from sequencing. See [[Variants and VCF]].
- **Zygosity:** whether a variant is on one copy of a gene (heterozygous), both (homozygous), or the only copy (hemizygous, e.g. X in males). Two different hits in one gene = compound heterozygous.
- **ClinVar:** a public database of variants and what labs concluded about them (pathogenic, benign, …), with review stars.
- **gnomAD:** a database of variants in healthy-ish people. It gives population frequencies and gene constraint (LOEUF).
- **MONDO:** a disease ontology with definitions.
- **Reverse phenotyping:** starting from candidate variants and checking which symptoms would tell them apart. See [[Direction]].
- **Top-1 / top-5:** the true gene is ranked first / in the first five.
- **Mean reciprocal rank:** the average of 1 ÷ rank.
- **ECE (expected calibration error):** how far stated confidence is from real accuracy.
- **Bootstrap interval:** a 95% range from resampling patients. If a difference's interval excludes 0, it's called significant.
- **Information gain:** how much an answer is expected to reduce uncertainty. See [[Question Picker]].
- **Noisy-OR:** a symptom is present if any cause (or the background "leak") produces it. See [[Bayesian Model]].
- **Leak (data):** the test patient's information sneaking into the model. See [[Data Leaks]]. Not the same as the model's `leak` parameter.
- **Dev / test split:** genes for tuning vs genes held back for the final report.
- **Pre-registration:** writing down tests and pass lines before seeing results. See [[Pre-registration]].
- **LIRICAL / Exomiser:** the two comparison tools. See [[Head-to-Head]].

## Kinds of test (added 2026-12-12)
- **Unit tests** (`tests/test_nextclue.py`): check the code works on a tiny made-up ontology with 8 fake diseases. Pass/fail only; they say nothing about accuracy.
- **Smoke test:** a 1–3 patient run of a real script, to catch crashes before a long run. Its numbers mean nothing.
- **Benchmark:** simulated patients built from published cases in Phenopacket Store. The model asks questions, a simulator answers, and we score where the true gene ranks. See [[Benchmark Design]] and [[Simulator]].
- **Leaky vs leak-free:** leaky = the patient's own paper is still in the disease knowledge (inflated). Leak-free = it's removed, and answers come from other patients with the same disease. Only leak-free numbers are trusted. See [[Data Leaks]].
- **Leak-free question test:** pre-registered Experiment 1 on 172 dev patients. Ask whether questions help, symptoms-only and with DNA. It's the yardstick for later changes. See [[Leak-Free Question Test]].
- **Control run:** the same pipeline with the paper kept, to prove the leak-free drop wasn't a bug.
- **Head-to-head:** NextClue, LIRICAL and Exomiser on the same patients. See [[Head-to-Head]].
- **Tuning run:** a smaller dev run (60 patients, a different case per gene) that changes one setting at a time against a baseline. Results are noisy (about ±10 points), so winners get re-checked on the 172-patient test.
- **Floors:** two minimum chances in the symptom model. `leak` (0.01) = at least a 1% chance a patient has any symptom for some unrelated reason. `answer_false_positive` (0.02) = at least a 2% chance a "yes" answer is wrong. They cap how much one matching symptom can count (about 25–50×) and soften how much one unexpected symptom can hurt. Lower floors = more trust in each answer. See [[Bayesian Model]].
- **Floors-only test:** the leak-free question test with only `leak` and `answer_false_positive` lowered. See [[Learning from LIRICAL]].
- **Strategies:** `nextclue` = DNA candidates + questions; `static` = DNA + every recorded symptom at once (no questions); `pheno_only` / `pheno_static` = the same without DNA; `random` = random questions (control).

---
tags: [reference]
---
# Script Map

Every code file in the repository and what it does.

## `nextclue/` (the library)
| File | What it does | Note |
|---|---|---|
| `config.py` | Every tunable number | [[Config Values]] |
| `ontology.py` | Reads `hp.obo`: ancestors, depths | [[Knowledge Base]] |
| `knowledge.py` | Disease × symptom matrices, `parse_hpoa`, `propagate`, `with_annotations` | [[Knowledge Base]] |
| `phenopackets_io.py` | Reads Phenopacket Store cases | [[Benchmark Design]] |
| `genotype.py` | Synthetic candidate genes, inheritance check, real candidate lists | [[Simulator]] |
| `evidence.py` | Gene evidence: gnomAD constraint, mouse, tissue | [[New Disease Detection]] |
| `model.py` | Belief over 0–3 causes and new diseases, gene-set confidence, explanations | [[Bayesian Model]] |
| `questions.py` | Question pool, pre-filter, information gain | [[Question Picker]] |
| `pacing.py` | Recommended number of questions | [[Recommended Questions]] |
| `variants.py` | VCF, ClinVar, coordinates, ancestry, variant score, gene calls | [[Variants and VCF]] |
| `diseaseinfo.py` | MONDO descriptions, care guide, ClinicalTrials.gov | [[Disease Info and Care Guide]] |
| `simulate.py` | Simulated patients: exam, sparse, closed, cohort | [[Simulator]] |
| `runner.py` | Runs one patient through one strategy; logs `true_better` / `true_tied` | [[Benchmark Design]] |
| `leakfree.py` | Leave-one-paper-out, cohort answerer, learned frequencies | [[Data Leaks]] |
| `orphanet.py` | Orphanet clinical signs + prevalence (`data/orphanet/`), mapped to OMIM via Mondo (`orphanet_signs`, `prevalence_weight`) | [[Second System and Disease Text]] |
| `textmine.py` | Finds HPO term names/synonyms in local Mondo disease definitions (`text_annotations`) | [[Second System and Disease Text]] |
| `rarity.py` | Mondo rare/common flags, `apply_disease_options` (extra gene links, common-disease prior) | [[More Common Diseases]] |
| `metrics.py` | Scoring helpers | |

## Added 2026-12-12
- `nextclue/costs.py`: question effort tiers (`cost`), age/sex filter (`allowed`), wording (`phrase`). See [[Question System Improvements]].
- `nextclue/leakfree.py` `Demographics` (2026-12-13): sex / age / vital-status prior from other papers' patients.
- `scripts/effort_curve.py` (2026-12-13): top-1, top-10 and effort at each question budget of a run.
- `scripts/question_metrics.py` (2026-12-13): top-1/3/10, median true rank and precision when confident, per question budget. Also similarity-only top-1 and the agreement check (confident + `sim_top` agrees), when the run logged `sim_top`.
- `nextclue/model.py` `onset_fit`, `simulate.py` `history_terms`, `phenopackets_io.py` onset fields, `leakfree.py` `onsets_without`: medical history.

## `scripts/`
| File | What it does |
|---|---|
| `download_data.py`, `download_variant_data.py`, `download_disease_info.py` | Download public data ([[Data Sources]]) |
| `build_knowledge.py`, `build_variant_db.py`, `build_disease_info.py` | Build `data/*.pkl` and `clinvar.sqlite` |
| `run_benchmark.py`, `summarize.py` | Main benchmark and summary ([[Benchmark Design]]) |
| `fit_pacing.py` | Fits the pacing table ([[Recommended Questions]]) |
| `demo.py` | Command-line demo |
| `make_example_vcf.py` | Synthetic two-cause VCF |
| `compare_export.py`, `compare_run.py`, `compare_score.py` | [[Head-to-Head]] |
| `lirical/Batch.java` | Runs LIRICAL on many patients with one data load ([[External Tools]]) |
| `exomiser/EmptyStore.java` | Empty variant database placeholder for Exomiser |
| `leakfree_benchmark.py`, `leakfree_score.py` | [[Leak-Free Question Test]] and [[Data Amount Experiment]] |
| `lirical_gap.py` | Why LIRICAL is ahead leak-free: settings and gene grouping on the head-to-head ([[Learning from LIRICAL]]) |
| `leakfree_compare.py` | Two leak-free question runs on the same patients, paired top-1 difference |
| `lirical_ideas.py` | [[Learning from LIRICAL]]: score NextClue variants, the NextClue + LIRICAL ensemble, and the leak-free copy for both tools (`setup_leakfree`) |
| `leakfree_control.py` | The control: the same run with the patient's paper kept ([[Data Leaks]]) |

## Other
- `web/server.py`, `web/index.html`, `web/examples/`: [[Website]]
- `tests/test_nextclue.py`, `test_variants.py`, `test_diseaseinfo.py`: tests, which must end with `ALL TESTS PASSED`
- `LICENSE`: MIT. `.gitignore`: keeps `data/`, `results/`, `compare/`, `tools/` and `.venv/` out of git.
- `README.md`: the full technical write-up. `PREREGISTRATION.md`: [[Pre-registration]]
- `compare/`: head-to-head inputs and results. `results/`: benchmark CSVs and charts

# NextClue — Phase 1 (public benchmark)

NextClue asks the next best question to find the gene(s) behind a rare disease. It uses three things:
- the patient's candidate genes from sequencing
- the patient's age, so a symptom a child is too young to show isn't counted as missing
- explanations with one gene, two genes, or none

> **Research prototype.** This is not a medical device and must not be used for decisions about real patients.

---

## What Phase 1 has to prove

| # | Hypothesis | Compared runs |
|---|---|---|
| H1 | Using the patient's DNA finds the right gene in fewer questions than symptoms alone | `nextclue` vs `pheno_only` |
| H2 | Questions chosen by information gain beat random questions | `nextclue` vs `random` |
| H3 | The age-aware "no" helps, most of all for young children | `nextclue` vs `no_age` (split results by age) |
| H4 | Two-cause search finds both genes without inventing second causes in single-cause patients | `nextclue` vs `no_pairs`, plus the false-second-cause rate |
| H5 | How a benchmark treats symptoms the case report never mentions changes the results | `--sim closed` vs `--sim exam` vs `--sim sparse` |
| H6 | When the cause is a disease nobody has described yet, NextClue still points to the right gene, or at least flags "possibly new" instead of confidently naming a wrong gene | `--holdout` patients: `nextclue` vs `no_new` |

**Simulator modes** decide how symptoms the case report doesn't mention are answered:

| Mode | Unmentioned symptom answered as | What it stands for |
|---|---|---|
| `exam` (default) | Drawn from the true disease's HPO frequency at the patient's age | A clinician examining the patient. Closest to clinical use, but it borrows HPO knowledge, so it's optimistic |
| `sparse` | Mostly "unknown" | Only the paper is available. Pessimistic |
| `closed` | "no" | Everything unmentioned was checked and absent. Optimistic in a different way (HPOQuest-style) |

Report all three. The honest answer is the range between them.

`static` is a reference point: it is given **every** recorded symptom at once and asks no questions.

---

## Step-by-step

### Step 0 — Set up (once)
```powershell
git clone https://github.com/rfried4life-stack/NextClue.git
cd NextClue
py -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
py tests/test_nextclue.py
```
The tests build a tiny made-up dataset and should end with `ALL TESTS PASSED`. Run them again after every change to the code.

### Step 1 — Download the public data (~40 MB, +~100 MB with extras)
```powershell
py scripts/download_data.py --extras
```
`--extras` adds three files for the new-disease features: gnomAD gene constraint, MGI mouse knockout phenotypes and Human Protein Atlas tissue expression. Without them, new-disease detection relies on matchmaking alone.
This puts `hp.obo`, `phenotype.hpoa`, `genes_to_disease.txt` and the Phenopacket Store cases into `data/`.
**Write down the release versions** from the `#version` / `data-version` lines in those files. Your results must name them.

For the website's extra features, also download (about 260 MB more):
```powershell
py scripts/download_variant_data.py
py scripts/download_disease_info.py
```
- **Variant data:** ClinVar (GRCh38 VCF, ~200 MB) and RefSeq Select gene coordinates from UCSC. If Python can't verify UCSC's certificate, the script prints a `curl.exe` command to use instead.
- **Disease information:** the MONDO disease ontology (CC BY 4.0, ~53 MB) and the GeneReviews index.

### Step 2 — Build the knowledge base
```powershell
py scripts/build_knowledge.py
py scripts/build_variant_db.py
py scripts/build_disease_info.py
```
The first prints how many diseases, symptom terms and genes it loaded. Expect thousands of diseases; near zero means a file failed to parse.
- The second builds `data/clinvar.sqlite` (4.6 million variants, ~380 MB) and `data/genes_hg38.tsv`. It takes a few minutes.
- The third builds `data/disease_info.pkl`: definitions for 68% of diseases and GeneReviews links for 1,787 genes.

All three are optional for the benchmark. The website works without the last two, with fewer features.

### Step 3 — Small trial run
```powershell
py scripts/run_benchmark.py --n 20 --split dev --out results/smoke.csv
py scripts/summarize.py results/smoke.csv
```
Check that the numbers look sensible before you launch bigger runs.

**Speed.** Patients run in parallel on all CPU cores but one (`--workers N` to change it; `--workers 1` for one process). Results are identical whatever the worker count, because each patient has its own fixed random seed. Each process needs ~6 s to start, so tiny runs don't speed up much; big runs do. On an 8-core laptop, 20 patients × all 7 strategies takes about 1 minute. `pheno_only` is still the slowest strategy, so drop it from `--strategies` while tuning.

### Step 4 — Tune on DEV only
The cases are split **by gene** into `dev` and `test`, so you never tune on test genes. Change the values in `nextclue/config.py` one at a time and re-run on dev:
```powershell
py scripts/run_benchmark.py --n 300 --split dev --out results/dev_v1.csv
py scripts/summarize.py results/dev_v1.csv
```
Values worth tuning: `background_scale`, `leak`, `answer_false_negative`, `default_freq`, `backoff_beta`, `p_two_causes`, `inheritance_mismatch`, `p_unsolved`.
Also check top-1 at **step 0** (before any question). If it's already above ~70%, the benchmark is too easy for questions to matter. Raise `--n-decoys` (default 150).
Keep a log of every setting you tried and its result. A real research notebook makes your project credible.

Three-cause patients: add `--triple 0.15`. After a run with `--max-q 15`, refit the recommended-questions table with `py scripts/fit_pacing.py results/<run>.csv`.

To try a setting without editing code, use `--set`:
```powershell
py scripts/run_benchmark.py --n 120 --holdout 0.5 --dual 0 --split dev --strategies nextclue --set p_new_disease=0.25 organ_boost=5 --out results/try.csv
```

### Tuning log (dev split only)
**2026-12-09, new-disease settings.** 120 dev patients (60 hidden-gene, 60 normal), exam mode, seed 0, with gnomAD, mouse and tissue evidence.

| Setting | Hidden gene #1 | top-5 | Flagged | Confident-wrong | Normal #1 | False "new" |
|---|---|---|---|---|---|---|
| Before (no gene evidence, 80 patients) | 8% | 33% | 8% | 4% | 98% | 0% |
| + gene evidence | 18% | 47% | 22% | 3.3% | 92% | 0% |
| + matchmaking partial credit for close symptoms | 33% | 63% | 33% | 3.3% | 90% | 0% |
| + `matchmaker_pseudocount` 2 → 0.5 | 42% | 80% | 43% | 3.3% | 92% | 1.7% |
| **+ `p_new_disease` 0.15 → 0.25 (chosen)** | **60%** | **83%** | **65%** | 3.3% | 95% | 1.7% |
| alt: `organ_boost` 5, `organ_miss` 0.5 (no prior change) | 47% | 78% | 50% | 1.7% | 95% | 1.7% |
| alt: both of the above | 55% | 80% | 63% | 0% | 88% | 3.3% |

The chosen setting changes two values and is best overall. Calibration got a little worse (ECE 0.036 → 0.086). With 60 patients per group, differences under ~15 points are within noise.

**Confirmation run** (200 new dev patients, seed 1, chosen settings; `results/dev_tuned_200.csv`):

| | nextclue | no_new | random | static |
|---|---|---|---|---|
| Normal: top-1 | 94.5% | 92.7% | 80.9% | 76.4% |
| Normal: false "new" | 1.8% | 0% | 1.8% | 4.5% |
| Hidden gene: #1 | 50% | 0% | 35% | 42% |
| Hidden gene: top-5 | 85% | 0% | 73% | 80% |
| Hidden gene: flagged | 58% | 0% | 35% | 48% |
| Hidden gene: confident-wrong | 1.7% | 11.7% | 6.7% | 5.0% |
| Two causes: both in top-5 | 53% | 53% | 50% | 60% |

The new-disease gains held on patients the settings were not tuned on. Calibration came back to ECE 0.041. Two-cause detection is weak (30 patients) and is the next thing to work on.

**2026-12-10, two causes.** In 20 of 30 failed two-cause patients, one gene won alone at 90–100%. Looking at each symptom's contribution showed two problems:
1. **Benchmark artifact.** A merged patient kept every "absent" symptom from both case reports. But report A's "no hypertonia" came from a patient who did not have disease B. Now an exclusion is kept only if the other disease rarely (<5%) causes that symptom. Otherwise it becomes unrecorded and exam mode decides it (`merge_cases` in `nextclue/simulate.py`).
2. **The second cause was never considered.** Pairs were formed only among the top 30 genes. The second cause often explains just a few symptoms, so it ranked lower than that. Now each of the top 30 is paired with **every** candidate, and the best `max_pairs` = 5000 pairs are kept.

With every recorded symptom given up front (static), the exact pair ranked first went from 23% to 37% on the 30 diagnosis patients. Then `p_two_causes` was tuned (60 two-cause + 60 single-cause dev patients, seed 0):

| p_two_causes | Both genes top-5 | Exact pair #1 | False 2nd cause (nextclue / static) |
|---|---|---|---|
| 0.05 | 78% | 43% | 0% / 6.7% |
| **0.10 (chosen)** | 77% | 48% | 0% / 8.3% |
| 0.20 | 82% | 52% | 0% / 10% |

Gains above 0.10 are within noise, and they add false second causes when every symptom is given at once. 0.10 is also closer to the real rate: about 5% of solved exomes have two diagnoses.

**Confirmation run** (200 new dev patients, seed 2; `results/dev_pairs_200.csv`), compared with the 12-09 run:

| nextclue | 12-09 | 12-10 |
|---|---|---|
| Two causes: both genes top-5 | 53% | **83%** |
| Two causes: exact pair #1 | 27% | **63%** |
| Normal: top-1 / false 2nd cause / false "new" | 94.5% / 0% / 1.8% | 93.6% / 0% / 1.8% |
| Hidden gene: top-5 / flagged / confident-wrong | 85% / 58% / 3.3%¹ | 88% / 62% / 3.3% |
| ECE (calibration) | 0.041 | 0.033 |

**2026-12-11, three causes, confidence and recommended questions.** 300 dev patients (seed 5; 150 one-cause, 75 two-cause, 45 three-cause, 30 hidden-gene), up to 15 questions; `results/multi_300b.csv`.
- Three-cause hypotheses: `p_three_causes` tried at 0.01 / 0.03 / 0.06; 0.05 chosen. Single-cause patients were unaffected (97.3% top-1, 0% false second cause).
- **Confidence measure.**
  - First try: the probability of the most likely *gene set*. It was too strict: small chances of "this gene + some decoy" spread over hundreds of genes kept single-cause patients below 90% even when right 97% of the time.
  - Now: the **leading genes** (each ≥ 50% likely), with confidence = the weakest one's probability, capped by the most likely other gene.

| nextclue, after 15 questions | 1 cause | 2 causes | 3 causes |
|---|---|---|---|
| All causal genes in the top 5 | 99.3% | 84.0% | 42.2% |
| Exact set named | 97.3% | 62.7% | 8.9% |
| Patients reaching 90% confidence | 135 | 49 | 30 |
| ...every named gene correct | 135 (100%) | 49 (100%) | 29 (97%) |
| ...no cause missed | 135 | 36 | 2 |

**When NextClue is confident, the genes it names are right 220 of 223 times (98.7%).** But for patients with two or three diseases, it often stops before naming the last cause. With 3 starting symptoms and 15 questions, there usually isn't enough information about a third disease. Giving every recorded symptom at once (static) finds the exact three-gene set 22% of the time versus 9%.

The website therefore names the next most likely gene and tells the user to look again at symptoms the named genes don't explain. Three-cause detection is the main open weakness. Better ways to ask about unexplained symptoms are the next step.

**Recommended number of questions.** Fitted with `scripts/fit_pacing.py` on the run above. Patient types are re-weighted to a realistic clinic mix: 85% one cause, 6% two, 0.5% three, 8.5% new disease. On held-out benchmark patients who reached 90%:
- The estimate was within ±1 question 51% of the time.
- The true number fell inside the stated likely range 74% of the time.
- A first version based on information theory managed only 15% and 44%.

¹ 1.7% on 12-09. Part of the two-cause gain comes from the fairer two-cause simulation, not only from the model. The old numbers were partly unfair to the true pair. With 30 two-cause patients, the confidence intervals are wide (±15 points).

### Step 5 — Final runs on TEST, once each
```powershell
py scripts/run_benchmark.py --n 500 --split test --sim exam --out results/test_exam.csv
py scripts/run_benchmark.py --n 500 --split test --sim sparse --out results/test_sparse.csv
py scripts/run_benchmark.py --n 500 --split test --sim closed --out results/test_closed.csv
py scripts/summarize.py results/test_exam.csv
```
Do **not** tune after looking at test results. If you do, say so in your write-up.

### Step 6 — Try it yourself
```powershell
py scripts/demo.py --case "data/phenopackets/<folder>/<file>.json"
py scripts/demo.py --terms HP:0001250,HP:0001263 --age 2 --genes my_candidates.tsv
```

### Website
```powershell
py web/server.py
```
Then open http://localhost:8000. Startup takes about 10 s.
- **Enter a patient.**
  - Search symptoms by name or HP id, and set age, sex, genetic ancestry, and whether the parents are related (consanguinity).
  - Then either upload the patient's **VCF**, paste candidate genes (one per line: `GENE score zygosity`), or both.
  - Leave both empty to rank every known disease from symptoms alone.
  - A synthetic example VCF with two planted causes, SCN1A and CFTR, is linked on the page (`scripts/make_example_vcf.py` makes it).
- **Try a published patient.** Loads a random case from Phenopacket Store with the real gene hidden among 250 decoys. "From record" answers from the case report. The real answer is shown at the end.
- **Answering.** Yes / No / Don't know (or the keys Y / N / U), plus Undo. It stops when one set of genes reaches 90%, or at the question limit; "Ask 5 more" continues.
- **Recommended number of questions.** A box above each question says how many more are likely needed to reach 90% confidence, with a likely range. If similar patients usually never got there, it says so and suggests tests or a specialist exam instead.
- **Side panel.** The leading explanations: one, two or three causes, a new disease, or unsolved. It also shows the gene ranking and which symptoms each cause explains. With a VCF, each gene shows its **exact variant(s)**: HGVS name, consequence, zygosity, ClinVar significance and stars with a link, population frequency, and a score with plain-English evidence.
- **Disorder description and care guide.** Click a disease name. The panel shows:
  - the MONDO definition with its source, or an auto-summary from HPO
  - the typical features
  - a general guide: confirming the diagnosis, which specialists and evaluations fit the organ systems involved, genetic counseling by inheritance, and the kinds of treatment that exist for genetic conditions
  - live **ClinicalTrials.gov** studies, open ones first
  - links to OMIM, Orphanet, MONDO, GeneReviews and MedlinePlus

  The guide is general and educational. GeneReviews' Management section and the patient's own doctors are the reference for treatment.

**Privacy.** The VCF is read on the machine running the server and never sent anywhere. The trials lookup sends only the disease name and gene symbol to ClinicalTrials.gov.

**Scope.** NextClue stops at a molecular diagnosis and pointers to care and trials. It does not design gene edits or other therapies.

Other devices on your Wi-Fi can use it if you start it with `py web/server.py --host 0.0.0.0` and open `http://<this PC's IP>:8000`. It uses only the Python standard library. Sessions live in memory and are lost when the server stops.

---

## How the model works (one page)

1. **Units.** Each candidate gene brings its diseases from `genes_to_disease.txt`. Each (disease, gene) pair is a unit.
2. **Prior.** prior ∝ variant score × (inheritance fits? 1 : 0.02) ÷ number of diseases for that gene. For example, a single heterozygous variant in a recessive gene gets heavily down-weighted.
3. **Hypotheses.** `()` means unsolved and `(A)` one cause.
   - `(A, B)`: each of the top-30 single units is paired with every other candidate. Pairs share a 10% prior (tuned on dev; about 5% of solved exomes have two diagnoses, per Posey et al., NEJM 2017).
   - `(A, B, C)`: the best 100 pairs, each grown by every candidate in a third gene. Triples share a 5% prior.
   - **Confidence** is measured on the *set of genes*: hypotheses naming the same genes are summed, because a gene's related diseases often can't be told apart by symptoms, and the gene is what a lab confirms.
4. **Symptom probability.** HPO frequency, carried up to every parent term. If only a broader term is annotated, it gets partial credit (`backoff_beta` per step). A NOT annotation sets it to 0.
5. **Age.** For a "no" answer, the probability is multiplied by P(onset ≤ age), using the HPO onset of that feature or of the disease. A "no" before the usual onset therefore barely counts.
6. **Two causes (noisy-OR).** P(present | A, B) = 1 − (1 − pA)(1 − pB)(1 − leak). The `leak` is **per symptom**: how common it is across all rare diseases. Matching developmental delay is therefore weak evidence and matching Lafora bodies is strong. This also stops diseases with hundreds of annotations from "explaining" everyone.
6b. **Answers are noisy.** P(answer "no" | present) = 15% and P(answer "yes" | absent) = 2%. Without this, one "no" to an obligate feature (say, a biopsy finding nobody checked) wipes out the true diagnosis. That was the main bug in the first trial run.
7. **Next question.** Gather symptoms linked to the current leading candidates. Keep the 300 where the leaders disagree most. Ask the one with the highest expected information gain, discounted by the chance of an "unknown" answer.

| File | What it does |
|---|---|
| `nextclue/ontology.py` | Reads `hp.obo`, ancestors, depths |
| `nextclue/knowledge.py` | Builds the disease × symptom matrices; frequency, onset, NOT, inheritance |
| `nextclue/phenopackets_io.py` | Reads Phenopacket Store cases |
| `nextclue/genotype.py` | Synthetic candidate genes; inheritance check; loads real candidate lists |
| `nextclue/model.py` | Bayesian belief over 0, 1, 2 or 3 causes; gene-set confidence; explanations |
| `nextclue/questions.py` | Question pool, pre-filter, information gain |
| `nextclue/pacing.py` | Recommended number of questions (fitted table, `scripts/fit_pacing.py`) |
| `nextclue/variants.py` | VCF reading, ClinVar, gene coordinates, ancestry-aware frequency, variant score and evidence, gene calls |
| `nextclue/diseaseinfo.py` | Disorder descriptions (MONDO), general care guide, ClinicalTrials.gov lookup |
| `nextclue/simulate.py` | Simulated patients that answer questions (exam, sparse or closed) |
| `nextclue/runner.py` | Runs one patient through one strategy |
| `scripts/summarize.py` | Top-1/top-5 with 95% bootstrap CIs, false second-cause rate, calibration (ECE), questions needed, chart |

---

## Sequencing files, ancestry and the exact variant

`nextclue/variants.py` turns a patient's VCF (GRCh38, `.vcf` or `.vcf.gz`) into candidate genes:
1. **Read.**
   - Splits multi-allelic sites and reads genotypes. Phased variants on the same copy of a gene are not counted as two hits.
   - Keeps only PASS calls.
   - In males, X (outside the pseudoautosomal regions) and Y count as hemizygous.
2. **Annotate.**
   - Gene and consequence come from VEP or SnpEff annotation if present, otherwise from RefSeq Select gene coordinates.
   - ClinVar significance and review stars, by exact position and allele.
   - Population frequency from gnomAD fields in the VCF, plus CADD and REVEL if present.
3. **Ancestry.**
   - Rarity is judged in the **patient's own population** (African, Latino, Ashkenazi Jewish, East Asian, Finnish, Middle Eastern, European or South Asian). A variant common there is unlikely to cause a rare disease, even if it's rare elsewhere.
   - Unknown ancestry uses the highest population frequency.
   - **Consanguinity** gives homozygous variants a modest boost.
4. **Score and evidence.** Each variant gets a 0–1 prioritization score with plain-English evidence (ClinVar, consequence, frequency, in-silico). Each piece is marked strong / moderate / supporting / against. It is **not** an ACMG classification; a clinical lab does that.
5. **Gene calls.** One per gene: homozygous, hemizygous, compound heterozygous (two plausible hits) or heterozygous. These become the model's candidates, and the website shows the exact variant behind each gene.

**Limitations.**
- **Effect on the protein.** Without VEP annotation and without a reference genome, a single-base change in a coding exon can't be called missense or synonymous, unless ClinVar lists it. Annotate with VEP (`--af_gnomade --af_gnomadg`, plus REVEL/CADD) for best results.
- **Population frequencies.** They come only from the VCF itself (or old ESP/ExAC/1000 Genomes values for ClinVar-listed variants). Per-population gnomAD for every gene is too large to download.
- **Not covered:** structural variants and CNVs, SpliceAI, and GRCh37 files.
- **Not benchmarked by ancestry.** Phenopacket Store cases carry no ancestry field, so accuracy can't be split by ancestry group from this data. That needs cohorts that record it.

## Diseases nobody has described yet

Every candidate gene also gets a **"new disease in this gene"** explanation (`disease = -1` in `model.py`). Its prior comes from:
- **Variant score × gene constraint** (gnomAD LOEUF). A gene that healthy people almost never carry broken copies of is a stronger candidate.
- **Base rate.** `p_new_disease` = 15% of the single-cause prior goes to new diseases. A **known** disease gene gets only `expansion_factor` = 0.2 of that weight, since a known gene causing different symptoms is the less likely case.

Its symptom profile comes from:
1. **Matchmaking.** Other patients with variants in the same gene (the benchmark gives at most `--mm-max 2`, roughly how many a real GeneMatcher hit has). This is the strongest evidence, and it is how new diseases actually get discovered.
2. **Mouse knockouts and tissue expression.** These say which organ systems the gene affects: symptoms in those systems get `organ_boost` (×3), others `organ_miss` (×0.7).
3. **Otherwise** a generic profile: `new_disease_scale` × each symptom's background rate.

**Leave-one-gene-out test:**
```powershell
py scripts/run_benchmark.py --n 200 --dual 0.1 --holdout 0.4 --split dev --out results/dev_new.csv
py scripts/summarize.py results/dev_new.csv
```
For `--holdout` patients, the true gene's known diseases are hidden, as if it hadn't been discovered yet. The summary reports:
- **gene top-1 / top-5:** whether the hidden gene is still found
- **flagged:** whether it says "possibly new or unsolved"
- **confident-wrong:** a wrong gene at ≥ 90% confidence. This is the number that must stay low.

It also adds a **false NEW** column for ordinary patients: how often a known disease gets mislabeled as new.

**What code can't do:** proving a new disease takes more patients, functional lab experiments and publication. NextClue's job is to raise the flag and point to the gene. The rest of the fix is process:
- submit the gene to **GeneMatcher / Matchmaker Exchange**
- **reanalyze** unsolved cases as HPO updates (every 1–2 years; studies suggest 3–5 for full reanalysis)
- add **RNA-seq** or **long-read sequencing** when the variant itself may have been missed

## Head-to-head with LIRICAL and Exomiser

How NextClue compares with the two free tools clinics use most for symptom-based gene ranking, on identical patients.

**Setup (one time, ~13 GB plus ~20 GB unpacked).** All of it goes in `tools/`, with nothing installed system-wide:
- **Java 21:** Eclipse Temurin zip, unpacked into `tools/jdk/`.
- **LIRICAL 2.4.2:** unpacked into `tools/lirical/`, then fetch its data with `lirical download -d data`.
  - Copy that data to `data_same/`.
  - Replace `phenotype.hpoa` with NextClue's own, and `hp.json` with the matching HPO release (2026-09-01). Both tools then use the same disease annotations.
- **Exomiser 15.1.0:** unpacked into `tools/exomiser/`, with `2512_phenotype.zip` unpacked into `tools/exomiser-data/`.
  - Exomiser won't start without a genome assembly, even for a symptoms-only run. It gets an empty hg19 placeholder: an empty variant/ClinVar store from `scripts/exomiser/EmptyStore.java`, plus LIRICAL's `hg19_ensembl.ser` renamed `2512_hg19_transcripts_ensembl.ser`.
  - `application.properties` sets the data directory and `hg19.data-version=2512`, and turns on the Caffeine cache.

**Run.**
```powershell
py scripts/compare_export.py --n 200 --sim exam   --out compare/dev_exam
py scripts/compare_export.py --n 200 --sim closed --out compare/dev_closed
py scripts/compare_run.py compare/dev_exam --tools lirical
py scripts/compare_run.py compare/dev_exam --tools exomiser --limit 100
py scripts/compare_score.py compare/dev_exam
```
- **LIRICAL** runs through `scripts/lirical/Batch.java`, which loads its data once. On a test patient its results matched the official `lirical phenopacket` command to the 3rd decimal place. All 200 patients take about an hour.
- **Exomiser** takes ~1.5 minutes per patient, so it runs on the first 100.
- **First-visit and every-symptom inputs** are identical in the two runs, so the closed run reuses those results.

**Design.**
- **Patients:** 200 single-cause dev patients, one per gene.
- **Inputs:** every tool gets the same symptoms, age and sex at three points: the first 3 symptoms; those plus the answers to NextClue's 15 questions; and every symptom in the publication.
- **Symptoms only, no DNA.** Neither competitor can use DNA here without its ~60 GB variant data.
- **Ties count as broken at random.** For example, if the true gene ties with 3 others for first place, it counts as ¼ of a top-1 hit.
- **Older Exomiser data.** It's from Dec 2025, so diseases described since then can't be in it. A second table keeps only patients whose disease every tool knows: 149 of 200.

**Results, dev split, 2026-12-10** (`compare/dev_exam/results.md`, `compare/dev_closed/results.md`). Top-1 = the true gene ranked first:

| Symptoms given | NextClue | LIRICAL | Difference |
|---|---|---|---|
| First 3 symptoms | 35.8% | 44.1% | LIRICAL +8.3 points (significant) |
| 3 + answers to NextClue's 15 questions (exam answers) | 74.5% | 72.8% | no clear difference |
| 3 + answers to NextClue's 15 questions (closed answers) | 29.5% | 29.8% | no clear difference |
| Every symptom in the publication | 58.5% | 70.9% | LIRICAL +12.4 points (significant) |

The disease-known-to-all subset gives the same picture.

**What this means.**
1. **LIRICAL's symptom model ranks better than NextClue's symptoms-only model.** Given the same symptoms, it's ahead at the first visit and with every symptom. NextClue's main mode also uses candidate genes from DNA, which this test doesn't cover. Still, the symptom model itself has room to improve, and LIRICAL's likelihood-ratio approach is the obvious thing to learn from.
2. **NextClue's contribution is the questions, not the ranking.** Given NextClue's questions and answers, LIRICAL does just as well. Any tool could use the question-picker in front of its own ranking.
3. **The question gain isn't proven yet.**
   - In exam mode, a symptom the paper didn't record is answered by simulating the patient from the *same* disease annotations the tools use. This leaks the answer: both tools do better after 15 answers (~73–75%) than with every real recorded symptom (58–71%).
   - In closed mode, every unrecorded symptom counts as "no", and accuracy falls to ~30%. That's below the first visit, because many of those "no"s are wrong.
   - Real patients are between these two. Only real clinical answers can settle it, so this is the key thing a clinical study has to measure.

**With Exomiser, 2026-12-11.** These are the first 100 patients, the ones Exomiser ran on, so NextClue's and LIRICAL's numbers differ slightly from the 200-patient table above. Top-1, with 95% intervals:

| Symptoms given | NextClue | LIRICAL | Exomiser |
|---|---|---|---|
| First 3 symptoms | 32.5% [24–42] | 37.8% [30–47] | 20.1% [13–28] |
| 3 + answers to 15 questions (exam answers) | 71.0% [62–79] | 67.0% [58–76] | 34.8% [26–44] |
| 3 + answers to 15 questions (closed answers) | 27.0% [19–35] | 23.0% [15–31] | 23.8% [16–32] |
| Every symptom in the publication | 52.0% [42–61] | 66.3% [57–75] | 49.7% [40–59] |

- **Exomiser is behind on few symptoms and catches up with many.** NextClue is significantly ahead of it at the first visit (+12.5 points) and after the exam-mode questions (+36 points). With every symptom there's no clear difference.
- **The subset matters for Exomiser.** On the 79 patients whose disease Exomiser's Dec 2025 data includes, Exomiser beats NextClue with every symptom (62.9% vs 49.4%, significant). Its first-visit gap to NextClue shrinks to a difference that isn't significant (+6.9 points for NextClue). Part of its overall weakness is just its older disease list.
- **Exam answers help Exomiser much less** (35% vs ~70% for the other two). Its score is built differently (hiPhive, partly mouse and fish data), so it gains less from answers simulated from the same HPO annotations. This is more evidence that the exam-mode gain is mostly the leak, not real.
- **This is phenotype-only Exomiser.** Its real strength is combining symptoms with variants, which isn't tested here.

## Leak-free results (pre-registered, 2026-12-11)

> **Correction (2026-12-13): a third leak affects every DNA + questions number in this file.** Unrecorded symptoms are answered from other published patients with the same disease. The matched-patient profiles ("new disease in this gene") were drawn from the same patients. A question taken from a matched profile was therefore answered by that same profile. In a clean design (`scripts/leakfree_benchmark.py --matchmaker split`: answers from half the papers, matched patients from the other half; 145 dev patients, history on, 15 questions), questions add **0** top-1 (37.9% → 37.9%) and top-10 falls from 82.1% to 71.0%. The shared-patient design gives 57.2% on the same patients (+19.3 [+11.7, +26.9]). So the DNA-arm gains below (+9.9 over start) and the 65.1% in "Question cost…" are **not valid evidence** that questions help. The symptoms-only arms used no matched patients and are unaffected.
>
> What does hold, at the first visit with no questions: gene candidates (~10× top-1) and matched patients from other papers (+7.5, 35.9% → 43.4%). Two more zero-effort add-ons were tried and gave no gain: a new-disease profile borrowed from the gene's known diseases (`gene_profile_weight`) and gene constraint on known diseases (`constraint_known`). Both are off. A caveat: the pre-registered simulator counts an unmentioned symptom as half an absence, which may make answers too negative. Whether questions help needs real answers or a better-calibrated simulator. Details, and NextClue's loops compared with LIRICAL's one-pass design: `NextClue Vault/Experiments/Matched-Patient Leak and Add-ons.md`.

The benchmarks above have two leaks:
- **The patient's own paper is in the disease knowledge.** HPO's disease annotations cite the patient's own paper in 76% of cases.
- **Simulated answers come from the same knowledge.** Exam-mode answers are drawn from the same annotations the model scores with.

[PREREGISTRATION.md](PREREGISTRATION.md) fixed two experiments and their pass lines before any run. They remove both leaks:
- **Leave-one-paper-out:** every annotation citing the patient's paper is removed.
- **Answers from other patients:** unrecorded symptoms are answered from other published patients with the same disease, from other papers.

```powershell
py scripts/leakfree_benchmark.py questions --out results/leakfree_questions.csv
py scripts/leakfree_benchmark.py data      --out results/data_amount.csv
py scripts/leakfree_score.py results/leakfree_questions.csv results/data_amount.csv
py scripts/leakfree_control.py --out results/control_full_kb.csv
```

**Experiment 1: do the questions help?** (172 dev patients, one per gene). Top-1:

| | Start: 3 symptoms | After 15 NextClue questions | After 15 random questions | Every recorded symptom |
|---|---|---|---|---|
| Symptoms only, leak-free (**primary**) | 2.6% | 5.2% | 1.7% | 5.8% |
| With DNA candidates, leak-free | 41.9% | 51.7% | 38.4% | 46.5% |
| Symptoms only, own paper kept (control) | 37.1% | 29.9% | – | 56.7% |
| With DNA candidates, own paper kept (control) | 86.6% | 72.7% | – | – |

- **The primary verdict is FAIL.** The gain over the start is +2.6 points [−0.9, +6.1], against a required +10. The gain over random questions is +3.5 [+0.0, +7.0].
- **With DNA candidates, the questions help clearly.** They add +9.9 points over the start [+2.9, +16.9] and +13.4 over random questions [+5.2, +21.5]. They also beat being given every recorded symptom at once.

**Experiment 2: does more patient data help?** (86 patients). Disease profiles were re-learned from 0, 25, 50 and 100% of a pool of papers. Top-1 after questions was 7.0, 7.0, 9.3 and 7.0%. 100% vs 50% is −2.3 [−7.0, +2.3]. **Verdict: flattened.** Accuracy is near the floor, though, so this test has little power.

**What this means.**
1. **Most symptoms-only accuracy was memory, not diagnosis.** Removing the patient's own paper drops symptoms-only top-1 from 37–57% to 3–6%. The control run, with the identical pipeline and only the paper kept, shows the drop is real and not a bug.
   - For most of these rare diseases, the database's description is mostly the patient's own paper.
   - So any symptoms-only benchmark on Phenopacket Store that doesn't remove the patient's paper is inflated. That includes the head-to-head above. Published results for other tools may be affected too, if they were tested on patients whose papers are in their annotations (not checked here).
2. **Other patients' answers disagree with the paper's profile.** In the control, questions answered from other patients *lower* accuracy (37% → 30%; with DNA, 87% → 73%). The same disease presents differently from paper to paper. A profile built from one report generalizes poorly.
3. **The pre-committed pivot is to DNA-first use.** The questions are not shown to help diagnose from symptoms alone. When DNA has already narrowed the candidates, they help significantly, which is the reverse-phenotyping use.
4. **More of the same data isn't the fix.** What would help: disease profiles pooled across many patients and papers rather than one report, and real clinical answers instead of simulated ones.

## Learning from LIRICAL (dev split, 2026-12-11, not pre-registered)

The question was whether NextClue could borrow LIRICAL's method to beat both tools. LIRICAL ran on the same HPO data, so its data adds nothing new. Everything here uses the 200 head-to-head dev patients, symptoms only. These are exploratory results, tuned and scored on the same patients, except the ensemble, which is cross-validated.

```
py scripts/lirical_ideas.py score --variant base            # also: ratio, fn0.5, --set key=value
py scripts/lirical_ideas.py report                          # -> compare/dev_exam/lirical_ideas.md
py scripts/lirical_ideas.py setup_leakfree                  # both tools lose all 200 patients' papers
py scripts/compare_run.py compare/dev_leakfree --tools lirical --arms first_visit,all_recorded --threads 2 --lirical-data data_leakfree
py scripts/lirical_ideas.py score --run compare/dev_leakfree --leakfree --variant base --arms first_visit,all_recorded
py scripts/lirical_ideas.py report --run compare/dev_leakfree
```

**What was tried:**
- **LIRICAL-style partial matches** (`backoff_mode = "ratio"`). This was built from LIRICAL's public docs, not its code: LIRICAL's license is non-commercial. Here a broader annotated term counts in proportion to bg(term)/bg(parent). It was **worse** on every arm, e.g. first visit 35.8% → 30.7% top-1.
- **Diagnosis of the gap on full symptom lists.** In the 28 patients LIRICAL gets right and NextClue misses, the main cause is the **recorded-absent symptoms**: they count about 97 log-points against the right disease in total. Switching off back-off for "no" answers made it worse. A softer penalty (`answer_false_negative` 0.5) raised NextClue's all-recorded top-1 from 58.5% to 64.5%, but lowered it after questions.
- **Ensemble** (log P_NextClue + w × ln10 × log10 LR_LIRICAL, w chosen by 5-fold CV).
- **Gene background rate** (the DNA side): not tested. The simulator picks decoy genes evenly, so it can't judge it fairly.

**Results, top-1:**

| Symptoms given | LIRICAL | NextClue | Ensemble | Ensemble vs LIRICAL |
|---|---|---|---|---|
| Leaky, first visit | 44.1% | 35.8% | 47.1% | +3.0 [+0.2, +6.1] |
| Leaky, after questions (simulated answers) | 72.8% | 74.5% | 76.5% | +3.8 [+0.5, +7.2] |
| Leaky, all recorded | 70.9% | 58.5% | 70.5% | −0.4 [−2.8, +1.8] |
| **Leak-free, first visit** | 3.8% | 1.0% | 3.5% | −0.2 [−1.1, +0.8] |
| **Leak-free, all recorded** | 8.7% | 5.0% | 7.5% | −1.2 [−2.7, +0.0] |

**Verdict: no idea beats both tools once the leak is removed.**
- The ensemble's small gain exists only with the patient's paper in the data. Leak-free, it is no better than LIRICAL alone.
- Leak-free, LIRICAL still beats NextClue on symptoms alone (8.7% vs 5.0% all recorded, +3.7 [+0.7, +7.0]). That is a small, real gap worth understanding.
- The new settings are kept as options with the old defaults, so nothing about NextClue's behavior changed.

### Why LIRICAL is ahead leak-free (2026-12-12, dev, exploratory)

`scripts/lirical_gap.py` scores the leak-free head-to-head with different settings and different ways of turning diseases into a gene list. `scripts/leakfree_compare.py` compares two runs of the leak-free question test on the same 172 patients. `leakfree_benchmark.py` now takes `--set key=value` and resumes after a crash.

**What it isn't.**
- How diseases are grouped into a gene list: scoring a gene by its best disease, or using only OMIM + DECIPHER diseases as LIRICAL does, leaves the gap.
- Gene-level evidence: about 30% of patients' true diseases have no annotations left after the leak removal, and that is the same for both tools.

**What it is.** LIRICAL rewards matching a rare, specific symptom far more. NextClue's floors cap each matched symptom's evidence at about 25–50×: a 1% minimum background chance (`leak`) and a 2% false-"yes" rate (`answer_false_positive`). Two smaller differences:
- NextClue assumes 60% for annotations with no stated frequency; LIRICAL assumes 100%. Leak-free, the true disease is often left with only these.
- LIRICAL gives proportional credit for partial matches.

**Head-to-head, leak-free, top-1** ("LIRICAL-like" = `default_freq` 1.0, `backoff_mode` ratio, `leak` 0.001, `answer_false_positive` 0.002, gene = best disease):

| | LIRICAL | NextClue | NextClue LIRICAL-like |
|---|---|---|---|
| First visit | 3.8% | 1.0% | 4.2% |
| All recorded | 8.7% | 5.0% | 6.2% (top-3 14.6% vs 12.3%) |

These settings were chosen on these same 200 patients. So they were checked on the separate 172 patients of the leak-free question test (Experiment 1's design), top-1:

| Strategy | Default | LIRICAL-like | Only `default_freq` 1.0 + ratio |
|---|---|---|---|
| DNA, start | 41.9% | 47.1% (+5.2 [0.0, +10.5]) | 40.7% |
| DNA, after 15 questions | 51.7% | 52.3% (+0.6) | 50.0% |
| DNA, all recorded | 46.5% | **56.4% (+9.9 [+3.5, +16.3])** | 46.5% |
| Symptoms, start | 2.6% | 5.2% (+2.6 [+0.3, +5.5]) | 3.5% |
| Symptoms, after 15 questions | 5.2% | **1.2% (−4.1 [−7.6, −1.2])** | 0.6% (−4.7) |
| Symptoms, all recorded | 5.8% | 7.0% | 4.7% |

**Verdict.**
- The lower floors make NextClue better at **scoring a given list of symptoms**, including with DNA (+9.9 points on all recorded).
- `default_freq` 1.0 and ratio partial matches make the **question picker** worse when it works from symptoms alone.
- In the DNA-first use (DNA + questions) nothing changes, so the defaults stay as they are.
- Next test: the floors alone, without the other two.

## Question cost, age/sex tailoring and medical history (2026-12-12, dev, exploratory)

- **Question effort tiers** (`nextclue/costs.py`): 1 ask/look, 3 basic test, 10 specialist test/imaging, 30 biopsy. `cost_weight` > 0 ranks questions by information gain ÷ cost^weight.
- **Demographic filter** (`demographic_filter`): no questions about the other sex's anatomy, or ones that can't be judged at the patient's age. Wording says "your child" under 16.
- **Medical history** (`use_history`): the onset age down-weights diseases whose onset window doesn't fit (`onset_mismatch` 0.2), and past problems (recorded features dated at least 6 months before the visit) count as known "yes" answers.
- **Floors only** (`leak` 0.001, `answer_false_positive` 0.002): DNA + questions 51.7% → 40.1%. Not adopted.

Final check, leak-free, 172 dev patients, seed 21, DNA + questions, `--onset-leakfree`:

| Setup | Top-1 end | vs base | Mean effort |
|---|---|---|---|
| Base (15 questions) | 50.0% | | 39 |
| History, up to 60 questions | **65.1%** | +15.1 [+7.0, +23.3] | 155 |
| Past problems, 60 questions, pool 80 | 60.5% | +10.5 [+2.3, +18.6] | 158 |
| History + cost 0.5, 60 questions | 54.1% | +4.1 [−4.7, +12.2] | 75 |

**The 75% target was not reached.** History and more questions help significantly, but at about 4× the effort. The tuning-set 75% (60 patients) didn't hold up on 172.

### What each input adds, and cutting effort (2026-12-13, dev, exploratory)

Leak-free, 172 dev patients, seed 21, `--onset-leakfree`. "Genes" = synthetic DNA candidates (true gene + 250 decoys).

| Inputs | Top-1 | Top-10 | Effort |
|---|---|---|---|
| Symptoms + 15 questions (no genes) | 5.2% | 13.4% | 40 |
| Symptoms + history + 15 questions (no genes) | 5.2% | 17.4% | 41 |
| Genes + 3 starting symptoms | 40.7% | 84.9% | 0 |
| Genes + every recorded symptom, no questions | 45.9% | 84.9% | 0 |
| Genes + 15 questions | 50.0% | 77.9% | 39 |
| Genes + history + 15 questions | 51.7% | 81.4% | 39 |
| Genes + history + demographics + 15 questions | 49.4% | 80.2% | 39 |
| Genes + history + 15 questions, cheapest near-best (`cost_slack` 0.4) | 51.2% | 82.0% | **17** |
| Genes + history + 60 questions | **65.1%** | 83.1% | 155 |

- **Gene candidates** are by far the biggest input: about 10× top-1.
- **Questions** add +9 to +24 points over the starting symptoms, depending on how many are asked.
- **Medical history** adds +1.7 at 15 questions (not significant). It matters more at larger budgets.
- **Demographics** (sex, age at visit, deceased; `demo_weight`, `nextclue.leakfree.Demographics`, learned from other papers' patients): +2.3 before questions (significant), no gain after. Left off.
- **Ethnicity** wasn't testable: it only changes variant-frequency filtering of a real VCF, the benchmark uses synthetic candidates, and Phenopacket Store has no structured ancestry (about 24 free-text mentions). Consanguinity appears in only 11 records.
- **Effort.** `cost_slack` 0.4 asks the cheapest question within 40% of the best gain. It gives the same top-1 at 15 questions for 56% less effort, so it's now the default. It plateaus at about 55% beyond 30 questions; the plain picker keeps climbing to 65% at 60 questions.
- **Cheap first, then informative** (`cost_slack_questions` N: slack only for the first N questions) doesn't beat the plain picker at the same effort. Switching after 25 questions gives 58.1% at effort 85 (plain: 59.3% at 91) and 61.6% at 60 questions, effort 144 (plain: 65.1% at 155; −3.5 [−10.5, +3.5], not significant). Switching after 15 is worse: 56.4% at effort 148 (−8.7 [−15.1, −1.7], significant). The cheap questions spend the budget on information the plain picker would get more directly. Left off (0). To reach the most accurate answer, set `cost_slack` to 0; for a quick, cheap first pass, keep 0.4.
- **Also tried (60-patient tuning, no gain):** assuming noisier answers (−8), lowering the new-disease prior (−8 to −18; "new disease in the true gene" is a safety net when a leak-free profile fits poorly), raising it (±0), `cost_weight` (−5).
- **Why the rest fail:** about 17% of patients have the true gene outside the top 10 from the start, mostly given "new disease" by the model, and 54% of the patients whose answers come from only one other published patient are right.

`py scripts/effort_curve.py <runs>` prints top-1 / top-10 / effort at each question budget.

## Making questions help (2026-12-13, dev, exploratory, clean design)

**Why the questions hurt.** HPO frequencies match how often other published patients have a feature (when their record says yes or no), except at frequency ~1.0. Those are mostly counts like "1/1" from single case reports, yet only 76% of other patients have such features (198k patient-feature pairs). The model treated them as obligatory, so a single "no" cost the disease ~6.5×.

**Fix: `freq_shrink`** (build-time, **on by default since 2026-12-13**, n = 5; `data/knowledge_noshrink.pkl` keeps the old build) turns a count a/b into (a + n × 0.6)/(b + n); n = 5 was picked on 60 patients. On 145 dev patients, 15 questions, `--matchmaker split`, paired against the old model:

| | Top-1 | Top-3 | Top-10 |
|---|---|---|---|
| Old model: start → 15 q | 37.9 → 37.9% | 57.9 → 52.4% | 82.1 → 71.0% (−11.0, significant) |
| `freq_shrink` 5: start → 15 q | 39.3 → 42.8% | 56.6 → 61.4% | 80.0 → 79.3% |
| Shrink vs old, at 15 q | +4.8 [−2.8, +13.1] | **+9.0 [+0.7, +17.2]** | +8.3 [−0.7, +16.6] |

So the questions no longer hurt, and top-3 after questions is significantly better. The questions' own top-1 gain (+3.4) is not significant yet.

Also tried on 60 patients, none clearly better:
- a confirmation picker (`picker` "confirm": the leaders' most characteristic features), which raises precision when confident to 69% but costs top-10
- a hybrid picker
- separate noise for asked answers (`asked_false_negative` / `asked_false_positive`)
- a cap on "no" evidence (`no_evidence_cap`)
- a fairer simulator: `--unmentioned-weight 0`, which answers "unknown" when nobody recorded a symptom either way

`py scripts/question_metrics.py <runs>` prints top-1/3/10, median rank and precision when confident.

### Second system, disease text and an agreement check (2026-12-13, dev, exploratory)

Added, all off by default:
- **`sim_weight`**: a second ranking, Resnik best-match similarity between the "yes" symptoms and each disease (Phenomizer-style), blended into the gene score as log P + w × similarity.
- **`text_annotations`**: more knowledge about each disease. It finds HPO term names and synonyms in the local Mondo disease definitions (`nextclue/textmine.py`). That adds 26,945 terms over 7,280 diseases, at frequency `text_freq` 0.4, skipping negated phrases. Local data only; nothing was downloaded.
- **A bigger question pool**: `question_pool_units` 75, `candidate_questions` 600.
- **An agreement check**: the run logs `sim_top`, the similarity-only top gene. A diagnosis counts as "confirmed" when the model is confident (≥ 0.5) *and* the similarity ranking puts the same gene first.

60 tuning patients, 15 questions, top-1 (baseline 53.3%): bigger pool 53.3, similarity 0.5 → 50.0, similarity 1 → 48.3 (top-3 +5), disease text 55.0, Orphanet links 50.0, text + Orphanet 41.7.

145 dev patients, 15 questions, paired against `freq_shrink` 5 alone:

| | Top-1 | Top-3 | Top-10 | Precision when confident |
|---|---|---|---|---|
| `freq_shrink` 5 | 42.8% | 61.4% | 79.3% | 46.8% (of 64.8%) |
| + disease text | 44.8% (+2.1 [−2.8, +6.9]) | 64.8% | 82.1% | 49.5% (of 68.3%) |
| + text + similarity 1 | 44.1% (+1.4 [−3.4, +6.9]) | 63.4% | 80.7% | 49.5% |

None is significant, so none is on by default. The **agreement check is the useful part**: with disease text, confident-and-agreeing cases are right 62.5% of the time (38.6% of patients), against 49.5% for confident alone. At the first visit, it's 75% (16.6% of patients). The website could show "both methods agree" as a confidence badge.

**Online disease data (Orphanet, 2026-12-14).** `data/orphanet/` holds two files from orphadata.com (CC BY 4.0): `en_product4.xml` (clinical signs) and `en_product9_prev.xml` (prevalence). `nextclue/orphanet.py` adds two options:
- `orphanet_signs` copies Orphanet's symptom lists onto the matching OMIM entries (Mondo exact matches): 60,418 terms, 2,132 diseases.
- `prevalence_weight` adds a prevalence prior.

On 60 tuning patients, top-1 after 15 questions, against a 53.3% baseline:

| Option | Top-1 |
|---|---|
| Signs | 45.0% |
| Prevalence 0.25 | 41.7% |
| Prevalence 0.5 | 50.0% |
| Signs + prevalence | 48.3% |

No gain, so both stay off. The likely reasons:
- Orphanet's "very frequent" classes bring back over-confident "no" penalties.
- Every benchmark patient has a rare disease, so a prevalence prior can't help here.

## More common diseases (2026-12-13, dev, exploratory)

Options, both off by default, applied by `nextclue.rarity.apply_disease_options`:
- **`gene_links "all"`** adds the 2,675 diseases whose only gene links are POLYGENIC or UNKNOWN in `genes_to_disease.txt`. These are susceptibility entries (rheumatoid arthritis, celiac disease, psoriasis, multiple sclerosis…) and, mostly, Orphanet's own entries for Mendelian disorders.
- **`common_weight`** is a prior for the 30 diseases that the Mondo Disease Ontology (CC BY 4.0) doesn't tag rare and that have an ICD-10 code: diabetes, schizophrenia, osteoporosis, several cancers… Requiring ICD-10 matters: most untagged diseases are newly described ultra-rare syndromes.

The decoy gene pool stays Mendelian, so arms are paired. Clean design (`--matchmaker split`), 145 dev patients, history on:

| Arm | DNA, start | DNA + 15 q | Symptoms only, all recorded |
|---|---|---|---|
| Base | 37.9% | 37.9% | 6.2% |
| `gene_links all` | **53.1%** (+15.2 [+8.9, +22.1]) | 39.3% (+1.4, n.s.) | 6.9% |
| + `common_weight` 3 | same | same | same |

- **Accuracy doesn't drop.** The gain is mostly a second (Orphanet) profile of the true disorder. It's largest for diseases with only one other published patient (35% → 58%). Orphanet annotations cite ORPHA ids, not papers, so leave-one-paper-out can't remove them: treat +15 as an upper bound.
- **The prevalence prior has no effect:** none of Phenopacket Store's ~10,000 patients has one of the 30 common diseases. So whether patients with common diseases do better can't be tested with this data.

## What to report (your results table)

**Single-cause patients:**
- Top-1 and top-5 accuracy after 0, 3, 5 and 10 questions, with confidence intervals
- Average number of questions to reach 90% confidence
- Calibration (ECE)
- False second-cause rate

**Two-cause patients:**
- Both genes in the top 5
- The exact pair ranked as the #1 explanation

**Splits:**
- Age group (< 2, 2–10, > 10 years) for H3
- `realistic` vs `closed` simulation for H5

Also report the recall chart (`*_recall.png`).

---

## Honest limitations (put these in your write-up)

- **Circularity.** Many HPO annotations were curated from the same papers as the Phenopacket Store cases, so absolute accuracy will look better than it would on new patients. The comparisons between strategies are still fair, because every strategy has the same advantage.
- **Synthetic candidate genes.** Phase 1 decoys are random disease genes with made-up variant scores. Real exomes contain harder decoys, such as genes with overlapping symptoms.
- **Synthetic two-cause patients.** These are two published patients merged into one. That is useful for testing the machinery, but it is not a real cohort. Also test on published real dual-diagnosis cases.
- **Single-cause cases only from the store.** Cases with two genes listed are skipped when loading.

## Upgrades once Phase 1 works (in order)

1. **Real candidate genes.** Take a 1000 Genomes VCF, add the case's real variant, and run Exomiser. Convert its per-gene output into `candidates.tsv` (`gene`, `score`, `zygosity`) and load it with `genotype.load_candidates_tsv`.
2. **Real dual-diagnosis cases** from published papers (AJHG 2024 developmental disorders; Orphanet J Rare Dis 2026) as a separate test set.
3. **Calibration layer.** Fit isotonic regression on dev predictions and apply it on test.
4. **Question costs.** Weight information gain by how expensive each question is (ask < exam < lab test < imaging).
5. **Structural, splice and repeat variants** in the candidate list, as part of the Phase 2 data work.

## License and data

The code is under the MIT license (`LICENSE`). The data is not included: the download scripts fetch it from its sources, each under its own terms (HPO, Phenopacket Store, ClinVar, gnomAD, MONDO, Orphanet CC BY 4.0, and others). LIRICAL and Exomiser are separate programs under their own licenses and are not part of this repository.

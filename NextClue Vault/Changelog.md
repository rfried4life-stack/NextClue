---
tags: [log]
---
# Changelog

What was done on NextClue, newest first.

## 2026-12-14: Bug fixes and first public release prep
- **Website input checks:** non-numeric, NaN or out-of-range age, onset age and max questions now return a clear 400 message instead of a server error; malformed JSON and non-object bodies too. Sex is limited to FEMALE / MALE / unknown; symptom and history lists ignore non-text entries. Checked with bad-input requests and 12 full example runs (no crashes).
- Unused imports removed from `scripts/fit_pacing.py`; `pyflakes` is clean. All tests pass.
- README: the H6 row moved back into the hypotheses table; clone instructions; a License and data section.
- Git: `.gitignore` now also excludes `compare/` and `tools/`; MIT `LICENSE` added. See [[Open Questions]] ("Publish on GitHub").

## 2026-12-14: Orphanet clinical signs and prevalence tested (no gain)
- **Downloaded** from orphadata.com into `data/orphanet/`, both CC BY 4.0:
  - `en_product4.xml`, 45.7 MB: clinical signs with frequency classes
  - `en_product9_prev.xml`, 15.4 MB: prevalence classes
- **New `nextclue/orphanet.py`** adds two options, both off by default:
  - `orphanet_signs` copies Orphanet's symptom lists onto the OMIM entries for the same disease, using Mondo exact matches. That's 60,418 terms; 2,132 diseases gained new terms.
  - `prevalence_weight` sets a prior of (prevalence / median)^w; 5,684 diseases have a prevalence figure.
- **Also added:** `RawAnnotations.add_terms` and `Knowledge.with_prevalence`; the test `test_orphanet` passes.
- **60 tuning patients, top-1 after 15 q** (baseline 53.3%):

| Option | Top-1 |
|---|---|
| Signs | 45.0% |
| Prevalence 0.25 | 41.7% |
| Prevalence 0.5 | 50.0% |
| Signs + prevalence | 48.3% |
| Signs + disease text | 45.0% |

- Precision when confident dropped too. Not confirmed on 145 patients, since none beat the baseline. See [[Second System and Disease Text]].

## 2026-12-13: Second system, disease text, agreement check; freq_shrink on by default
- **`freq_shrink` 5 is now the default**. `knowledge.pkl` rebuilt; the rebuilt baseline reproduces the earlier shrink run exactly.
- **Added, all off by default:**
  - `sim_weight`: Resnik similarity as a second ranking.
  - `text_annotations`: HPO terms mined from local Mondo disease definitions, 26,945 terms over 7,280 diseases (`nextclue/textmine.py`, `RawAnnotations.add_text`).
  - A bigger question pool.
  - `sim_top` logging and an agreement-check column in `scripts/question_metrics.py`.
- **Results, 145 dev patients, 15 q, clean design:**
  - Disease text: +2.1 top-1 [−2.8, +6.9], not significant.
  - Text + similarity: +1.4.
  - Bigger pool: no change (60 patients).
- **Agreement check:** confident + similarity agrees is right 62.5% (vs 49.5% for confident alone); 75% at the first visit.
- Orphanet downloads were not done yet.
- Tests added (`test_similarity_and_text`); all pass. README section added. See [[Second System and Disease Text]].

## 2026-12-13: Web server restarted with frequency shrinkage
- `freq_shrink` 5 turned on by default and rebuilt `data/knowledge.pkl` (backups: `data/knowledge_noshrink.pkl`, `data/evidence_backup.pkl`). The web server on port 8000 was restarted so it loads the new file; "Try a published patient" responds normally after the restart.

## 2026-12-13: Making questions help (clean design)
- **Diagnosis.** Questions hurt because HPO counts from single case reports ("1/1", "2/2") make features look obligatory. 198k patient-feature pairs sit at annotated frequency ~1.0, but other patients have those features only 76% of the time. So one "no" cost a disease ~6.5×.
- **Fix: `freq_shrink`** (build-time, off by default). It shrinks count frequencies toward 0.6 with n pseudo-patients; n = 5 was picked on 60 patients.
- **145 dev patients, 15 questions, vs the old model:** top-1 +4.8 [−2.8, +13.1], **top-3 +9.0 [+0.7, +17.2]**, top-10 +8.3 [−0.7, +16.6]. Questions no longer hurt (top-10 flat instead of −11.0), but their own top-1 gain (+3.4) isn't significant.
- **Also tried (no clear gain):** confirmation and hybrid pickers (`picker`; confirm raises precision when confident to 69%), separate noise for asked answers (`asked_false_*`), a cap on "no" evidence (`no_evidence_cap`), and a fairer simulator (`--unmentioned-weight 0`). See [[Making Questions Help]].
- New `scripts/question_metrics.py`; `Belief.set_answer(..., asked=True)`; test `test_question_variants`. All tests pass. Defaults unchanged.

## 2026-12-13: More common diseases tested
- New options (defaults unchanged): `gene_links` "all" adds 2,675 diseases with POLYGENIC or UNKNOWN gene links; `common_weight` sets the prior for 30 common diseases (Mondo: not rare + ICD-10). New `nextclue/rarity.py`, `Knowledge.with_gene_links` / `with_rarity`. The decoy pool stays Mendelian.
- Clean design, 145 dev patients: **accuracy doesn't drop.** Extra links +15.2 [+8.9, +22.1] at the first visit with DNA, +1.4 after 15 questions (not significant), symptoms-only +0.7. The gain is mostly Orphanet's own entry for the true disorder. It may be partly a leak (Orphanet annotations can't be removed by paper). The common-disease prior did nothing: no Phenopacket Store patient has one of the 30. See [[More Common Diseases]].
- Test `test_common_diseases`. All tests pass.

## 2026-12-13: "Try a published patient" made leak-free
- `web/server.py` `api_example` now matches the clean benchmark design:
  - the patient's paper is removed from symptom and onset knowledge
  - unrecorded answers come from other patients (half A) or "Don't know"
  - matched patients come only from half B, never from the same paper
  - it picks a patient that has half-A patients elsewhere
- `new_session` takes `kb`, `exclude_paper` and `mm_pool`. Real patients are unchanged. `index.html`: the banner and "From record" tooltip explain the answer source.
- **Check, 20 examples:** right gene first 14/20 at the start, 8/20 after questions, top-10 15/20. Answers are mostly "no", so questions often hurt. That matches the clean benchmark. Tests pass. See [[Website]].
- Server on port 8000 restarted with the new code. A test request returned the new leak-free banner.

## 2026-12-13: "Is 'Try a published patient' accurate?" answered: inflated
- No code changes. The website example uses the full knowledge (own paper included), exam-mode answers from the same HPO table, and matched patients that exclude only the same case, not its paper. Fixed the same day (entry above).

## 2026-12-13: Planned: make questions help (clean design)
- Idea: questions should help by confirming the expected features. To run after the common-diseases runs. Plan:
  - diagnose which answers hurt the true gene
  - fairer simulator: unmentioned = unknown
  - confirmation mode, then confirm-then-discriminate
  - asymmetric answer noise learned from data
  - a strong "yes" on rare features only
  - a bound on negative evidence
  - candidate-anchored picking
  - lab and imaging questions
  
  Report top-1/3/10, median rank and precision when confident.

## 2026-12-13: "In real use, is the patient's paper in the database?" answered
- No code changes. Usually no: a new patient's case isn't published yet, so leak-free is the realistic setting and the leaky numbers mostly measure memory. Exceptions: a published relative, re-analysis of a case published elsewhere, or a later visit.
- Leak-free is slightly **pessimistic**. `without_papers` drops a whole paper (and any annotation co-citing it), so a cohort paper's other patients are lost too, and 4.7% of diseases lose everything. Real use sits between the two numbers, much closer to leak-free. A fairer "leave-one-patient-out" fix: subtract the patient from count frequencies (7/13 → 6/12) instead of dropping the paper. Added to [[Open Questions]].

## 2026-12-13: Zero-effort add-ons, NextClue's loops vs LIRICAL, and a third leak
- **Leak found.** In the DNA + questions test, simulated answers came from the same published patients as the matched-patient profiles. With them kept apart (`--matchmaker split`, 145 patients, 15 q), questions add **0** top-1 (37.9% → 37.9%; top-10 82.1% → 71.0%). The leaky design gives 57.2% (+19.3 [+11.7, +26.9]). The earlier DNA + questions gains (+9.9, and 65.1% vs 50.0%) are withdrawn. See [[Matched-Patient Leak and Add-ons]].
- **Add-ons tested:** a gene profile for "new disease" (`gene_profile_weight`) and gene constraint on known diseases (`constraint_known`, a stand-in for LIRICAL's gene background). Neither gains in the clean design. Both are off.
- **Legitimate zero-effort help:** matched patients at the first visit, +7.5 top-1 (35.9% → 43.4%). The best clean setup is gene candidates + matched patients with no questions: about 43% top-1 and 92% top-10.
- Loops analyzed against LIRICAL's one-pass likelihood-ratio design (in the new note).
- Caveat: the simulator counts unmentioned symptoms as half absent, which may make answers too negative. Real answers are needed to settle whether questions help.
- New `--matchmaker` option in `scripts/leakfree_benchmark.py`; test `test_gene_profile_and_constraint`. All tests pass. The 65.1% figure is no longer valid.

## 2026-12-13: Planned: more common diseases
- Goal: add slightly more common diseases for wider use, and check whether accuracy drops. To start after the six 60-patient runs. Plan: more common genetic conditions, an optional prevalence prior (default off), and a paired leak-free with/without test.

## 2026-12-13: "Does LIRICAL use clinical data?" answered
- No code changes. No patient-level clinic data. LIRICAL is not trained at all. Its symptom knowledge is HPO, the same as NextClue's. ClinVar (clinical-lab submissions) is the one clinically sourced input; gnomAD is population data. Its paper validated on 384 published case reports with variants spiked into VCFs, so the same paper leak may apply ([[Data Leaks]]). Noted in [[Learning from LIRICAL]].

## 2026-12-13: "Would real clinic data increase accuracy?" answered
- No code changes. Likely yes, but because the data is a different kind, not because there's more of it ([[Data Amount Experiment]] was flat). Seven open questions only real data can settle. Summary in [[Open Questions]] ("Real clinic data?").

## 2026-12-13: "What does LIRICAL have that NextClue doesn't?" answered
- No code changes. Feature list added to [[Learning from LIRICAL]] ("What LIRICAL has that NextClue lacks").
- Main gaps: uncapped evidence from rare, specific matches; a per-gene background rate in the genotype score; built-in variant annotation (Jannovar + Exomiser's frequency/pathogenicity data) instead of relying on what's already in the VCF; a published, outside-validated track record.

## 2026-12-13: "Is it better than LIRICAL?" answered
- No code changes. **On symptom ranking, no:** LIRICAL leads leak-free (all recorded symptoms 8.7% vs 5.0% top-1) and with leaks (66.3% vs 52.0%). After 15 question answers the two don't clearly differ ([[Head-to-Head]]).
- **The DNA + questions setting (65.1%) has never been run against LIRICAL.** LIRICAL needs a real VCF, while the benchmark uses synthetic gene candidates. That comparison is still open ([[Open Questions]]).

## 2026-12-13: Cheap first, then informative: tested, no gain
- New `cost_slack_questions` N: `cost_slack` only for the first N questions, then the plain picker. `choose_question(belief, n_asked)`; the runner and the website pass the count.
- 172 patients, 60 questions: switching after 25 gives 61.6% at effort 144 and after 15 gives 56.4% at 148. Plain gives 65.1% at 155. At equal effort the switch is no better than plain. Details: [[Question System Improvements]].
- Default stays 0 (off), so the website didn't need a restart.
- Test extended: `test_demographics_and_slack` checks the switch. It also now compares against a plain picker (cost_slack 0), because the default changed to 0.4. All tests pass.

## 2026-12-12: Which folders a GitHub repo needs
- Checked: the core (`nextclue/`, `web/`, `tests/`) never touches `tools/` or `compare/`. Only the head-to-head scripts (`compare_run.py`, `lirical_ideas.py`, `lirical_gap.py`) use them. The tests build their own tiny fixture, so they need no `data/`.
- Publish list and what to leave out: [[Open Questions]] ("Publish on GitHub?").

## 2026-12-12: More data, "I don't know", reading papers, GitHub
- Questions answered, no code changes:
  - **More clinical data for symptoms only:** more of the same kind of data didn't help ([[Data Amount Experiment]]). Profiles pooled across many patients and papers might, but that's untested.
  - **"I don't know" mode:** not built. It needs a calibration check first (is the stated confidence right once the patient's paper is removed?).
  - **Reading other papers:** HPO annotations already are curated paper-reading. An AI literature reader would need the same leave-one-paper-out guard.
- Measured the size: `phenotype.hpoa` holds 286,651 annotations on 12,880 diseases; Phenopacket Store ~8,900 cases; `data/` 875 MB; `compare/` ~17.9 GB; `tools/` ~26 GB; code ~7,100 lines.
- GitHub readiness checked: not yet a git repo, no LICENSE file, and `.gitignore` doesn't exclude `compare/` or `tools/`. See [[Open Questions]].

## 2026-12-12: "Is NextClue actually effective?" answered
- No code changes. Answer, from the vault's results: symptoms-only diagnosis **isn't shown to work** leak-free (2.6–5.8% top-1, behind LIRICAL's 8.7%). The **DNA-first** use helps: questions add +9.9 over the start and +13.4 over random, and history + 60 questions reach 65.1% vs 50.0%. All answers are simulated, so there's no evidence yet on real patients.
- [[NextClue]] "Where it stands" now includes the 2026-12-12 question-system result.

## 2026-12-13: What each input adds; cheaper questions
- 172-patient breakdown in [[Question System Improvements]]: gene candidates ~10× top-1; questions +9 to +24; history small at 15 questions; demographics +2.3 before questions only (off); ethnicity not testable with this data.
- New `cost_slack` (default **0.4**): the cheapest question within 40% of the best gain. Same top-1 at 15 questions (51.2% vs 51.7%), 56% less effort. Website restarted with it.
- New demographic prior `demo_weight` / `demo_parts` and `nextclue.leakfree.Demographics`; `Case.deceased` read from vitalStatus.
- New `scripts/effort_curve.py`: top-1 / top-10 / effort at each question budget.
- No gain: noisier-answer model, lower or higher `p_new_disease`.
- Test added: `test_demographics_and_slack`. All tests pass.

## 2026-12-12: Question cost, age/sex tailoring, medical history
- New [[Question System Improvements]]: effort tiers (`nextclue/costs.py`), `cost_weight`, `demographic_filter`, patient-specific wording, medical history (`use_history`, `history_parts`, `onset_fit`, past problems), `question_pool_units`.
- Floors-only test: DNA + questions 51.7% → 40.1% (significant drop), so the floors stay at 0.01 / 0.02.
- Tuning (60 patients): past problems help (+10), more questions help most (60 questions + history: 75.0% vs 48.3%), and cheap-first loses ~5 points at a fixed question count.
- [[Website]]: medical history inputs, worded questions with effort tiers, effort so far. Checked in the browser.
- Tests added: `test_costs_and_demographics`, `test_onset_history`.
- Final 172-patient check: history + 60 questions **65.1%** vs 50.0% base (+15.1, significant; ~4× effort). **75% not reached.** Cheap-first (0.5) 54.1% at half that effort.

## 2026-12-12: Glossary of test kinds
- Added a "Floors" entry to [[Glossary]].
- Added "Kinds of test" to [[Glossary]]: unit, smoke, benchmark, leaky vs leak-free, the question test, control, head-to-head, tuning, floors-only, strategies. (Question-system work is still running; logged when it finishes.)

## 2026-12-12: Why LIRICAL is ahead leak-free
- New `scripts/lirical_gap.py` and `scripts/leakfree_compare.py`. `leakfree_benchmark.py` gained `--set key=value` and now resumes after a crash (a worker died at patient 100 on low memory).
- Cause: NextClue's floors (`leak` 0.01, `answer_false_positive` 0.02) cap the evidence from rare symptom matches. It isn't how diseases are grouped into genes.
- LIRICAL-like settings: +9.9 top-1 with DNA + all recorded (significant), but symptoms-only questions get worse (5.2% → 1.2%). Defaults unchanged. Details: [[Learning from LIRICAL]]. Tests pass.

## 2026-12-11: Learning from LIRICAL tried
- New `scripts/lirical_ideas.py` and new config options `backoff_mode`, `ratio_min_depth` and `backoff_for_no`. All defaults are unchanged. `compare_run.py` gained `--lirical-data`.
- LIRICAL-style partial matches: worse. Softer "no" answers help on full lists but hurt after questions. Ensemble: +3.0 / +3.8 over LIRICAL with the leak, but no gain leak-free (−0.2 / −1.2). Gene background rate: not testable with the simulator.
- Leak-free head-to-head (`compare/dev_leakfree`, LIRICAL `data_leakfree`): LIRICAL 3.8% / 8.7%, NextClue 1.0% / 5.0% top-1.
- Details: [[Learning from LIRICAL]]. Tests pass.

## 2026-12-11: Idea — learn from LIRICAL to beat both
- Question asked: can NextClue borrow LIRICAL's method and data to beat itself and LIRICAL? Answer: yes, on its **method** (LIRICAL used our same HPO data, so its phenotype data adds nothing new). Four candidates recorded in [[Open Questions]]: LR-style handling of unexplained symptoms, a NextClue + LIRICAL ensemble, LIRICAL as the scorer under NextClue's question picker, and a gene background rate for the DNA side. Nothing built yet.
- The website (background task) stopped with exit code 4; restart with `py web/server.py --port 8000`.

## 2026-12-11: Vault kept current with every change
- **New rule:** every change to NextClue gets a changelog entry, and the affected notes are updated. See [[Ground Rules]].

## 2026-12-11: Obsidian vault
- This vault was created: home note [[NextClue]], plus Systems, Experiments and Reference notes.

## 2026-12-11: Leak-free experiments run, with a control
- [[Leak-Free Question Test]]: **FAIL** on the primary symptoms-only measure. Top-1 went from 2.6% to 5.2% after 15 questions (+10 required). With DNA candidates, 41.9% → 51.7%, significantly better than random questions.
- [[Data Amount Experiment]]: **flattened.** Top-1 was 7.0, 7.0, 9.3 and 7.0% at 0, 25, 50 and 100% of the learning data.
- **Control run** (`scripts/leakfree_control.py`): the same patients with the patient's own paper kept give 37% / 57%. So the collapse is real, not a bug. See [[Data Leaks]].
- Results written into `README.md` and [[Pre-registration]]. The pivot goes to [[Direction]].
- `tests/test_nextclue.py`: the end-to-end benchmark test now uses 2 workers (7 crashed when memory ran low). All tests pass.

## 2026-12-11: Exomiser finished; head-to-head scored
- Exomiser 15.1.0 ran on 100 patients × 4 inputs. It crashed twice from low memory (other programs held ~16 GB), and the run resumed each time. See [[External Tools]].
- Three-way results added to [[Head-to-Head]] and `README.md`.

## 2026-12-11: Three causes, confidence, recommended questions
- Three-cause hypotheses (`p_three_causes` 0.05), confidence on gene sets, and the pacing table. See [[Recommended Questions]].
- When confident, NextClue names the right genes 220 of 223 times.

## 2026-12-10: Pre-registered leak-free experiments built
- `nextclue/leakfree.py`: leave-one-paper-out annotations, the cohort answerer, learned frequencies.
- `nextclue/knowledge.py`: `parse_hpoa`, `propagate`, `Knowledge.with_annotations`. A rebuild is identical to the stored knowledge base.
- `nextclue/simulate.py`: the new **cohort** answer mode. See [[Simulator]].
- `scripts/leakfree_benchmark.py`, `scripts/leakfree_score.py`, `PREREGISTRATION.md`. Two design-bug deviations were found in a 3-patient smoke test and logged.

## 2026-12-10: Head-to-head with LIRICAL
- Downloaded Java 21, LIRICAL 2.4.2 and Exomiser 15.1.0 with its 2512 data into `tools/` (with your approval).
- `scripts/compare_export.py`, `compare_run.py`, `compare_score.py`, `scripts/lirical/Batch.java`.
- Scoring is tie-aware for every tool. NextClue now logs `true_better` / `true_tied` (`nextclue/runner.py`).
- Results: LIRICAL is ahead at the first visit (+8.3) and with every symptom (+12.4). After questions there's no clear difference.

## 2026-12-10: Two causes fixed
- A benchmark artifact in merged patients was fixed. Pairs are now formed with every candidate. `p_two_causes` = 0.10.
- Both genes in the top 5 went from 53% to 83%. See [[Multiple Causes]] and [[Tuning Log]].

## 2026-12-09: New-disease settings tuned
- Gene evidence (gnomAD, mouse, tissue), matchmaking partial credit, `p_new_disease` 0.25. See [[New Disease Detection]].

## Earlier
- Built the model, question picker, benchmark, [[Website]], VCF reading with ancestry and consanguinity ([[Variants and VCF]]), and disorder descriptions with a care guide ([[Disease Info and Care Guide]]).

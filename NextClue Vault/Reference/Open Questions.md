---
tags: [reference]
---
# Open Questions

Known weaknesses and undecided choices. Newest first within each group.

## Undecided
- **Show a "both methods agree" badge on the website?** (2026-12-13) When the model is confident and the similarity ranking agrees, it's right 62.5% of the time after 15 q (38.6% of patients), vs 49.5% for confident alone; 75% at the first visit. See [[Second System and Disease Text]].
- **Turn on the extra gene links (`gene_links` "all") by default and on the website?** (2026-12-13) No accuracy loss, +15.2 at the first visit. Part of that may be leak: Orphanet's annotations can't be removed by paper. Testing common diseases needs patients who have them; Phenopacket Store has none. Per-disease prevalence would need Orphanet's `en_product9_prev` download. See [[More Common Diseases]].
- **Leave-one-patient-out instead of leave-one-paper-out?** Real use: the patient's own paper is almost never in the database, but the other patients from a cohort paper are. `without_papers` drops the whole paper, so leak-free numbers are somewhat pessimistic. Option: for count frequencies (e.g. 7/13), subtract only this patient's features (6/12), and drop the paper only when it's a single-patient report or the frequency isn't a count. Would give a fairer realistic number.
- **Real clinic data?** Asked 2026-12-13. Likely yes, through *different kinds* of data, not more case reports: many-patient symptom frequencies, real answer noise, real exomes (gene background, ancestry, fair LIRICAL test), and unsolved cases (calibrate `p_unsolved` and confidence). Needs a clinical partner, ethics approval and a data-use agreement; real patient data must never go to outside APIs or into this folder without that. Measured accuracy may go *down* at first, since clinic cases are messier and leak-free.
- **An "I don't know" answer?** Abstain when the top explanation's confidence is below a threshold. Leak-free top-1 is so low that symptoms-only would almost always abstain. First check whether the confidence is calibrated leak-free (ECE, and accuracy vs. coverage).
- **Pooled profiles from many papers or an AI literature reader?** More single-paper patient data was flat ([[Data Amount Experiment]]). Review articles and GeneReviews pool many patients and might generalize better. Any source would need the patient's paper removed.
- **How many questions, at what effort?** On 172 patients, history + 60 questions reaches 65.1% (vs 50.0%) at ~4× the effort; cheap-first (0.5) 54.1% at ~2×. 75% was not reached. `cost_slack` 0.4 (now default) keeps 15-question accuracy at 56% less effort but plateaus near 55%. Cheap first, then the plain picker (`cost_slack_questions` 15/25) was tested: no gain at equal effort. Open: what would actually get past 65%? The biggest loss is the ~17% of patients whose true gene starts outside the top 10.
- **Do questions help at all once the matched-patient leak is removed?** (2026-12-13) In the clean split design: no, 37.9% → 37.9% over 15 questions, top-10 down 11 points. Is the simulator too negative (unmentioned symptoms count as half absent)? Try counting unmentioned symptoms as unknown, or test on real answers. Until then, the numbers in the item above are not valid evidence. See [[Matched-Patient Leak and Add-ons]].
- **DNA + questions vs LIRICAL?** Never compared. LIRICAL needs a real VCF; the benchmark uses synthetic candidates. A fair test would give both tools the same synthetic VCFs (patient variant added to a background exome), leak-free.
- **Ethnicity / consanguinity:** untested. Phenopacket Store has no structured ancestry, and the benchmark has no real VCFs. Testing needs real exomes with known ancestry. See [[Question System Improvements]].
- **Are question costs right?** The tiers are a heuristic from HPO branches and word lists, not clinician-checked.
- **Lower the floors?** Answered no (2026-12-12): the floors alone cut DNA + questions from 51.7% to 40.1%. Earlier note: LIRICAL is ahead because NextClue's floors cap the evidence from rare symptom matches. With `leak` 0.001 and `answer_false_positive` 0.002 (plus `default_freq` 1.0 and ratio), DNA + all recorded gains +9.9, but symptoms-only questions get worse. Next test: the floors alone, ideally with separate noise for recorded symptoms vs question answers. See [[Learning from LIRICAL]].
- **Gene background rate** (as LIRICAL uses on the DNA side): needs realistic decoys (real exomes, or variants sampled from gnomAD) to test fairly. LIRICAL's own file is under a non-commercial license.
- **How reliable are recorded-absent symptoms?** A softer "no" helped on full publication records but hurt with simulated answers. Real clinical answers are needed to set it.
- **Redesign the main benchmark for the DNA-first use?** The [[Direction]] pivot means the headline number should be "DNA candidates + questions, leak-free", not symptoms only.
- **Re-run the head-to-head leak-free?** LIRICAL and Exomiser could also get leave-one-paper-out knowledge. Exomiser's data can't easily be edited, though; LIRICAL's `data_same/` can. See [[Head-to-Head]].
- **Final test-split runs.** The test split is still untouched. Which design gets the one-time final runs, now that the leaky design is known to be inflated?

## Decided
- **Publish on GitHub:** yes, public, MIT license (2026-12-14). The repo holds `nextclue/`, `scripts/`, `web/`, `tests/`, this vault, `README.md`, `PREREGISTRATION.md`, `requirements.txt`. Left out: `data/` (downloadable), `results/`, `compare/`, `tools/` (third-party programs, including LIRICAL's non-commercial files), `.venv/`. Optional later: key `results/*.csv` and `compare/*/results.md` as evidence.
- **Orphanet clinical signs / prevalence:** downloaded 2026-12-14 and tested; no gain on 60 patients, left off. A prevalence prior may still matter on real clinic patients. See [[Second System and Disease Text]].
- **`freq_shrink` 5 on by default:** yes (decided 2026-12-13). `knowledge.pkl` rebuilt, website restarted. See [[Making Questions Help]].

## Known weaknesses
- **Symptom ranking** is worse than LIRICAL's likelihood ratios. See [[Bayesian Model]].
- **Three causes:** it often stops before naming the last cause (exact set 8.9%). See [[Multiple Causes]].
- **Profiles from one paper don't generalize:** answers from other patients lowered accuracy in the control. See [[Data Leaks]].
- **Simulated answers only.** No real clinical answers yet.
- **Pacing table** was fitted on leaky simulations. See [[Recommended Questions]].
- **Tuning log values** were all chosen on leaky data. Some may change under leak-free tuning. See [[Tuning Log]].
- **Variants:** no structural variants, CNVs, SpliceAI or GRCh37, and no benchmark by ancestry. See [[Variants and VCF]].
- **Small samples:** 86–200 patients, so differences under ~10–15 points are noise.

## Housekeeping
- `tools/dl/` still holds the JDK, LIRICAL and Exomiser zips (can be deleted to save space).
- `tools/exomiser-data/2512_hg19/` is a placeholder assembly (no genome database). See [[External Tools]].
- Many old `results/` smoke and tuning CSVs could be archived.

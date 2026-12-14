# Pre-registration: leak-free test of NextClue's questions, and the data-amount experiment

Written 2026-12-10, **before** either experiment was run. Nothing below may be changed after
seeing results. Any later change goes in a dated "Deviations" section at the end, with the reason.

## Why
The head-to-head comparison with LIRICAL (README, "Head-to-head") showed two leaks that may
explain NextClue's apparent question gain:
1. For 76% of Phenopacket Store patients, their own paper is cited in HPO's disease annotations.
2. In "exam" mode, unrecorded symptoms are answered by simulating the patient from the same HPO
   profiles the model uses.

## Experiment 1: do NextClue's questions help without the leaks?

**Leak fixes**
- Leave-one-paper-out: for each test patient, every HPO annotation citing the patient's paper is
  removed, including annotations that also cite another source. Other patients from the same paper
  are also removed from the matchmaker database.
- Cohort answers: a symptom the patient's record does not mention is answered from OTHER published
  patients with the same disease, from other papers: P(yes) = (had + 0.25) / (had + recorded
  without + 0.5 x didn't mention + 0.5). "Unknown" if no other patient exists. Then the usual
  noise: 10% of present symptoms answered "unknown", 3% of answers wrong.

**Patients.** Dev split, single-cause, one patient per gene (seed 21), limited to patients whose
disease has at least one patient from another paper. Expected about 170.

**Strategies.** Symptoms only (pheno_only, pheno_random, pheno_static) and with DNA candidates
(nextclue, random, static; 150 known-disease decoys + 100 unknown-gene decoys). 3 starting
symptoms, 15 questions.

**Primary endpoint.** Symptoms-only top-1 accuracy for the true gene (ties counted as broken at
random), after 15 NextClue questions.

**Pass line.** NextClue's questions are judged to help if BOTH hold:
- (a) top-1 after 15 NextClue questions minus top-1 at the start is >= 10 percentage points, with
  the paired 95% bootstrap interval excluding 0;
- (b) top-1 after 15 NextClue questions minus top-1 after 15 random questions is > 0, with the
  paired 95% bootstrap interval excluding 0.

**Secondary (reported, not pass/fail).** The same for the DNA mode; top-5; comparison with every
recorded symptom given at once; how many answers were "unknown".

**Pre-committed interpretation.** If (a) or (b) fails, NextClue's question-asking is not shown to
help, and the project pivots to reverse phenotyping of uncertain variants rather than re-tuning
until it passes.

## Experiment 2: does more patient data make NextClue more accurate?

**Design.** Papers are split by a hash of their PMID into an answer pool A and a learning pool L.
Test patients come from A, with answers from other A papers (as in Experiment 1). Every HPO
annotation citing an L paper is removed, then disease profiles are re-learned from the patients in
a fraction of L: 0%, 25%, 50%, 100% (nested). f = (had + f_hpo) / (had + without + 0.5 x didn't
mention + 1), where f_hpo is what the remaining HPO annotations say. A symptom HPO doesn't list is
added if at least 2 learning patients had it. Reference arm: plain HPO with only the test paper removed.

**Patients.** Dev split, single-cause, one per gene (seed 22), with at least one other A-paper
patient of the same disease.

**Endpoint.** Symptoms-only top-1 after 15 NextClue questions, at each fraction.

**Pre-committed interpretation.**
- If top-1 at 100% exceeds top-1 at 50% with the paired 95% interval excluding 0, more patient data
  is still helping, and collecting more is worthwhile.
- If not, the curve has flattened. More of this kind of data is not the bottleneck, and effort goes
  to the method (likelihood-ratio scoring) and to real clinical answers instead.

## Deviations
- **2026-12-10, before any full run (found in a 3-patient smoke test).** Experiment 2, "every HPO
  annotation citing an L paper is removed", now means: for each disease, annotations citing an L
  paper that contributes usable patients *of that disease*. Some cited papers have no usable
  patients (e.g. two-gene cases), so removing their annotations deleted information that 100%
  learning could never restore, and 100% would not mean "all the data". This fixes a design bug; it
  was not prompted by results (the smoke test had 3 patients and 3 questions).
- **2026-12-10, same smoke test.** Experiment 2: a symptom HPO doesn't list is added if at least
  **1** (not 2) learning patient had it. With 2, a disease known from a single case report could
  never be re-learned (0 annotations even at 100%), whereas HPO curators annotate single reports.
  Design bug, not result-driven.
- **2026-12-11, operational only.** Both runs used fewer worker processes than the default (2 for
  Experiment 1, 1 for Experiment 2) because the machine ran out of memory. Every patient has a
  fixed seed, so results don't depend on the number of workers.

## Results (2026-12-11, recorded after the runs; the design above is unchanged)
- **Experiment 1: FAIL.** 172 patients. Symptoms-only top-1: 2.6% at the start, 5.2% after 15
  NextClue questions, 1.7% after 15 random questions, 5.8% with every recorded symptom.
  - (a) +2.6 points [-0.9, +6.1]: not met.
  - (b) +3.5 points [+0.0, +7.0]: not met; the lower bound doesn't exclude 0.
  - Secondary, with DNA candidates: 41.9% at the start, 51.7% after questions, 38.4% with random
    questions. Questions vs start: +9.9 [+2.9, +16.9]. Questions vs random: +13.4 [+5.2, +21.5].
- **Experiment 2: flattened.** 86 patients. After-questions top-1: 7.0% (0%), 7.0% (25%),
  9.3% (50%), 7.0% (100%). 100% vs 50%: -2.3 [-7.0, +2.3].
- **Control (added after the results, not pre-registered).** Run to rule out a bug in paper
  removal: the same 172 patients and pipeline with the patient's own paper NOT removed
  (`scripts/leakfree_control.py`).
  - Symptoms-only top-1: 37.1% at the start, 29.9% after questions, 56.7% with every recorded
    symptom. With DNA: 86.6% at the start, 72.7% after questions.
  - The collapse is therefore real: it comes from removing the patient's own paper.
- **Per the pre-committed interpretation,** the symptoms-only question-asking is not shown to help.
  The project pivots to the DNA-first use (reverse phenotyping), where the secondary result is
  positive.

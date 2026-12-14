---
tags: [experiment]
---
# Head-to-Head

NextClue against the two free tools clinics use most for symptom-based gene ranking, **LIRICAL 2.4.2** and **Exomiser 15.1.0**, on identical patients. Setup: [[External Tools]].

## Design
- **Patients:** 200 dev single-cause patients, one per gene (seed 11). Exomiser was too slow for all of them (~1.5 min per patient), so it ran on the first 100.
- **Inputs:** every tool gets the same symptoms, age and sex at three points:
  - **first visit:** 3 symptoms
  - **after questions:** plus the answers to NextClue's 15 questions, in exam mode and in closed mode
  - **all recorded:** every symptom in the paper
- **Symptoms only, no DNA.** The competitors would need ~60 GB of variant data.
- **Same annotations:** LIRICAL uses NextClue's own `phenotype.hpoa` (`data_same/`). Exomiser uses its Dec 2025 data, so a second table keeps only diseases every tool knows.
- **Scoring:** ties broken at random for every tool, plus a paired bootstrap of the differences.

## Results: 100 patients, all three tools (top-1)
| Symptoms given | NextClue | LIRICAL | Exomiser |
|---|---|---|---|
| First 3 symptoms | 32.5% | 37.8% | 20.1% |
| + 15 answers (exam) | 71.0% | 67.0% | 34.8% |
| + 15 answers (closed) | 27.0% | 23.0% | 23.8% |
| Every recorded symptom | 52.0% | **66.3%** | 49.7% |

- **LIRICAL ranks best from symptoms.** On all 200 patients it's ahead at the first visit (+8.3) and with every symptom (+12.4), both significant.
- **After questions,** NextClue and LIRICAL don't clearly differ. The questions help any tool.
- **NextClue beats Exomiser** at the first visit (+12.5) and after exam questions (+36).
  - On the 79 patients whose disease Exomiser knows, Exomiser wins with every symptom (62.9% vs 49.4%).
  - Its overall weakness is partly its older disease list.
- **Exam answers lift Exomiser much less** (35% vs ~70%). Its score is built from other data, which is more evidence that exam answers leak ([[Data Leaks]]).
- **This is phenotype-only Exomiser.** Its real strength, symptoms plus variants, isn't tested.

## Caveat
All three tools' symptom knowledge includes the patients' own papers, so these absolute numbers are inflated. See [[Data Leaks]]. A leak-free head-to-head is an [[Open Questions|open question]].

Files: `compare/dev_exam/results.md`, `compare/dev_closed/results.md`. Code: `scripts/compare_*.py`. Commands: [[Commands]].

## Follow-up
- Leak-free rerun and ensemble: see [[Learning from LIRICAL]]. Leak-free top-1 with all recorded symptoms: LIRICAL 8.7%, NextClue 5.0%.

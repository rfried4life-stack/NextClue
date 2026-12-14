---
tags: [system]
---
# Website

A local web app for trying NextClue. Code: `web/server.py` (Python standard library only) and `web/index.html`.

```powershell
py web/server.py --port 8000
```
Open http://localhost:8000; startup takes about 10 s. For other devices on your Wi-Fi, use `--host 0.0.0.0` and `http://<this PC's IP>:8000`. Sessions live in memory and are lost when the server stops.

## Features
- **Enter a patient.**
  - Search symptoms by name or HP id, and set age, sex, genetic ancestry and consanguinity.
  - Upload a **VCF**, paste candidate genes (`GENE score zygosity`), or both. Leave both empty to rank every disease from symptoms alone.
- **Try a published patient.** A random Phenopacket Store case, with the real gene hidden among 250 decoys. Leak-free (see below). "From record" answers from the case report or other published patients, and the answer is revealed at the end.
- **Medical history (optional).** The age symptoms began, and past problems (searched like symptoms). Past problems count as known "yes" answers, and the onset age down-weights diseases that usually start at a very different age. The summary line shows both.
- **Question wording and effort.** Each question is phrased for the patient ("your child" under 16), shows its effort tier (ask or look / basic test / specialist test or imaging / biopsy), and keeps a running "effort so far". See [[Question System Improvements]].
- **Answering.** Yes / No / Don't know (keys Y / N / U), plus Undo. It stops at 90% confidence or the question limit; "Ask 5 more" continues.
- **[[Recommended Questions]]** box.
- **Side panel.** The leading explanations (1–3 causes, new disease, unsolved), the gene ranking, which symptoms each cause explains, and the **exact variant** for each gene ([[Variants and VCF]]).
- **Disease panel.** Click a disease: description, typical features, care guide, trials, links ([[Disease Info and Care Guide]]).

## "Try a published patient" is leak-free (fixed 2026-12-13)
Until 2026-12-13, `api_example` used the leaky setup ([[Data Leaks]]): the full knowledge with the patient's own paper, exam-mode answers from the model's own HPO table, and matched patients that only excluded the same case. Now it matches the clean benchmark (`--matchmaker split`):
- **Knowledge:** a per-example copy with the patient's paper removed from symptoms and onset (`without_papers` + `onsets_without`). `RawAnnotations` loads at startup; startup is still ~9 s.
- **"From record":** the case report when it says; otherwise other published patients with the same disease, from half A of the other papers (`Cohort.answerer`, mode `cohort`); otherwise "Don't know".
- **Matched patients:** only from half B, never from the patient's paper.
- **Which patient:** one whose disease has at least one half-A patient elsewhere, so answers aren't all "Don't know".
- **On screen:** the banner says the paper is removed and where unrecorded answers come from.
- **Still mildly optimistic:** the true gene's score is Beta(5,2) vs decoys' Beta(2,4), and decoys are drawn evenly.

**Check (40 examples, scratch script, 2026-12-13).** Second run of 20, after the patient filter: right gene first 14/20 at the start, 8/20 after the questions, in the top 10 15/20. The true disease lost annotations in 17 of 20. Answers are mostly "no", the too-negative simulator caveat in [[Matched-Patient Leak and Add-ons]], so questions often push the right gene down. That's the honest current state.

Real (non-example) patients are unchanged: full knowledge and all matched patients, which is correct for an unpublished case.

## Input checks (2026-12-14)
- Age and onset age must be numbers from 0 to 120, and max questions 1 to 100; otherwise the page shows a plain message (HTTP 400). Malformed requests also get a 400, never a server error.
- Sex outside FEMALE / MALE counts as unknown. Non-text entries in the symptom and history lists are ignored.

## Privacy
- The VCF is read on the machine running the server and **never sent anywhere**.
- Only the disease name and gene symbol go to ClinicalTrials.gov.

See [[Ground Rules]].

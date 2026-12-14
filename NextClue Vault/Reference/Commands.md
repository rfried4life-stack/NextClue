---
tags: [reference]
---
# Commands

Run from the repository root.

## Set up (once)
```powershell
py -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
py scripts/download_data.py --extras
py scripts/download_variant_data.py
py scripts/download_disease_info.py
py scripts/build_knowledge.py
py scripts/build_variant_db.py
py scripts/build_disease_info.py
```

## Test (after every code change)
```powershell
py tests/test_nextclue.py
```

## Website
```powershell
py web/server.py --port 8000
```

## Benchmark (dev only while tuning)
```powershell
py scripts/run_benchmark.py --n 20 --split dev --out results/smoke.csv
py scripts/summarize.py results/smoke.csv
```
Useful flags:
- `--sim exam|sparse|closed`, `--dual 0.25`, `--triple 0.15`, `--holdout 0.4`
- `--max-q 15`, `--workers N`, `--set name=value`

## Leak-free experiments
```powershell
py scripts/leakfree_benchmark.py questions --out results/leakfree_questions.csv
py scripts/leakfree_benchmark.py data --out results/data_amount.csv
py scripts/leakfree_score.py results/leakfree_questions.csv results/data_amount.csv
py scripts/leakfree_control.py --out results/control_full_kb.csv
```

## Head-to-head
```powershell
py scripts/compare_export.py --n 200 --sim exam --out compare/dev_exam
py scripts/compare_run.py compare/dev_exam --tools lirical
py scripts/compare_run.py compare/dev_exam --tools exomiser --limit 100 --heap 3g
# Learning from LIRICAL (see README for the leak-free steps)
py scripts/lirical_ideas.py score --variant base
py scripts/lirical_ideas.py report
py scripts/lirical_gap.py --arm all_recorded --set leak=0.001 answer_false_positive=0.002
py scripts/leakfree_benchmark.py questions --workers 1 --strategies pheno_only,pheno_static,nextclue,static --out results/X.csv --set leak=0.001
py scripts/leakfree_compare.py results/leakfree_questions.csv results/X.csv
py scripts/compare_score.py compare/dev_exam
```

## Question system tuning
```powershell
py scripts/leakfree_benchmark.py questions --workers 1 --max-patients 60 --seed 31 --strategies nextclue --max-q 60 --onset-leakfree --out results/tune/q_X.csv --set use_history=true
py scripts/leakfree_compare.py results/tune/q_base.csv results/tune/q_X.csv
```
```powershell
py scripts/effort_curve.py results/final/q_base.csv results/final/q_hx_q60.csv --strategy nextclue
```
`--max-patients` limits the run; `--onset-leakfree` removes the patient's paper from onset data too. Use `--matchmaker split` for a clean DNA + questions test: answers from half the papers, matched patients from the other half. The default `any` lets them share patients ([[Matched-Patient Leak and Add-ons]]). See [[Question System Improvements]].

## Memory
The development PC has 16 GB. Exomiser and the experiments crash when other memory-heavy programs are open at the same time. Use `--workers 1–2` and run one heavy job at a time. See [[External Tools]].

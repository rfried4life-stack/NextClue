---
tags: [experiment]
---
# Tuning Log

Every setting tried, on the **dev split only**, with exam-mode answers. The full tables are in `README.md` (Step 4). **All of these numbers are on leaky data:** see [[Data Leaks]].

## 2026-12-09: new-disease settings
120 dev patients (60 hidden-gene, 60 normal), seed 0.

| Setting | Hidden gene #1 | Flagged | Confident-wrong | Normal #1 |
|---|---|---|---|---|
| Before (no gene evidence) | 8% | 8% | 4% | 98% |
| + gnomAD / mouse / tissue evidence | 18% | 22% | 3.3% | 92% |
| + matchmaking partial credit | 33% | 33% | 3.3% | 90% |
| + `matchmaker_pseudocount` 2 → 0.5 | 42% | 43% | 3.3% | 92% |
| **+ `p_new_disease` 0.15 → 0.25 (chosen)** | **60%** | **65%** | 3.3% | 95% |

The confirmation run on 200 new dev patients held: 50% #1, 85% top 5, 1.7% confident-wrong. See [[New Disease Detection]].

## 2026-12-10: two causes
Fixes are in [[Multiple Causes]]. `p_two_causes`:

| Value | Both genes top-5 | Exact pair #1 | False 2nd cause (static) |
|---|---|---|---|
| 0.05 | 78% | 43% | 6.7% |
| **0.10 (chosen)** | 77% | 48% | 8.3% |
| 0.20 | 82% | 52% | 10% |

Above 0.10 the gains are within noise and add false second causes. 0.10 is also near the real rate (~5%).

## 2026-12-11: three causes and confidence
- `p_three_causes` 0.01 / 0.03 / 0.06 tried; **0.05** chosen.
- Confidence was moved from "most likely gene set" (too strict) to "leading genes". See [[Bayesian Model]].
- The pacing table was fitted. See [[Recommended Questions]].

## Rules
- Change one value at a time, and keep a log of every try.
- **Never tune on test.**
- With 60 patients per group, differences under ~15 points are noise.

Related: [[Config Values]], [[Benchmark Design]]

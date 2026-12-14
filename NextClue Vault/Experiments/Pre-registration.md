---
tags: [experiment, preregistered]
---
# Pre-registration

`PREREGISTRATION.md` (dated 2026-12-10) fixed the design, endpoints, pass lines and consequences **before any full run**. This stops re-tuning until a test passes.

## What it fixes in advance
- [[Leak-Free Question Test]]: primary endpoint, symptoms-only top-1 after 15 questions; pass lines (a) and (b).
- [[Data Amount Experiment]]: 100% vs 50% decides "still rising" or "flattened".
- **Consequences:** if Experiment 1 fails, pivot to reverse phenotyping. If Experiment 2 flattens, put effort into the method and into real clinical answers.

## Deviations (all logged with reasons)
1. **2026-12-10, smoke test:** Experiment 2 removes only L papers that contribute usable patients of that disease. A design bug, not driven by results.
2. **2026-12-10, smoke test:** a new term needs ≥ 1 learning patient, not 2. A design bug.
3. **2026-12-11, operational:** fewer worker processes (2 and 1) because memory ran out. The results don't depend on it, since every patient has a fixed seed.

## Results section (added 2026-12-11)
- Experiment 1: **FAIL** on the primary measure; the DNA secondary was positive.
- Experiment 2: **flattened.**
- Control: added after the results and marked as **not pre-registered**.

Related: [[Direction]], [[Data Leaks]]

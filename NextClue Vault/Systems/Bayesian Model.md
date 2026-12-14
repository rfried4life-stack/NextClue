---
tags: [system]
---
# Bayesian Model

The core of NextClue: a probability for every explanation of the patient, updated after each answer. Code: `nextclue/model.py`.

## Hypotheses
- `()`: **unsolved**. None of the candidate genes is the cause. Prior `p_unsolved` = 0.25.
- `(A)`: **one cause**, a (disease, gene) unit.
- `(A, B)`: **two causes**. Each of the top 30 units is paired with every other candidate, and the best 5,000 pairs are kept. The pairs share `p_two_causes` = 0.10 of the prior.
- `(A, B, C)`: **three causes**, grown from the best 100 pairs. The triples share `p_three_causes` = 0.05.
- **New disease in gene X** (`disease = -1`). See [[New Disease Detection]].

Details on two and three causes: [[Multiple Causes]].

## Prior for one cause
prior ∝ variant score × (inheritance fits? 1 : 0.02) ÷ number of diseases for that gene.

For example, a single heterozygous variant in a recessive gene is heavily down-weighted. Variant scores come from [[Variants and VCF]] or a candidate list.

## Symptom likelihood
- **Noisy-OR for several causes:** P(present | A, B) = 1 − (1 − pA)(1 − pB)(1 − leak).
- **The leak is per symptom:** max(0.01, the symptom's average frequency across diseases).
  - So matching "developmental delay" is weak evidence, and matching a rare finding is strong.
  - It also stops diseases with hundreds of annotations from "explaining" everyone.
- **Answers are noisy:** P("no" | present) = 0.15 and P("yes" | absent) = 0.02. Without this, one wrong "no" wipes out the true diagnosis; that was the main bug in the first trial run.
- **Age-aware "no":** for a "no", the probability is multiplied by P(onset ≤ age). A "no" before the usual onset barely counts. A "yes" before onset is still possible (floor 0.2).

## Onset age (medical history, 2026-12-12)
With `use_history`, each disease is weighted by whether the age the symptoms began fits its usual onset window: 1 if it fits, `onset_mismatch` (0.2) if not, and the average if the disease has no recorded onset. On its own it didn't help in tuning. See [[Question System Improvements]].

## Confidence
- Confidence is on the **set of genes**, not on the exact disease. Hypotheses naming the same genes are summed, because a gene's related diseases often can't be told apart and the gene is what a lab confirms.
- **Leading genes:** each is ≥ 50% likely. Confidence = the weakest leader's probability, capped by the most likely other gene.
- It stops at 90% (`stop_confidence`).
- **Result:** when confident, the named genes were right **220 of 223** times ([[Tuning Log]]).

## Known weakness
The symptom model ranks worse than LIRICAL's likelihood ratios given the same symptoms ([[Head-to-Head]]). See [[Open Questions]].

Related: [[Question Picker]], [[Knowledge Base]], [[Config Values]]

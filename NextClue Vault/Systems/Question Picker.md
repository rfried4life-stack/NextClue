---
tags: [system]
---
# Question Picker

Chooses the next symptom to ask about. Code: `nextclue/questions.py`.

## How
1. Gather the symptoms linked to the current leading candidates.
2. Keep the 300 where the leaders disagree most (`candidate_questions`).
3. For each, compute the **expected information gain**: how much the answer is expected to shrink the uncertainty over the [[Bayesian Model]]'s hypotheses.
4. Discount it by the chance of an "unknown" answer (`p_unknown_answer` = 0.3).
5. Ask the highest.

Answers are Yes / No / Don't know. "Don't know" changes nothing.

## Cost, age and sex (2026-12-12)
- Each symptom has an effort tier: 1 ask/look, 3 basic test, 10 specialist/imaging, 30 biopsy (`nextclue/costs.py`). With `cost_weight` > 0 the score is gain ÷ cost^weight. It's off by default: at the same question count it lost ~5 points.
- **`cost_slack` 0.4 (default since 2026-12-13):** ask the cheapest question whose gain is within 40% of the best. Same top-1 at 15 questions, 56% less effort.
- **`picker` (2026-12-13):**
  - "ig" (default) asks the most informative question.
  - "confirm" asks about the leading `confirm_units` explanations' most characteristic features: frequent in them, rare overall.
  - "hybrid" asks the most informative of those features.
  - Confirm raises precision when confident but not accuracy. See [[Making Questions Help]].
- **`cost_slack_questions` N (off):** slack only for the first N questions, then the plain picker (`choose_question(belief, n_asked)`). Tested on 172 patients: no better than plain at equal effort; switching after 15 is significantly worse at 60 questions.
- `demographic_filter` drops the other sex's anatomy and age-impossible questions (off by default; no accuracy change).
- Questions are worded for the patient ("Has your child had…" under 16), and the stem matches the tier.
- The pool comes from the leading `question_pool_units` (25) explanations.
See [[Question System Improvements]].

## Does it help?
| Test | Result |
|---|---|
| Old benchmark (leaky), vs random questions | Large gains, but inflated: see [[Data Leaks]] |
| [[Leak-Free Question Test]], symptoms only | **Not shown to help** (+2.6 points; the pass line was +10) |
| [[Leak-Free Question Test]], with DNA candidates | **Helps:** +9.9 over the start, +13.4 over random questions |
| [[Head-to-Head]] | Given NextClue's questions and answers, LIRICAL does as well as NextClue, so the questions are tool-independent |

**Conclusion:** the questions are most useful **after a DNA test has narrowed the candidates**, when the choice is between a few genes. See [[Direction]].

Related: [[Recommended Questions]], [[Simulator]]

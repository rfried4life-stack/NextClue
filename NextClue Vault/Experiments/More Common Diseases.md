---
tags: [experiment]
---
# More Common Diseases

2026-12-13. Goal: add slightly more common diseases, for wider use, and check whether that lowers accuracy. Dev split, clean design (`--matchmaker split`, [[Matched-Patient Leak and Add-ons]]), 145 patients, seed 21, history on, 15 questions, paired. Results: `results/final/q_cd_*.csv`.

## What was available locally (no downloads)
- [[Knowledge Base]] links a gene to a disease only when `genes_to_disease.txt` says **MENDELIAN**. That gives 6,489 diseases on 4,808 genes.
- **2,675 more diseases** have only POLYGENIC (582 rows) or UNKNOWN (8,423 rows) links. They include susceptibility entries (rheumatoid arthritis, celiac disease, psoriasis, multiple sclerosis, ADHD, osteoporosis) and, mostly, **Orphanet's own entries** for Mendelian disorders. HPO labels Orphanet's gene links "UNKNOWN", e.g. Lafora disease (NHLRC1) and tuberous sclerosis (TSC2).
- **How common:** the Mondo Disease Ontology (CC BY 4.0, `data/mondo.obo`) tags rare diseases.
  - Its threshold is lenient: lupus counts as rare.
  - Many newly described ultra-rare syndromes lack the tag only because registries haven't caught up. Of the 809 untagged diseases, most were brand-new syndromes (Stolerman, STAD).
  - So **"common" = matched in Mondo, not tagged rare, AND has an ICD-10 code**. That gives **30 diseases**, e.g. type 1 and type 2 diabetes, schizophrenia, osteoporosis, atopic eczema, Hashimoto thyroiditis, polycystic ovary syndrome, and bladder/ovarian/endometrial/cervical cancer.
- No per-disease prevalence numbers are on disk. Orphanet's prevalence file (`en_product9_prev`) would need a download, so it wasn't used.

## Options added (defaults unchanged)
- `gene_links` = `"mendelian"` (default) or `"all"`: adds the POLYGENIC and UNKNOWN links. The decoy gene pool stays the Mendelian one, so runs stay paired.
- `common_weight` = 1 (default): the prior weight of the 30 common diseases.
- Both are applied by `nextclue.rarity.apply_disease_options` (benchmark only; the website still uses `knowledge.pkl` as built).

## Results (top-1, top-10 in brackets)
| Arm | DNA, start | DNA + 15 questions | Symptoms only, all recorded |
|---|---|---|---|
| Base (Mendelian links) | 37.9% (82.1%) | 37.9% (71.0%) | 6.2% (12.4%) |
| + extra links (`gene_links` all) | **53.1%** (88.3%) | 39.3% (78.6%) | 6.9% (19.3%) |
| + extra links + common ×3 | 53.1% (88.3%) | 39.3% (78.6%) | 6.9% (19.3%) |
| Common ×3 only | 37.9% (81.4%) | 37.9% (70.3%) | 6.2% (12.4%) |

- **Accuracy doesn't drop.**
  - Extra links: **+15.2 [+8.9, +22.1]** at the first visit with DNA (significant).
  - After 15 questions: +1.4 [−7.6, +10.3]. The questions undo most of the start gain; see [[Matched-Patient Leak and Add-ons]].
  - Symptoms-only: +0.7 top-1, +6.9 top-10.
- **The prevalence prior does nothing here.** None of the ~10,000 Phenopacket Store patients has one of the 30 common diseases. So "do patients with common diseases do better?" **can't be tested** with this data.
- **Where the gain comes from:** 101 of the 145 true genes gained an extra disease, mostly Orphanet's entry for the same disorder. That's a second profile of the true disease. 25 patients moved to top-1 and 3 dropped out of it. Decoys gained links too (2,909 of 4,808 pool genes), so the comparison is fair on that side.
- **Possible leak.**
  - Orphanet's annotations cite ORPHA ids, not PubMed ids, so leave-one-paper-out can't remove them. The patient's own paper may have shaped them.
  - The gain is largest where the disease has the fewest other published patients: 1 other patient 35.4% → 58.3%; 2–5: 32.7% → 50.0%; 6+: 46.7% → 51.1%.
  - That pattern fits a leak, but it also fits "thin profiles gain most from a second source". Treat +15 as an upper bound.
- Runtime: about 35% slower (951 s vs 702 s).

## Verdict
- Adding the extra links **doesn't lower accuracy, and probably raises it**. In real use the Orphanet profile exists whether or not it's leaky in the benchmark.
- Defaults are unchanged pending a decision. Turning it on for the website means applying `apply_disease_options` when `knowledge.pkl` is loaded.
- A real test of common diseases needs patients who have them. Phenopacket Store has none.

Related: [[Knowledge Base]], [[Data Leaks]], [[Config Values]], [[Open Questions]]

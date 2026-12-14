---
tags: [reference]
---
# Data Sources

All public, downloaded into `data/` by the download scripts ([[Commands]]). **Write down the release versions** (`#version` / `data-version` lines) in any results.

| Data | Used for | Note |
|---|---|---|
| **HPO** `hp.obo`, `phenotype.hpoa` | Symptoms and disease annotations ([[Knowledge Base]]) | hpoa release 2026-09-02; matching `hp.json` 2026-09-01 for LIRICAL |
| `genes_to_disease.txt` | Gene → disease units | |
| **Phenopacket Store** | Published patient cases for the benchmark | ~8,900 cases; 76% cite a paper also in HPO's annotations ([[Data Leaks]]) |
| **gnomAD** gene constraint (LOEUF) | New-disease prior | `--extras` |
| **MGI** mouse knockout phenotypes | Organ systems a gene affects | `--extras` |
| **Human Protein Atlas** tissue expression | Organ systems | `--extras` |
| **ClinVar** GRCh38 VCF (~200 MB) | Variant significance → `data/clinvar.sqlite` | [[Variants and VCF]] |
| **RefSeq Select** gene coordinates (UCSC) | Gene for each variant → `data/genes_hg38.tsv` | |
| **MONDO** (CC BY 4.0, ~53 MB) | Disease definitions | [[Disease Info and Care Guide]] |
| **GeneReviews** index | Links for 1,787 genes | |
| **ClinicalTrials.gov** (live) | Trials per disease | Only disease name + gene symbol are sent |

Head-to-head tool data (Exomiser 2512, LIRICAL's data): [[External Tools]].

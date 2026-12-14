---
tags: [system]
---
# Disease Info and Care Guide

What the [[Website]] shows when you click a disease. Code: `nextclue/diseaseinfo.py`. Data: `data/disease_info.pkl`, built by `scripts/build_disease_info.py`.

## Contents
- **Definition** from MONDO with its source, or an auto-summary from HPO. Definitions cover 68% of diseases.
- **Typical features** from HPO.
- **General care guide:**
  - confirming the diagnosis
  - which specialists and evaluations fit the organ systems involved
  - genetic counseling by inheritance
  - the kinds of treatment that exist for genetic conditions
- **Live ClinicalTrials.gov studies**, open ones first.
- **Links:** OMIM, Orphanet, MONDO, GeneReviews (1,787 genes), MedlinePlus.

## Rules
- The guide is **general and educational**, marked "not medical advice". GeneReviews' Management section and the patient's own doctors are the reference for treatment.
- No specific drugs or doses, and no gene-edit design. See [[Ground Rules]].
- Only the disease name and gene symbol are sent to ClinicalTrials.gov.

Tests: `tests/test_diseaseinfo.py`. Related: [[Data Sources]]

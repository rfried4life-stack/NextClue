---
tags: [reference]
---
# Ground Rules

Standing decisions for the project.

## Scope
- **Research prototype.** Not a medical device, and not for decisions about real patients.
- NextClue stops at a **molecular diagnosis** and pointers to care and trials.
- **No gene-editing or CRISPR design:** no edit targets, no guide sequences.
- **No specific drug or dose recommendations.**
- The care guide stays **general and educational**, marked "not medical advice". See [[Disease Info and Care Guide]].

## Privacy
- Patient data (VCF, symptoms) **never leaves the machine**.
- Only the **disease name and gene symbol** go to ClinicalTrials.gov.

## Research honesty
- **Tune only on the dev split.** The test split stays untouched until the final runs, once each.
- **Pre-register** pass lines before running. Log every deviation with its reason. See [[Pre-registration]].
- **Report failures** as failures. Don't re-tune until something passes.
- Report results under all answer modes, since the honest answer is the range ([[Simulator]]).

## Working
- Don't commit or publish without asking.
- Run the tests after every code change ([[Commands]]).
- **Update this vault with every change:** a [[Changelog]] entry plus the affected notes (since 2026-12-11).
- Large downloads and generated files (`data/`, `results/`, `compare/`, `tools/`) stay out of the git repository.

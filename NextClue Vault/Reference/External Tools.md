---
tags: [reference]
---
# External Tools

Everything for the [[Head-to-Head]] lives in `tools/`. Nothing is installed system-wide.

## Java 21
Eclipse Temurin 21.0.13.1+2 in `tools/jdk/`.

## LIRICAL 2.4.2
- In `tools/lirical/lirical-cli-2.4.2/`. Its data is fetched with `lirical download -d data`.
- **`data_same/`:** a copy with NextClue's own `phenotype.hpoa` and the matching `hp.json` (2026-09-01), so both tools use identical annotations.
- **`scripts/lirical/Batch.java`** loads the data once and runs every patient. On a test patient it matched the official `lirical phenopacket` command to the 3rd decimal.
- 200 patients take about an hour.

**Fixed problem:** it wrote no rows at first. HPO version mismatch: HP:0001104 isn't in newer `hp.json`.

## Exomiser 15.1.0
- In `tools/exomiser/exomiser-cli-15.1.0/`. Data in `tools/exomiser-data/2512_phenotype/` (`2512_phenotype.mv.db`, 20 GB).
- Run with the PHENOTYPE_ONLY preset (OMIM + hiPhive).
- **`application.properties`:**
  - data directory → `tools/exomiser-data`
  - `hg19.data-version=2512`
  - Caffeine cache (`maximumSize=60000`)
- **Placeholder assembly:** Exomiser won't start without a genome, even for symptoms only. `tools/exomiser-data/2512_hg19/` has:
  - LIRICAL's `hg19_ensembl.ser` renamed `2512_hg19_transcripts_ensembl.ser`
  - empty variant and ClinVar stores from `scripts/exomiser/EmptyStore.java`
  - The missing genome database only logs a harmless RegulatoryFeatureDao error.
- **Speed:** ~1.5 min per patient plus ~3 min startup, so it ran on 100 patients.

**Fixed problems:**
- "Assembly hg19 not supported" until the placeholder was switched from hg38 to hg19.
- Batch files must not start lines with `analyse`.
- **Memory crashes (2026-12-11):**
  - Three times, Windows ran out of committed memory: "paging file is too small".
  - Other programs held ~25 GB of committed memory.
  - Runs are resumable, since finished patients are kept. Use one JVM at `--heap 3g`.
  - Each run's log is in `compare/<run>/exomiser/<input>.log`.

## Downloads
The zips are still in `tools/dl/` ([[Open Questions]]).

---
tags: [system]
---
# Variants and VCF

Turns a patient's sequencing file (GRCh38 `.vcf` or `.vcf.gz`) into candidate genes, and shows the exact variant behind each. Code: `nextclue/variants.py`.

## Steps
1. **Read.**
   - Splits multi-allelic sites and reads genotypes. Phased variants on the same copy of a gene aren't counted as two hits.
   - Keeps only PASS calls.
   - In males, X outside the pseudoautosomal regions and Y count as hemizygous.
2. **Annotate.**
   - Gene and consequence come from VEP or SnpEff annotation if present, otherwise from RefSeq Select coordinates.
   - ClinVar significance and stars, by exact position and allele (`data/clinvar.sqlite`, 4.6 M variants).
   - gnomAD frequency, CADD and REVEL from the VCF if present.
3. **Ancestry.**
   - Rarity is judged in the **patient's own population**: African, Latino, Ashkenazi Jewish, East Asian, Finnish, Middle Eastern, European or South Asian. Unknown ancestry uses the highest population frequency.
   - **Consanguinity** gives homozygous variants a modest boost.
4. **Score.** Each variant gets a 0–1 prioritization score with plain-English evidence, each piece marked strong / moderate / supporting / against. This is **not** an ACMG classification; a lab does that.
5. **Gene calls.** One per gene: homozygous, hemizygous, compound heterozygous or heterozygous. These become the [[Bayesian Model]]'s candidates.

## Limitations
- **Effect on the protein.** Without VEP and a reference genome, a coding single-base change can't be called missense or synonymous, unless ClinVar lists it.
- **Population frequency** comes only from the VCF itself (or old values for ClinVar variants). Per-population gnomAD for every gene is too large to download.
- **Not covered:** structural variants and CNVs, SpliceAI, GRCh37.
- **Not benchmarked by ancestry:** Phenopacket Store has no ancestry field.

## Example
`scripts/make_example_vcf.py` makes a synthetic VCF with two planted causes, SCN1A and CFTR (`web/examples/`).

Related: [[Website]], [[Data Sources]]

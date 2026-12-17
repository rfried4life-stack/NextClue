"""Variant step 2: turn the downloads into lookup files (takes ~2 minutes).

  data/clinvar.vcf.gz          -> data/clinvar.sqlite   (table clinvar, index on chrom,pos)
  data/ncbiRefSeqSelect.txt.gz -> data/genes_hg38.tsv   (one row per gene symbol)

genes_hg38.tsv coordinates are 1-based and inclusive (UCSC's 0-based starts get +1);
cds_start = cds_end = 0 marks a non-coding gene. Exon lists are comma-separated, in genomic order.
The ClinVar release date is stored as PRAGMA user_version (YYYYMMDD). Column mc holds ClinVar's own
most severe molecular consequence (e.g. missense_variant): the only missense-vs-synonymous call
available for a ClinVar-listed variant when the patient VCF has no VEP/SnpEff annotation.
To save ~110 MB, hgvs is stored compactly (NULL for plain SNVs, no chromosome accession);
twentygenes.variants.expand_hgvs() rebuilds the full CLNHGVS. Unplaced contigs are skipped.
"""
import argparse
import gzip
import os
import sqlite3
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from twentygenes.variants import GRCH38_ACC, most_severe, norm_chrom  # noqa: E402

STARS = {
    "practice_guideline": 4,
    "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "criteria_provided,_conflicting_classifications": 1,
    "criteria_provided,_conflicting_interpretations": 1,
    "criteria_provided,_single_submitter": 1,
}

GENE_COLS = ["gene", "chrom", "strand", "tx_start", "tx_end", "cds_start", "cds_end",
             "exon_starts", "exon_ends"]


def compact_hgvs(chrom, pos, ref, alt, hgvs):
    """Store CLNHGVS without what can be rebuilt (twentygenes.variants.expand_hgvs): NULL for the
    plain SNV form 'NC_...:g.<pos><ref>><alt>', else drop the standard chromosome accession."""
    if not hgvs:
        return None
    acc, _, body = hgvs.partition(":")
    if acc != GRCH38_ACC.get(chrom):
        return hgvs
    return None if body == f"g.{pos}{ref}>{alt}" else body


def norm_sig(raw: str) -> str:
    """ClinVar CLNSIG -> pathogenic | likely_pathogenic | uncertain | likely_benign | benign
    | conflicting | other. Only the germline classification before any '|' counts."""
    s = raw.split("|")[0].lower()
    if s.startswith("conflicting"):
        return "conflicting"
    if s.startswith("pathogenic/likely_pathogenic"):
        return "likely_pathogenic"      # the weaker of the two agreeing labels
    if s.startswith("pathogenic"):
        return "pathogenic"
    if s.startswith("likely_pathogenic"):
        return "likely_pathogenic"
    if s.startswith("uncertain_significance"):
        return "uncertain"
    if s.startswith("benign/likely_benign") or s.startswith("likely_benign"):
        return "likely_benign"
    if s.startswith("benign"):
        return "benign"
    return "other"


def build_clinvar(src, out, batch=50000):
    t0 = time.time()
    final, out = out, out + ".building"
    if os.path.exists(out):
        os.remove(out)
    con = sqlite3.connect(out)
    con.execute("PRAGMA journal_mode=OFF")
    con.execute("PRAGMA synchronous=OFF")
    con.execute("CREATE TABLE clinvar (chrom TEXT, pos INTEGER, ref TEXT, alt TEXT, gene TEXT, sig TEXT,"
                " stars INTEGER, af REAL, clinvar_id INTEGER, hgvs TEXT, mc TEXT)")
    sql = "INSERT INTO clinvar VALUES (?,?,?,?,?,?,?,?,?,?,?)"
    rows, n, date = [], 0, 0
    with gzip.open(src, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line[0] == "#":
                if line.startswith("##fileDate="):
                    date = int(line.strip().split("=")[1].replace("-", "") or 0)
                continue
            f = line.rstrip("\n").split("\t", 8)
            alt = f[4]
            chrom = norm_chrom(f[0])
            if alt == "." or alt.startswith("<") or chrom not in GRCH38_ACC:   # skip unplaced contigs
                continue
            info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
            sig = norm_sig(info.get("CLNSIG", ""))
            gene = info.get("GENEINFO", "").split("|")[0].split(":")[0]
            afs = [float(info[k]) for k in ("AF_ESP", "AF_EXAC", "AF_TGP") if info.get(k, "") not in ("", ".")]
            stars = STARS.get(info.get("CLNREVSTAT", ""), 0)
            pos, ref = int(f[1]), f[3]
            mc = most_severe([m.split("|")[-1] for m in info["MC"].split(",")]) if info.get("MC") else ""
            rows.append((chrom, pos, ref, alt, gene or None, sig, stars,
                         max(afs) if afs else None, int(f[2]) if f[2].isdigit() else None,
                         compact_hgvs(chrom, pos, ref, alt, info.get("CLNHGVS")), mc or None))
            if len(rows) >= batch:
                con.executemany(sql, rows)
                n += len(rows)
                rows = []
                sys.stdout.write(f"\r  clinvar: {n:,} rows  {time.time() - t0:.0f}s")
                sys.stdout.flush()
    con.executemany(sql, rows)
    n += len(rows)
    print(f"\r  clinvar: {n:,} rows; indexing ...")
    con.execute("CREATE INDEX idx_clinvar_pos ON clinvar (chrom, pos)")
    con.execute(f"PRAGMA user_version = {date}")
    con.commit()
    counts = dict(con.execute("SELECT sig, COUNT(*) FROM clinvar GROUP BY sig").fetchall())
    con.close()
    os.replace(out, final)
    print(f"  clinvar release {date}: {n:,} variants  {counts}")
    print(f"  saved {final} ({os.path.getsize(final) / 1e6:.0f} MB) in {time.time() - t0:.0f}s")


def build_genes(src, out):
    """UCSC genePred-extended (bin, name, chrom, strand, txStart, txEnd, cdsStart, cdsEnd,
    exonCount, exonStarts, exonEnds, score, name2, ...) -> one row per gene, longest CDS."""
    best = {}
    with gzip.open(src, "rt", encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 13 or "_" in f[2]:      # skip alt / fix / random contigs
                continue
            chrom, strand = norm_chrom(f[2]), f[3]
            tx_s, tx_e, cds_s, cds_e = int(f[4]), int(f[5]), int(f[6]), int(f[7])
            starts = [int(x) + 1 for x in f[9].strip(",").split(",")]
            ends = [int(x) for x in f[10].strip(",").split(",")]
            coding = cds_e > cds_s
            key = (cds_e - cds_s if coding else 0, tx_e - tx_s, chrom != "Y")
            gene = f[12]
            if gene not in best or key > best[gene][0]:
                best[gene] = (key, [gene, chrom, strand, tx_s + 1, tx_e, cds_s + 1 if coding else 0,
                                    cds_e if coding else 0, ",".join(map(str, starts)), ",".join(map(str, ends))])
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(GENE_COLS) + "\n")
        for _, row in sorted(best.values(), key=lambda kv: (kv[1][1], kv[1][3])):
            fh.write("\t".join(map(str, row)) + "\n")
    n_coding = sum(1 for _, r in best.values() if r[5])
    print(f"  genes: {len(best):,} ({n_coding:,} protein-coding)  saved {out}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=os.path.join(ROOT, "data"))
    ap.add_argument("--only", choices=["clinvar", "genes"], default=None)
    args = ap.parse_args()
    t0 = time.time()
    if args.only in (None, "genes"):
        build_genes(os.path.join(args.data, "ncbiRefSeqSelect.txt.gz"), os.path.join(args.data, "genes_hg38.tsv"))
    if args.only in (None, "clinvar"):
        build_clinvar(os.path.join(args.data, "clinvar.vcf.gz"), os.path.join(args.data, "clinvar.sqlite"))
    print(f"done in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()

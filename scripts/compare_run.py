"""Head-to-head comparison, part 2: run LIRICAL and Exomiser on the exported patients.

  py scripts/compare_run.py compare/dev_exam --tools lirical,exomiser

Writes <run>/<tool>/<arm>.tsv  (patient, rank, gene, score; one row per gene, best first).

Setup (see README, "Head-to-head comparison"):
  tools/jdk/...                      Java 21 (Eclipse Temurin)
  tools/lirical/lirical-cli-2.4.2    LIRICAL; data_same/ = its data with Twenty Genes' HPO release
  tools/exomiser/exomiser-cli-15.1.0 Exomiser, phenotype data 2512 in tools/exomiser-data

LIRICAL ranks diseases; a gene's score is its best disease's likelihood ratio, using the same
disease -> gene table Twenty Genes uses (data/genes_to_disease.txt). Exomiser ranks genes itself
(EXOMISER_GENE_PHENO_SCORE, phenotype-only preset: OMIM + hiPHIVE prioritisers).
"""
import argparse
import csv
import glob
import json
import os
import re
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOOLS = os.path.join(ROOT, "tools")
ARMS = ("first_visit", "after_questions", "all_recorded")


def java():
    hits = glob.glob(os.path.join(TOOLS, "jdk", "*", "bin", "java.exe")) + glob.glob(os.path.join(TOOLS, "jdk", "*", "bin", "java"))
    if not hits:
        sys.exit("Java 21 not found under tools/jdk")
    return hits[0]


def read_packet(path):
    p = json.load(open(path, encoding="utf-8"))
    s = p["subject"]
    iso = s.get("timeAtLastEncounter", {}).get("age", {}).get("iso8601duration", "")
    m = re.match(r"P(\d+)Y(\d+)M", iso)
    age = "" if not m else f"{int(m[1]) + int(m[2]) / 12:.4f}"
    pres = [f["type"]["id"] for f in p["phenotypicFeatures"] if not f.get("excluded")]
    exc = [f["type"]["id"] for f in p["phenotypicFeatures"] if f.get("excluded")]
    return p["id"], age, s.get("sex", ""), pres, exc


def disease_genes():
    """disease id -> set of gene symbols, from the same file Twenty Genes' knowledge base uses."""
    out = {}
    with open(os.path.join(ROOT, "data", "genes_to_disease.txt"), encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out.setdefault(r["disease_id"], set()).add(r["gene_symbol"].upper())
    return out


def write_ranks(path, ranked):
    """ranked: {patient: [(gene, score), ...] best first}"""
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["patient", "rank", "gene", "score"])
        for pid, genes in ranked.items():
            for k, (g, s) in enumerate(genes, 1):
                w.writerow([pid, k, g, f"{s:.6g}"])


def run_lirical(run, arm, threads, data="data_same"):
    home = os.path.join(TOOLS, "lirical", "lirical-cli-2.4.2")
    cp = os.pathsep.join([os.path.join(home, "lirical-cli-2.4.2.jar")] + sorted(glob.glob(os.path.join(home, "lib", "*.jar"))))
    out_dir = os.path.join(run, "lirical")
    os.makedirs(out_dir, exist_ok=True)
    jobs = os.path.join(out_dir, f"{arm}.jobs.tsv")
    with open(jobs, "w", encoding="utf-8") as fh:
        for f in sorted(glob.glob(os.path.join(run, arm, "*.json"))):
            pid, age, sex, pres, exc = read_packet(f)
            fh.write("\t".join([pid, age, sex, ",".join(pres), ",".join(exc)]) + "\n")
    raw = os.path.join(out_dir, f"{arm}.diseases.tsv")
    subprocess.run([java(), "-Xmx6g", "-cp", cp, os.path.join(ROOT, "scripts", "lirical", "Batch.java"),
                    os.path.join(home, data), jobs, raw, str(threads)],
                   check=True, stdout=subprocess.DEVNULL)
    d2g = disease_genes()
    ranked = {}
    with open(raw, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            lst = ranked.setdefault(r["patient"], {})
            for g in d2g.get(r["disease"], ()):
                if g not in lst:          # rows come best first, so the first score is the gene's best
                    lst[g] = float(r["log10_lr"])
    write_ranks(os.path.join(out_dir, f"{arm}.tsv"), {p: list(v.items()) for p, v in ranked.items()})


def run_exomiser(run, arm, limit=None, heap="5g"):
    home = os.path.join(TOOLS, "exomiser", "exomiser-cli-15.1.0")
    out_dir = os.path.join(run, "exomiser")
    raw_dir = os.path.join(out_dir, arm + "_raw")
    os.makedirs(raw_dir, exist_ok=True)
    files = sorted(glob.glob(os.path.join(run, arm, "*.json")))[:limit]   # ~1.5 min per patient
    todo = [f for f in files if not os.path.exists(os.path.join(raw_dir, os.path.basename(f)[:-5] + ".genes.tsv"))]
    if todo:   # resumable: finished patients are skipped
        batch = os.path.join(out_dir, f"{arm}.batch.txt")
        with open(batch, "w", encoding="ascii") as fh:
            for f in todo:
                pid = os.path.basename(f)[:-5]
                fh.write(f"--sample {os.path.abspath(f)} --preset phenotype_only --output-format TSV_GENE "
                         f"--output-directory {os.path.abspath(raw_dir)} --output-filename {pid}\n")
        with open(os.path.join(out_dir, f"{arm}.log"), "a", encoding="utf-8") as log:
            subprocess.run([java(), f"-Xmx{heap}", "-jar", "exomiser-cli-15.1.0.jar", "batch", os.path.abspath(batch)],
                           cwd=home, check=True, stdout=log, stderr=subprocess.STDOUT)
    ranked = {}
    for f in sorted(glob.glob(os.path.join(raw_dir, "*.genes.tsv"))):
        pid = os.path.basename(f).split(".")[0]
        best = {}
        with open(f, encoding="utf-8") as fh:
            rows = csv.reader(fh, delimiter="\t")
            head = next(rows)
            gi, si = head.index("GENE_SYMBOL"), head.index("EXOMISER_GENE_PHENO_SCORE")
            for r in rows:
                g, s = r[gi].upper(), float(r[si])
                if s > best.get(g, -1):
                    best[g] = s
        ranked[pid] = sorted(best.items(), key=lambda x: -x[1])
    write_ranks(os.path.join(out_dir, f"{arm}.tsv"), ranked)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("--tools", default="lirical,exomiser")
    ap.add_argument("--arms", default=",".join(ARMS))
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--limit", type=int, default=None, help="Exomiser: only the first N patients (it takes ~1.5 min each)")
    ap.add_argument("--heap", default="5g", help="Exomiser Java heap")
    ap.add_argument("--lirical-data", default="data_same",
                    help="LIRICAL data folder under tools/lirical/lirical-cli-2.4.2 (data_leakfree: see scripts/lirical_ideas.py)")
    args = ap.parse_args()
    for tool in args.tools.split(","):
        for arm in args.arms.split(","):
            t0 = time.time()
            (run_lirical(args.run, arm, args.threads, args.lirical_data) if tool == "lirical"
             else run_exomiser(args.run, arm, args.limit, args.heap))
            print(f"{tool} {arm}: {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()

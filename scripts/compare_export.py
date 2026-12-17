"""Head-to-head comparison, part 1: build identical inputs for Twenty Genes, LIRICAL and Exomiser.

Single-cause patients from Phenopacket Store, one per gene (so genes with many published
patients don't dominate). Every tool gets the SAME symptoms, age and sex at three points:

  first_visit      the 3 symptoms the clinician starts with
  after_questions  those 3 + the answers to Twenty Genes' 15 questions (yes = present, no = excluded,
                   unknown = left out). Running the other tools on this arm separates "Twenty Genes
                   asks good questions" from "Twenty Genes' model ranks better".
  all_recorded     every symptom recorded in the publication, present and excluded

This arm is symptoms-only (no DNA) because that is what the other tools can run without their
~60 GB variant databases. Twenty Genes' own ranks come from its `pheno_only` / `pheno_static`
strategies on the same patients.

  py scripts/compare_export.py --n 200 --split dev --sim exam --out compare/dev_exam

Writes <out>/<arm>/<patient>.json (GA4GH Phenopacket v2) and <out>/manifest.csv.
"""
import argparse
import csv
import json
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "scripts"))

from twentygenes.config import Config  # noqa: E402
from twentygenes.knowledge import Knowledge  # noqa: E402
from twentygenes.runner import run_case  # noqa: E402
from twentygenes.simulate import from_case  # noqa: E402
from run_benchmark import load_all_cases, split_of  # noqa: E402

ARMS = ("first_visit", "after_questions", "all_recorded")


def pos(step):
    return "" if step["true_better"] == "" else f"{step['true_better']}:{step['true_tied']}"


def phenopacket(pid, sim, present, excluded, onto):
    def feat(t, exc):
        f = {"type": {"id": t, "label": onto.name(t)}}
        if exc:
            f["excluded"] = True
        return f

    subject = {"id": pid, "sex": sim.sex if sim.sex in ("FEMALE", "MALE") else "UNKNOWN_SEX"}
    if sim.age_years is not None:
        years = max(0.0, float(sim.age_years))
        y, m = int(years), int(round((years % 1) * 12))
        if m == 12:
            y, m = y + 1, 0
        subject["timeAtLastEncounter"] = {"age": {"iso8601duration": f"P{y}Y{m}M"}}
    return {
        "id": pid,
        "subject": subject,
        "phenotypicFeatures": [feat(t, False) for t in sorted(present)] +
                              [feat(t, True) for t in sorted(excluded - set(present))],
        "metaData": {
            "created": "2026-12-10T00:00:00Z", "createdBy": "Twenty Genes compare_export",
            "phenopacketSchemaVersion": "2.0",
            "resources": [{"id": "hp", "name": "human phenotype ontology", "url": "http://purl.obolibrary.org/obo/hp.owl",
                           "version": "unknown", "namespacePrefix": "HP", "iriPrefix": "http://purl.obolibrary.org/obo/HP_"}],
        },
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kb", default=os.path.join(ROOT, "data", "knowledge.pkl"))
    ap.add_argument("--phenopackets", default=os.path.join(ROOT, "data", "phenopackets"))
    ap.add_argument("--n", type=int, default=200)
    ap.add_argument("--split", choices=["dev", "test", "all"], default="dev")
    ap.add_argument("--sim", choices=["exam", "sparse", "closed"], default="exam")
    ap.add_argument("--n-initial", type=int, default=3)
    ap.add_argument("--max-q", type=int, default=15)
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--out", required=True)
    ap.add_argument("--exclude-genes", default="", help="comma-separated manifest.csv files: skip their genes")
    ap.add_argument("--pid-prefix", default="P", help="patient id prefix (keeps ids unique across sets)")
    args = ap.parse_args()

    t0 = time.time()
    kb = Knowledge.load(args.kb)
    cases = load_all_cases(kb, args.kb, args.phenopackets)
    cases = [c for c in cases if len(c.genes) == 1 and (args.split == "all" or split_of(c) == args.split)]
    by_gene = {}
    for c in cases:
        by_gene.setdefault(c.genes[0][0], []).append(c)
    rng = np.random.default_rng(args.seed)
    for m in filter(None, args.exclude_genes.split(",")):
        with open(m, encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                by_gene.pop(r["gene"], None)
    genes = sorted(by_gene)
    pick = rng.choice(len(genes), size=min(args.n, len(genes)), replace=False)
    chosen = [by_gene[genes[i]][int(rng.integers(len(by_gene[genes[i]])))] for i in pick]
    print(f"{len(cases)} single-cause cases in '{args.split}' over {len(genes)} genes; using {len(chosen)}")

    for arm in ARMS:
        os.makedirs(os.path.join(args.out, arm), exist_ok=True)
    cfg = Config()
    rows = []
    for n, case in enumerate(chosen):
        pid = f"{args.pid_prefix}{n:04d}"
        seed = args.seed * 100003 + n
        sim = from_case(case, kb, np.random.default_rng(seed), args.sim)
        steps = run_case(sim, kb, cfg, "pheno_only", None, np.random.default_rng(seed + 1),
                         args.n_initial, args.max_q)
        initial = [t for t in steps[0]["question"].split("|") if t]
        yes = {s["question"] for s in steps[1:] if s["answer"] == "yes"}
        no = {s["question"] for s in steps[1:] if s["answer"] == "no"}
        unk = sum(s["answer"] == "unknown" for s in steps[1:])
        sim_all = from_case(case, kb, np.random.default_rng(seed), args.sim)
        static = run_case(sim_all, kb, cfg, "pheno_static", None, np.random.default_rng(seed + 1), 0, 0)[0]

        arms = {"first_visit": (set(initial), set()),
                "after_questions": (set(initial) | yes, no),
                "all_recorded": (set(sim_all.present), set(sim_all.excluded))}
        for arm, (pres, exc) in arms.items():
            with open(os.path.join(args.out, arm, pid + ".json"), "w", encoding="utf-8") as fh:
                json.dump(phenopacket(pid, sim, pres, exc, kb.onto), fh, indent=1)
        rows.append(dict(patient=pid, case_id=case.case_id, gene=case.genes[0][0],
                         disease="|".join(case.diseases), age=sim.age_years, sex=sim.sex or "",
                         n_initial=len(initial), n_yes=len(yes), n_no=len(no), n_unknown=unk,
                         n_all_present=len(sim_all.present), n_all_excluded=len(sim_all.excluded),
                         # "genes ranked higher:genes tied", blank = not ranked at all
                         twentygenes_first_visit=pos(steps[0]), twentygenes_after_questions=pos(steps[-1]),
                         twentygenes_all_recorded=pos(static)))
        if (n + 1) % 20 == 0:
            print(f"  {n + 1}/{len(chosen)}  ({time.time() - t0:.0f}s)")

    with open(os.path.join(args.out, "manifest.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    with open(os.path.join(args.out, "settings.json"), "w", encoding="utf-8") as fh:
        json.dump(vars(args), fh, indent=1)
    print(f"wrote {len(rows)} patients x {len(ARMS)} arms to {args.out} in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()

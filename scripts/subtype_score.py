"""Score Experiment 3 runs (subtype pooling and extra indicators) against a baseline run.

  py scripts/subtype_score.py results/tune/sv_base.csv results/tune/sv_*.csv [--strategy twentygenes]

Per run: top-1 at the first visit (step 0) and after the last question, top-3 and top-10 after the
last question, the paired top-1 change vs the baseline with a 95% bootstrap interval, and SUBTYPE
accuracy: on patients whose true gene has more than one disease entry, the share where the true
gene's leading entry is the patient's own disease (needs the true_entry / true_disease columns).
Ties count against the true gene (rank = genes strictly better + tied + 1), like leakfree_score.
"""
import argparse
import csv
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)


def load(path, strategy):
    out = {}
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["strategy"].replace("nextclue", "twentygenes") == strategy or (strategy == "twentygenes" and r["strategy"] == "no_age"):
                out.setdefault(r["case_id"], []).append(r)
    return {k: sorted(v, key=lambda r: int(r["step"])) for k, v in out.items()}


def rank(r):
    if r["true_better"] == "":
        return 99999
    return int(r["true_better"]) + int(r["true_tied"]) + 1


def boot(d, n=2000, seed=0):
    d = np.asarray(d, float)
    rng = np.random.default_rng(seed)
    m = [d[rng.integers(0, len(d), len(d))].mean() for _ in range(n)]
    return 100 * d.mean(), 100 * np.percentile(m, 2.5), 100 * np.percentile(m, 97.5)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("base")
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--strategy", default="twentygenes")
    args = ap.parse_args()
    from twentygenes.knowledge import Knowledge
    kb = Knowledge.load(os.path.join(ROOT, "data", "knowledge.pkl"))
    n_entries = {g: len(ds) for g, ds in kb.gene_diseases.items()}
    base = load(args.base, args.strategy)
    print("| Run | n | Top-1 start | Top-1 end | Top-3 end | Top-10 end | Top-1 end vs base [95% CI] | "
          "Top-1 start vs base | Subtype right (multi-entry genes) |")
    print("|---|---|---|---|---|---|---|---|---|")
    for path in [args.base] + args.runs:
        run = load(path, args.strategy)
        ids = sorted(set(run) & set(base))
        if not ids:
            continue
        s0 = np.array([rank(run[i][0]) == 1 for i in ids])
        e1 = np.array([rank(run[i][-1]) == 1 for i in ids])
        e3 = np.array([rank(run[i][-1]) <= 3 for i in ids])
        e10 = np.array([rank(run[i][-1]) <= 10 for i in ids])
        b0 = np.array([rank(base[i][0]) == 1 for i in ids])
        b1 = np.array([rank(base[i][-1]) == 1 for i in ids])
        d, lo, hi = boot(e1.astype(float) - b1)
        ds = 100 * (s0.mean() - b0.mean())
        sub = [run[i][-1].get("true_entry", "") in run[i][-1].get("true_disease", "").split("|")
               for i in ids if n_entries.get(run[i][-1]["true_genes"].split("|")[0], 0) > 1
               and run[i][-1].get("true_entry")]
        sub_s = f"{100 * np.mean(sub):.1f}% (n={len(sub)})" if sub else "-"
        name = os.path.basename(path).replace(".csv", "")
        print(f"| {name} | {len(ids)} | {100 * s0.mean():.1f} | {100 * e1.mean():.1f} | {100 * e3.mean():.1f} | "
              f"{100 * e10.mean():.1f} | {d:+.1f} [{lo:+.1f}, {hi:+.1f}] | {ds:+.1f} | {sub_s} |")


if __name__ == "__main__":
    main()

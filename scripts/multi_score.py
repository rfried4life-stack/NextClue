"""Paired comparison of two multi-cause benchmark runs (scripts/run_benchmark.py output).

  py scripts/multi_score.py results/final/x9_multi_old.csv results/final/x9_multi_new.csv

Per patient, the last step: exact gene set named (set_correct), all true genes in the top 5
(worst_true_rank <= 5), and for single-cause patients a false second cause (more than one gene
named). Δ = second file minus first, paired 95% bootstrap.
"""
import csv
import sys

import numpy as np


def last_steps(path, strategy="twentygenes"):
    out = {}
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["strategy"].replace("nextclue", "twentygenes") == strategy:
                out[r["patient"]] = r          # rows come in step order: keep the last
    return out


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    a, b = last_steps(sys.argv[1]), last_steps(sys.argv[2])
    ids = sorted(set(a) & set(b))
    rng = np.random.default_rng(0)

    def ci(x):
        idx = rng.integers(len(x), size=(4000, len(x)))
        return np.percentile(x[idx].mean(1), [2.5, 97.5])
    measures = {
        "exact set": lambda r: float(r["set_correct"] == "1"),
        "all true in top 5": lambda r: float(r["worst_true_rank"] not in ("", None) and int(float(r["worst_true_rank"])) <= 5),
        "false second cause": lambda r: float(len([g for g in r["set_genes"].split("|") if g]) > 1),
    }
    groups = {"1 cause": ["single"], "2 causes": ["dual"], "3 causes": ["triple"], "2+3 causes": ["dual", "triple"],
              "hidden gene": ["new"]}
    print(f"{len(ids)} patients matched; {sys.argv[1]} -> {sys.argv[2]}")
    eff = lambda d: np.mean([float(d[i]["total_cost"] or 0) for i in ids]) if "total_cost" in d[ids[0]] else float("nan")  # noqa: E731
    print(f"mean question effort (all patients): {eff(a):.1f} -> {eff(b):.1f}")
    for g, kinds in groups.items():
        sel = [i for i in ids if a[i]["kind"] in kinds]
        if not sel:
            continue
        for m, f in measures.items():
            if m == "false second cause" and g != "1 cause":
                continue
            x = np.array([f(a[i]) for i in sel]); y = np.array([f(b[i]) for i in sel])
            lo, hi = ci(y - x)
            print(f"{g:12s} n={len(sel):3d}  {m:18s} {100 * x.mean():5.1f} -> {100 * y.mean():5.1f}  "
                  f"Δ {100 * (y - x).mean():+5.1f} [{100 * lo:+.1f}, {100 * hi:+.1f}]")


if __name__ == "__main__":
    main()

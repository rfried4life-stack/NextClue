"""Top-1 / top-3 / top-10, median rank of the true gene, and precision when confident, per question budget.

  py scripts/question_metrics.py results/tune/q_a.csv results/tune/q_b.csv --steps 0,5,10,15

"Confident" = Twenty Genes' confidence (set_prob) >= --conf; precision = share of those whose leading gene
set is exactly right. Ties count against the true gene, like leakfree_score.
"""
import argparse
import csv
import os
import statistics


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--steps", default="0,5,10,15")
    ap.add_argument("--strategy", default="twentygenes")
    ap.add_argument("--conf", type=float, default=0.5)
    args = ap.parse_args()
    steps = [int(s) for s in args.steps.split(",")]
    print(f"| Run | Q | Top-1 | Top-3 | Top-10 | Median rank | Confident (>= {args.conf}) | Precision | "
          "Similarity top-1 | Confident + both agree | Precision | n |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for path in args.runs:
        by = {}
        with open(path, encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                if r["strategy"].replace("nextclue", "twentygenes") == args.strategy and int(r["step"]) in steps:
                    by.setdefault(int(r["step"]), []).append(r)
        for k in steps:
            rows = by.get(k, [])
            if not rows:
                continue
            # rank with ties counted against the truth: genes strictly better + tied + 1
            rk = []
            for r in rows:
                if r["true_better"] != "":
                    rk.append(int(r["true_better"]) + int(r["true_tied"]) + 1)
                else:
                    rk.append(int(r["best_true_rank"]))
            n = len(rows)
            conf = [r for r in rows if float(r["set_prob"]) >= args.conf]
            prec = sum(int(r["set_correct"]) for r in conf) / len(conf) if conf else float("nan")
            name = os.path.splitext(os.path.basename(path))[0]
            # agreement check: confident AND the similarity ranking alone puts the same gene first
            has_sim = bool(rows[0].get("sim_top"))
            agree = [r for r in conf if has_sim and r["sim_top"] == r["top_gene"]]
            prec_a = sum(int(r["set_correct"]) for r in agree) / len(agree) if agree else float("nan")
            sim1 = (sum(r["sim_top"] in r["true_genes"].split("|") for r in rows) / n) if has_sim else float("nan")
            print(f"| {name} | {k} | {sum(x <= 1 for x in rk) / n:.1%} | {sum(x <= 3 for x in rk) / n:.1%} | "
                  f"{sum(x <= 10 for x in rk) / n:.1%} | {statistics.median(rk):g} | {len(conf) / n:.1%} | "
                  f"{prec:.1%} | {sim1:.1%} | {len(agree) / n:.1%} | {prec_a:.1%} | {n} |")


if __name__ == "__main__":
    main()

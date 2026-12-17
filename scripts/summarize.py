"""Step 4: turn a benchmark CSV into a results table and a chart.

  py scripts/summarize.py results/dev.csv
"""
import argparse
import csv
import os
import sys
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from twentygenes.metrics import bootstrap_ci, expected_calibration_error  # noqa: E402


def load(path):
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    for r in rows:
        for k in ("step", "worst_true_rank", "best_true_rank", "map_size", "map_correct", "n_true", "patient"):
            r[k] = int(r[k])
        for k in ("top_prob", "p_unsolved", "map_prob"):
            r[k] = float(r[k])
        r["p_new"] = float(r.get("p_new") or 0)
        # gene-set confidence (newer runs); older runs fall back to the single top hypothesis
        r["set_prob"] = float(r.get("set_prob") or r["map_prob"])
        r["set_correct"] = int(r.get("set_correct") or r["map_correct"])
        r["set_size"] = len([g for g in (r.get("set_genes") or r.get("map_genes") or "").split("|") if g])
        r["top_is_new"] = int(r.get("top_is_new") or 0)
    return rows


def fmt(ci):
    m, lo, hi = ci
    return f"{m:6.1%} [{lo:.0%}-{hi:.0%}]"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("--stop", type=float, default=0.9)
    args = ap.parse_args()
    rows = load(args.csv)
    max_step = max(r["step"] for r in rows)
    by = defaultdict(list)
    for r in rows:
        by[(r["strategy"].replace("nextclue", "twentygenes"), r["kind"], r["step"])].append(r)
    strategies = sorted({r["strategy"].replace("nextclue", "twentygenes") for r in rows}, key=lambda s: (s != "twentygenes", s))

    print(f"\n=== SINGLE-CAUSE patients (after {max_step} questions; 95% bootstrap CI) ===")
    print(f"{'strategy':<11} {'top-1':>22} {'top-5':>22} {'false 2nd cause':>16} {'false NEW':>10} "
          f"{'ECE':>6} {'Qs to confident':>16}")
    for s in strategies:
        fin = by[(s, "single", max_step)]
        if not fin:
            continue
        top1 = [r["worst_true_rank"] == 1 for r in fin]
        top5 = [r["worst_true_rank"] <= 5 for r in fin]
        false_dual = sum(r["map_size"] >= 2 for r in fin) / len(fin)
        false_new = sum(r["top_is_new"] for r in fin) / len(fin)
        ece = expected_calibration_error([r["top_prob"] for r in fin], top1)
        # questions until the correct gene is on top with >= stop confidence
        first_hit = {}
        for k in range(max_step + 1):
            for r in by[(s, "single", k)]:
                if r["worst_true_rank"] == 1 and r["top_prob"] >= args.stop:
                    first_hit.setdefault(r["patient"], k)
        qs = [first_hit.get(p) for p in {r["patient"] for r in fin}]
        reached = [q for q in qs if q is not None]
        q_txt = f"{sum(reached) / len(reached):.1f} ({len(reached)}/{len(qs)})" if reached else "never"
        print(f"{s:<11} {fmt(bootstrap_ci(top1)):>22} {fmt(bootstrap_ci(top5)):>22} "
              f"{false_dual:>15.1%} {false_new:>9.1%} {ece:>6.3f} {q_txt:>16}")

    for kind, title in (("dual", "TWO-CAUSE"), ("triple", "THREE-CAUSE")):
        if not any(r["kind"] == kind for r in rows):
            continue
        print(f"\n=== {title} patients (after {max_step} questions) ===")
        print("  all in top-5 : every causal gene ranked in the top 5")
        print("  exact #1     : the exact set of causal genes is the most likely gene set")
        print("  right count  : the top explanation has the right NUMBER of causes")
        print("  right when sure: of the patients where the top explanation reached >= 90%, how many were exactly right")
        print(f"{'strategy':<11} {'all in top-5':>22} {'exact #1':>22} {'right count':>22} {'right when sure':>18} {'ECE':>6}")
        for s in strategies:
            fin = by[(s, kind, max_step)]
            if not fin:
                continue
            all5 = [r["worst_true_rank"] <= 5 for r in fin]
            exact = [r["set_correct"] == 1 for r in fin]
            count = [r["set_size"] == r["n_true"] for r in fin]
            sure = [r["set_correct"] == 1 for r in fin if r["set_prob"] >= args.stop]
            sure_txt = f"{sum(sure) / len(sure):.0%} of {len(sure)}" if sure else "none sure"
            ece = expected_calibration_error([r["set_prob"] for r in fin], exact)
            print(f"{s:<11} {fmt(bootstrap_ci(all5)):>22} {fmt(bootstrap_ci(exact)):>22} "
                  f"{fmt(bootstrap_ci(count)):>22} {sure_txt:>18} {ece:>6.3f}")

    if any(r["kind"] == "new" for r in rows):
        print(f"\n=== NEW-DISEASE test: the true gene's disease was hidden (after {max_step} questions) ===")
        print("  gene top-5    : hidden gene still ranked in the top 5 (as a possible new disease)")
        print("  flagged       : top answer is 'new disease' OR P(new or unsolved) >= 50%")
        print("  confident-wrong: a WRONG gene at >= 90% confidence (the dangerous outcome)")
        print(f"{'strategy':<11} {'gene top-1':>22} {'gene top-5':>22} {'flagged':>22} {'confident-wrong':>16}")
        for s in strategies:
            fin = by[(s, "new", max_step)]
            if not fin:
                continue
            g1 = [r["worst_true_rank"] == 1 for r in fin]
            g5 = [r["worst_true_rank"] <= 5 for r in fin]
            flag = [r["top_is_new"] == 1 or (r["p_new"] + r["p_unsolved"]) >= 0.5 for r in fin]
            cw = sum(r["worst_true_rank"] != 1 and r["top_prob"] >= 0.9 for r in fin) / len(fin)
            print(f"{s:<11} {fmt(bootstrap_ci(g1)):>22} {fmt(bootstrap_ci(g5)):>22} "
                  f"{fmt(bootstrap_ci(flag)):>22} {cw:>15.1%}")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("\n(matplotlib not installed: skipping chart)")
        return
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for s in strategies:
        ys = []
        for k in range(max_step + 1):
            grp = by[(s, "single", k)]
            ys.append(100 * sum(r["worst_true_rank"] == 1 for r in grp) / max(len(grp), 1))
        ax.plot(range(max_step + 1), ys, marker="o", lw=2.5 if s == "twentygenes" else 1.2, label=s)
    ax.set_xlabel("Questions asked")
    ax.set_ylabel("Correct gene ranked #1 (%)")
    ax.set_title("Single-cause patients")
    ax.set_ylim(0, 100)
    ax.grid(alpha=0.3)
    ax.legend()
    out = os.path.splitext(args.csv)[0] + "_recall.png"
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    print(f"\nchart: {out}")


if __name__ == "__main__":
    main()

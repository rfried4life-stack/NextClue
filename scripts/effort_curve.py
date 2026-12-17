"""Accuracy vs questions asked vs effort, from leak-free question runs.

    py scripts/effort_curve.py results/final/q_base.csv results/final/q_hx_q60.csv [--steps 0,5,10,15,20,30,40,60]

For each run and each question budget k: top-1 / top-10 if the patient had stopped after k questions,
the mean effort spent (recomputed with the current cost rules) and the mean questions actually asked
(a run stops early once confident). Also reports "stop when confident" at the run's own stopping point.
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from leakfree_score import hit, load  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from twentygenes.costs import cost  # noqa: E402
from twentygenes.ontology import Ontology  # noqa: E402


def curve(path, steps, onto, strategy="twentygenes"):
    data = load(path)
    out = []
    for (arm, strat), pats in sorted(data.items()):
        if strat.replace("nextclue", "twentygenes") != strategy:
            continue
        for k in steps:
            t1, t10, eff, nq = [], [], [], []
            for p, s in pats.items():
                last = max(x for x in s if x <= k)
                t1.append(hit(s[last], 1))
                t10.append(hit(s[last], 10))
                qs = [s[x]["question"] for x in range(1, last + 1)
                      if x in s and s[x]["question"] and s[x]["answer"] != "initial"]
                eff.append(sum(cost(q, onto) for q in qs))
                nq.append(len(qs))
            out.append((arm, k, np.mean(t1), np.mean(t10), np.mean(eff), np.mean(nq), len(pats)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--steps", default="0,5,10,15,20,25,30,40,50,60")
    ap.add_argument("--strategy", default="twentygenes")
    a = ap.parse_args()
    steps = [int(x) for x in a.steps.split(",")]
    onto = Ontology.from_obo(os.path.join(ROOT, "data", "hp.obo"))
    print("| Run | Budget | Top-1 | Top-10 | Effort | Questions asked | n |")
    print("|---|---|---|---|---|---|---|")
    for path in a.runs:
        name = os.path.splitext(os.path.basename(path))[0]
        for arm, k, t1, t10, eff, nq, n in curve(path, steps, onto, a.strategy):
            print(f"| {name} | {k} | {t1:.1%} | {t10:.1%} | {eff:.0f} | {nq:.1f} | {n} |")


if __name__ == "__main__":
    main()

"""Compare two leak-free question runs on the same patients (e.g. default vs LIRICAL-like settings).

  py scripts/leakfree_compare.py results/leakfree_questions.csv results/lirical_like_questions.csv

For each strategy: top-1 / top-10 at the start (step 0) and at the last step, for both files,
and the paired difference (B - A) in top-1 with a 95% bootstrap interval. Patients present in
both files only.
"""
import os
import sys

import numpy as np

from leakfree_score import boot_diff, hit, load

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from twentygenes.costs import cost as qcost  # noqa: E402
from twentygenes.ontology import Ontology  # noqa: E402

ONTO = Ontology.from_obo(os.path.join(ROOT, "data", "hp.obo"))


def main():
    a, b = load(sys.argv[1]), load(sys.argv[2])
    rng = np.random.default_rng(0)
    print(f"A = {sys.argv[1]}\nB = {sys.argv[2]}\n")
    print("| Strategy | When | A top-1 | B top-1 | A top-10 | B top-10 | B - A top-1 | Question cost A / B |")
    print("|---|---|---|---|---|---|---|---|")
    for key in sorted(set(a) & set(b)):
        pats = sorted(set(a[key]) & set(b[key]), key=int)
        for when in ("start", "end"):
            def pick(d, p):
                steps = d[key][p]
                return steps[0] if when == "start" else steps[max(steps)]
            if when == "end" and all(max(a[key][p]) == 0 for p in pats):
                continue
            h = {nm: {k: [hit(pick(d, p), k) for p in pats] for k in (1, 10)} for nm, d in (("A", a), ("B", b))}
            diff, lo, hi = boot_diff(h["B"][1], h["A"][1], rng)
            star = " *" if lo > 0 or hi < 0 else ""
            def spent(d, p):   # recomputed from the questions asked, so runs with older cost rules compare
                steps = d[key][p]
                last = 0 if when == "start" else max(steps)
                return sum(qcost(steps[s]["question"], ONTO) for s in range(1, last + 1)
                           if s in steps and steps[s]["question"] and steps[s]["answer"] != "initial")
            cost = {nm: np.mean([spent(d, p) for p in pats]) for nm, d in (("A", a), ("B", b))}
            print(f"| {key[1]} ({key[0]}) | {when} | {np.mean(h['A'][1]):.1%} | {np.mean(h['B'][1]):.1%} | "
                  f"{np.mean(h['A'][10]):.1%} | {np.mean(h['B'][10]):.1%} | {diff:+.1%} [{lo:+.1%}, {hi:+.1%}]{star} | "
                  f"{cost['A']:.0f} / {cost['B']:.0f} |")
    print(f"\nn = {len(pats)} patients. * the interval excludes zero.")


if __name__ == "__main__":
    main()

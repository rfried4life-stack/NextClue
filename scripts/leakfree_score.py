"""Score the leak-free experiments exactly as pre-registered (PREREGISTRATION.md).

  py scripts/leakfree_score.py results/leakfree_questions.csv [results/data_amount.csv]
"""
import csv
import sys
from collections import defaultdict

import numpy as np


def hit(row, k=1):
    """Chance the true gene is in the top k, ties broken at random."""
    if row["true_better"] == "":
        return 0.0
    b, t = int(row["true_better"]), int(row["true_tied"])
    return min(1.0, max(0.0, (k - b) / (t + 1)))


def load(path):
    data = defaultdict(dict)   # (arm, strategy) -> {patient: {step: row}}
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            data[r["arm"], r["strategy"].replace("nextclue", "twentygenes")].setdefault(r["patient"], {})[int(r["step"])] = r
    return data


def boot_diff(a, b, rng, n=4000):
    d = np.asarray(a) - np.asarray(b)
    idx = rng.integers(len(d), size=(n, len(d)))
    lo, hi = np.percentile(d[idx].mean(1), [2.5, 97.5])
    return d.mean(), lo, hi


def boot_ci(a, rng, n=4000):
    a = np.asarray(a)
    idx = rng.integers(len(a), size=(n, len(a)))
    return np.percentile(a[idx].mean(1), [2.5, 97.5])


def fmt(m, lo, hi):
    return f"{m:+.1%} [{lo:+.1%}, {hi:+.1%}]"


def questions(path, rng):
    D = load(path)
    out = ["# Experiment 1: do Twenty Genes' questions help without the leaks?", ""]
    for mode, ig, rnd, static in (("Symptoms only (PRIMARY)", "pheno_only", "pheno_random", "pheno_static"),
                                   ("With DNA candidates (secondary)", "twentygenes", "random", "static")):
        A, R, S = D["hpo", ig], D["hpo", rnd], D["hpo", static]
        pats = sorted(set(A) & set(R) & set(S), key=int)
        last = max(A[pats[0]])
        start = [hit(A[p][0]) for p in pats]
        end = [hit(A[p][last]) for p in pats]
        rand = [hit(R[p][last]) for p in pats]
        allrec = [hit(S[p][0]) for p in pats]
        out += [f"## {mode}  (n = {len(pats)} patients)", "",
                "| Point | Top-1 | 95% CI | Top-5 |", "|---|---|---|---|"]
        for name, xs, k5 in (("Start: 3 symptoms", start, [hit(A[p][0], 5) for p in pats]),
                             (f"After {last} Twenty Genes questions", end, [hit(A[p][last], 5) for p in pats]),
                             (f"After {last} random questions", rand, [hit(R[p][last], 5) for p in pats]),
                             ("Every recorded symptom at once", allrec, [hit(S[p][0], 5) for p in pats])):
            lo, hi = boot_ci(xs, rng)
            out.append(f"| {name} | {np.mean(xs):.1%} | {lo:.1%}–{hi:.1%} | {np.mean(k5):.1%} |")
        a = boot_diff(end, start, rng)
        b = boot_diff(end, rand, rng)
        unk = np.mean([sum(A[p][s]["answer"] == "unknown" for s in A[p] if s > 0) for p in pats])
        lost = np.mean([A[p][0]["true_annotations_left"] == "0" for p in pats])
        out += ["", f"- (a) Twenty Genes questions vs start: {fmt(*a)}",
                f"- (b) Twenty Genes questions vs random questions: {fmt(*b)}",
                f"- average answers 'unknown' per patient: {unk:.1f} of {last}",
                f"- patients whose disease had no annotations left after removing their paper: {lost:.1%}"]
        if mode.endswith("(PRIMARY)"):
            ok_a = a[0] >= 0.10 and a[1] > 0
            ok_b = b[1] > 0
            verdict = "PASS" if ok_a and ok_b else "FAIL"
            out += ["", f"**Pre-registered verdict: {verdict}**  (a: {'met' if ok_a else 'not met'}; "
                        f"b: {'met' if ok_b else 'not met'})"]
        out.append("")
    return out


def data_amount(path, rng):
    D = load(path)
    arms = [a for a in ("learn0", "learn25", "learn50", "learn100", "hpo") if (a, "pheno_only") in D]
    pats = sorted(set.intersection(*[set(D[a, "pheno_only"]) for a in arms]), key=int)
    last = max(D[arms[0], "pheno_only"][pats[0]])
    out = ["# Experiment 2: does more patient data help?", "",
           f"Symptoms only, n = {len(pats)} patients, after {last} Twenty Genes questions.", "",
           "| Disease profiles from | Start top-1 | After questions top-1 | 95% CI | All recorded top-1 |",
           "|---|---|---|---|---|"]
    names = {"learn0": "0% of learning papers", "learn25": "25%", "learn50": "50%", "learn100": "100%",
             "hpo": "Plain HPO (only own paper removed)"}
    vals = {}
    for a in arms:
        Q, S = D[a, "pheno_only"], D[a, "pheno_static"]
        st = [hit(Q[p][0]) for p in pats]
        en = [hit(Q[p][last]) for p in pats]
        al = [hit(S[p][0]) for p in pats]
        vals[a] = en
        lo, hi = boot_ci(en, rng)
        out.append(f"| {names[a]} | {np.mean(st):.1%} | {np.mean(en):.1%} | {lo:.1%}–{hi:.1%} | {np.mean(al):.1%} |")
    if "learn100" in vals and "learn50" in vals:
        d = boot_diff(vals["learn100"], vals["learn50"], rng)
        verdict = "still rising: more patient data is worthwhile" if d[1] > 0 else \
            "flattened: more of this data is not the bottleneck"
        out += ["", f"- 100% vs 50%: {fmt(*d)}", f"- 50% vs 0%: {fmt(*boot_diff(vals['learn50'], vals['learn0'], rng))}",
                "", f"**Pre-registered verdict: {verdict}**"]
    return out + [""]


def main():
    rng = np.random.default_rng(0)
    lines = []
    for path in sys.argv[1:]:
        with open(path, encoding="utf-8") as fh:
            arms = {r["arm"] for r in csv.DictReader(fh)}
        lines += data_amount(path, rng) if "learn0" in arms else questions(path, rng)
    print("\n".join(lines))


if __name__ == "__main__":
    main()

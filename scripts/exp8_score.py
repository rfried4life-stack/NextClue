"""Experiment 8 scoring (see PREREGISTRATION.md).

  robust     Part A: top-1 clean and with one stray finding, candidate vs base, from anomaly_probe JSONs
  questions  Part B: top-1 after questions answered from the patient's own record vs the first visit

  py scripts/exp8_score.py robust --run compare/dna_leakfree --base probe8_base.json --cand probe8_tau05.json ...
  py scripts/exp8_score.py questions --run compare/dna_leakfree,compare/dna_leakfree2 --name tg_record
"""
import argparse
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))

from dna_h2h import boot_ci, read_packet, read_ranks, rank_of  # noqa: E402

ARMS = ("first_visit", "all_recorded")


def probe_hits(path):
    """{(patient, arm): (clean top-1, +1 stray top-1)} from an anomaly_probe JSON."""
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    rows = d["rows"] if isinstance(d, dict) else d
    return {(r["patient"], r["arm"]): (float(r.get("rank") == 1), float(r.get("rank_plus1") == 1)) for r in rows}


def robust(args):
    rng = np.random.default_rng(0)
    runs = args.run.split(",")
    base = {}
    for i, run in enumerate(runs):
        base.update({(f"{i}:{p}", a): v for (p, a), v in probe_hits(os.path.join(run, args.base)).items()})
    pats = sorted({p for p, _ in base})
    print(f"{len(pats)} patients; top-1 %, Δ vs base [95% paired bootstrap]")
    print("| Candidate | FV clean | AR clean | FV +1 stray | AR +1 stray | robustness Δ | FV clean Δ | AR clean Δ |")
    print("|---|---|---|---|---|---|---|---|")
    for cand in [args.base] + args.cand.split(","):
        c = {}
        for i, run in enumerate(runs):
            c.update({(f"{i}:{p}", a): v for (p, a), v in probe_hits(os.path.join(run, cand)).items()})
        col = lambda h, a, k: np.array([h[(p, a)][k] for p in pats])  # noqa: E731
        rob = (col(c, "first_visit", 1) + col(c, "all_recorded", 1)) / 2 - \
              (col(base, "first_visit", 1) + col(base, "all_recorded", 1)) / 2
        def fmt(x):
            lo, hi = boot_ci(x, rng)
            return f"{100 * x.mean():+.1f} [{100 * lo:+.1f}, {100 * hi:+.1f}]"
        dfv = col(c, "first_visit", 0) - col(base, "first_visit", 0)
        dar = col(c, "all_recorded", 0) - col(base, "all_recorded", 0)
        print(f"| {cand} | {100 * col(c, 'first_visit', 0).mean():.1f} | {100 * col(c, 'all_recorded', 0).mean():.1f} "
              f"| {100 * col(c, 'first_visit', 1).mean():.1f} | {100 * col(c, 'all_recorded', 1).mean():.1f} "
              f"| {fmt(rob)} | {fmt(dfv)} | {fmt(dar)} |")


def questions(args):
    rng = np.random.default_rng(0)
    runs = args.run.split(",")
    truth, L, mix = {}, {}, []
    import csv
    for i, run in enumerate(runs):
        with open(os.path.join(run, "manifest.csv"), encoding="utf-8") as fh:
            for m in csv.DictReader(fh):
                truth[f"{i}:{m['patient']}"] = m["gene"].upper()
        srcs = {("tg", "first"): (args.base_name, "first_visit"), ("tg", "q"): (args.name, "after_questions"),
                ("lir", "first"): ("lirical", "first_visit"),
                ("lir", "q"): ("lirical", "after_questions_" + args.name)}
        for key, (tool, arm) in srcs.items():
            p = os.path.join(run, tool, arm + ".tsv")
            if os.path.exists(p):
                L.setdefault(key, {}).update({f"{i}:{k}": v for k, v in read_ranks(p).items()})
        aq = os.path.join(run, "after_questions_" + args.name)
        for f in os.listdir(aq):
            _, _, _, fp, _ = read_packet(os.path.join(run, "first_visit", f))
            _, _, _, pr, ex = read_packet(os.path.join(aq, f))
            mix.append((len(set(pr) - set(fp)), len(set(ex) - set(pr))))
    pats = sorted(truth)
    mix = np.array(mix)
    print(f"{len(pats)} patients. Answers per patient: yes {mix[:, 0].mean():.2f}, no {mix[:, 1].mean():.2f}, "
          f"unknown {args.max_q - mix.sum(1).mean():.2f}; patients with no answer {int((mix.sum(1) == 0).sum())}")

    def hit(key, k):
        return np.array([1.0 if (r := rank_of(L[key].get(p, {}), truth[p])) is not None and r <= k else 0.0
                         for p in pats])
    for k in (1, 3, 10):
        line = []
        for a, b, lab in ((("tg", "q"), ("tg", "first"), "TG after record questions vs TG first visit"),
                          (("lir", "q"), ("lir", "first"), "LIRICAL same answers vs LIRICAL first visit"),
                          (("tg", "q"), ("lir", "q"), "TG vs LIRICAL, both after the same answers")):
            if a in L and b in L:
                x, y = hit(a, k), hit(b, k)
                lo, hi = boot_ci(x - y, rng)
                line.append(f"  {lab}: {100 * x.mean():.1f} vs {100 * y.mean():.1f}, "
                            f"Δ {100 * (x - y).mean():+.1f} [{100 * lo:+.1f}, {100 * hi:+.1f}]")
        print(f"top-{k}:\n" + "\n".join(line))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["robust", "questions"])
    ap.add_argument("--run", default="compare/dna_leakfree")
    ap.add_argument("--base", default="probe8_base.json")
    ap.add_argument("--cand", default="")
    ap.add_argument("--name", default="tg_record")
    ap.add_argument("--base-name", default="twentygenes", help="questions: Twenty Genes run for the first visit")
    ap.add_argument("--max-q", type=int, default=15)
    args = ap.parse_args()
    sys.stdout.reconfigure(encoding="utf-8")
    {"robust": robust, "questions": questions}[args.cmd](args)


if __name__ == "__main__":
    main()

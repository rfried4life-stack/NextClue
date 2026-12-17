"""Learn from LIRICAL: try its ideas inside Twenty Genes, and an ensemble of the two tools.

Uses the head-to-head patients (compare/dev_exam: 200 dev patients, symptoms only, three arms),
so every result is on the DEV split. The knowledge base still holds each patient's own paper
(the "leaky" setting LIRICAL was run in); the leak-free check is a separate run
(scripts/leakfree_benchmark.py with the chosen settings).

  py scripts/lirical_ideas.py score  --run compare/dev_exam --variant base
  py scripts/lirical_ideas.py score  --run compare/dev_exam --variant ratio
  py scripts/lirical_ideas.py report --run compare/dev_exam

`score` writes <run>/twentygenes_<variant>/<arm>.tsv (patient, rank, gene, score = log P(gene)).
`report` prints top-1/3/10 for every variant and LIRICAL, and the Twenty Genes + LIRICAL ensemble
with its weight chosen by 5-fold cross-validation over patients (fit on 4/5, scored on the
held-out 1/5), so the ensemble number is not tuned on the patients it is scored on.
"""
import argparse
import csv
import glob
import json
import os
import re
import sys
import time
from dataclasses import replace

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "scripts"))

from compare_score import boot, hit_k, tie_pos  # noqa: E402

ARMS = ("first_visit", "after_questions", "all_recorded")

# Variants: config changes borrowed from LIRICAL (see README, "Learning from LIRICAL")
VARIANTS = {
    "base": {},
    "ratio": dict(backoff_mode="ratio", ratio_min_depth=1),
    "ratio_d2": dict(backoff_mode="ratio", ratio_min_depth=2),
    "ratio_d3": dict(backoff_mode="ratio", ratio_min_depth=3),
    "fn05": dict(answer_false_negative=0.05),
    "ratio_fn05": dict(backoff_mode="ratio", ratio_min_depth=1, answer_false_negative=0.05),
    "ratio_fn01": dict(backoff_mode="ratio", ratio_min_depth=1, answer_false_negative=0.01),
}


def _score_file(run, variant, arm):
    """Score file for a variant; runs made before the rename use the folder prefix nextclue_."""
    for prefix in ("twentygenes_", "nextclue_"):
        p = os.path.join(run, prefix + variant, arm + ".tsv")
        if os.path.exists(p):
            return p
    return None


def read_packet(path):
    p = json.load(open(path, encoding="utf-8"))
    s = p["subject"]
    iso = s.get("timeAtLastEncounter", {}).get("age", {}).get("iso8601duration", "")
    m = re.match(r"P(\d+)Y(\d+)M", iso)
    age = None if not m else int(m[1]) + int(m[2]) / 12
    pres = [f["type"]["id"] for f in p["phenotypicFeatures"] if not f.get("excluded")]
    exc = [f["type"]["id"] for f in p["phenotypicFeatures"] if f.get("excluded")]
    sex = s.get("sex") if s.get("sex") in ("MALE", "FEMALE") else None
    return p["id"], age, sex, pres, exc


def score(args):
    from twentygenes.config import Config
    from twentygenes.knowledge import Knowledge
    from twentygenes.model import Belief
    kb = Knowledge.load(os.path.join(ROOT, "data", "knowledge.pkl"))
    over = dict(VARIANTS.get(args.variant, {}))
    for kv in args.set:   # extra settings, e.g. --set answer_false_positive=0.005
        k, v = kv.split("=")
        cur = getattr(Config(), k)
        over[k] = (v.lower() in ("1", "true", "yes")) if isinstance(cur, bool) else type(cur)(v)
    cfg = replace(Config(), **over)
    if args.leakfree:   # the same papers removed as in LIRICAL's data_leakfree
        from twentygenes.leakfree import RawAnnotations
        raw = RawAnnotations(kb, os.path.join(ROOT, "data", "phenotype.hpoa"))
        kb = kb.with_annotations(*raw.without_papers(run_papers(args.run)))
    out = os.path.join(args.run, f"twentygenes_{args.variant}")
    os.makedirs(out, exist_ok=True)
    for arm in args.arms.split(","):
        t0 = time.time()
        path = os.path.join(out, arm + ".tsv")
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["patient", "rank", "gene", "score"])
            for f in sorted(glob.glob(os.path.join(args.run, arm, "*.json"))):
                pid, age, sex, pres, exc = read_packet(f)
                b = Belief(kb, cfg, None, age, sex, allow_pairs=False, allow_new=False)
                for t in pres:
                    b.set_answer(t, "yes")
                for t in exc:
                    if t not in pres:
                        b.set_answer(t, "no")
                b.update()
                ranked = b.ranked_genes()[:args.keep]
                for k, (g, p) in enumerate(ranked, 1):
                    w.writerow([pid, k, g, f"{np.log(max(p, 1e-300)):.9f}"])
        print(f"{args.variant} {arm}: {time.time() - t0:.0f}s", flush=True)


def run_papers(run):
    """Source papers of every patient in the run ('PMID:123'), from the manifest's case ids."""
    with open(os.path.join(run, "manifest.csv"), encoding="utf-8") as fh:
        ids = [r["case_id"] for r in csv.DictReader(fh)]
    return {f"PMID:{m[1]}" for m in (re.match(r"PMID_(\d+)", c) for c in ids) if m}


def setup_leakfree(args):
    """Leak-free copy of the head-to-head for BOTH tools: every annotation citing any of these
    patients' papers is removed (all 200 papers at once, so one LIRICAL data load serves every
    patient; each patient also loses 199 other papers' annotations, which only makes it harder).
    Only the arms built from the patient's record (first_visit, all_recorded) are copied: the
    after_questions answers were simulated from the leaky profiles."""
    import shutil
    src, dst = args.run, args.out
    papers = run_papers(src)
    for arm in ("first_visit", "all_recorded"):
        os.makedirs(os.path.join(dst, arm), exist_ok=True)
        for f in glob.glob(os.path.join(src, arm, "*.json")):
            shutil.copy(f, os.path.join(dst, arm))
    for f in ("manifest.csv", "settings.json"):
        shutil.copy(os.path.join(src, f), dst)
    home = os.path.join(ROOT, "tools", "lirical", "lirical-cli-2.4.2")
    same, lf = os.path.join(home, "data_same"), os.path.join(home, args.lirical_data)
    os.makedirs(lf, exist_ok=True)
    for f in os.listdir(same):
        if f != "phenotype.hpoa" and not os.path.exists(os.path.join(lf, f)):
            os.link(os.path.join(same, f), os.path.join(lf, f))   # hard link: no extra disk space
    kept = dropped = 0
    with open(os.path.join(same, "phenotype.hpoa"), encoding="utf-8") as fin, \
            open(os.path.join(lf, "phenotype.hpoa"), "w", encoding="utf-8", newline="") as fout:
        head = None
        for line in fin:
            if line.startswith("#"):
                fout.write(line)
                continue
            cols = line.rstrip("\n").split("\t")
            if head is None:
                head = cols
                ri = head.index("reference")
                fout.write(line)
                continue
            if papers & set(cols[ri].split(";")):
                dropped += 1
            else:
                kept += 1
                fout.write(line)
    with open(os.path.join(dst, "papers_removed.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(sorted(papers)) + "\n")
    print(f"{len(papers)} papers removed: {dropped} annotation rows dropped, {kept} kept -> {lf}")


def read_scores(path):
    out = {}
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            d = out.setdefault(r["patient"], {})
            g = r["gene"].strip().upper()
            if g and g not in d:
                d[g] = float(r["score"])
    return out


def aligned(nc, li, gene):
    """(Twenty Genes log P, LIRICAL log10 LR, index of the true gene or -1) over the union of genes.
    A gene missing from one list gets that list's lowest score; -inf is clipped to it too."""
    def fin(d):
        v = [x for x in d.values() if np.isfinite(x)]
        return min(v) if v else 0.0
    lo_n, lo_l = fin(nc), fin(li)
    genes = sorted(set(nc) | set(li))
    a = np.array([nc.get(g, lo_n) for g in genes], float)
    b = np.array([li.get(g, lo_l) for g in genes], float)
    a[~np.isfinite(a)], b[~np.isfinite(b)] = lo_n, lo_l
    return a, b, (genes.index(gene) if gene in genes else -1)


def fused_hits(al, w, k):
    """hit@k for the fused score log P_Twenty Genes + w * ln(10) * log10 LR_LIRICAL, ties at random."""
    out = np.zeros(len(al))
    for i, (a, b, t) in enumerate(al):
        if t < 0:
            continue
        s = np.round(a + w * np.log(10) * b, 9)
        out[i] = hit_k((int((s > s[t]).sum()), int((s == s[t]).sum()) - 1), k)
    return out


def hits(scores_by_patient, truth, pats, k=1):
    return np.array([hit_k(tie_pos(scores_by_patient.get(p, {}), truth[p]), k) for p in pats])


def report(args):
    rng = np.random.default_rng(0)
    with open(os.path.join(args.run, "manifest.csv"), encoding="utf-8") as fh:
        man = list(csv.DictReader(fh))
    truth = {m["patient"]: m["gene"].upper() for m in man}
    variants = sorted(d.split("_", 1)[1] for d in os.listdir(args.run) if d.startswith(("twentygenes_", "nextclue_")))
    if args.only:
        variants = [v for v in variants if v in args.only.split(",")]
    weights = np.round(np.arange(0, 3.01, 0.1), 2)
    leakfree = os.path.exists(os.path.join(args.run, "papers_removed.txt"))
    lines = [f"# Learning from LIRICAL: {args.run}", "",
             "Dev split, symptoms only, " +
             ("LEAK-FREE knowledge for both tools (every patient's paper removed). " if leakfree else
              "leaky knowledge (each patient's own paper still in both tools' data). ") +
             "Ensemble weight chosen by 5-fold cross-validation over patients.", ""]
    for arm in ARMS:
        if not os.path.exists(os.path.join(args.run, "lirical", arm + ".tsv")):
            continue
        li = read_scores(os.path.join(args.run, "lirical", arm + ".tsv"))
        ncs = {v: read_scores(p) for v in variants for p in [_score_file(args.run, v, arm)] if p}
        pats = [m["patient"] for m in man if m["patient"] in li and all(m["patient"] in s for s in ncs.values())]
        if not pats:
            continue
        rows = {"LIRICAL": {k: hits(li, truth, pats, k) for k in (1, 3, 10)}}
        for v, s in ncs.items():
            rows[f"Twenty Genes {v}"] = {k: hits(s, truth, pats, k) for k in (1, 3, 10)}
            # ensemble: weight fitted on 4 folds, applied to the 5th
            folds = np.arange(len(pats)) % 5
            perm = rng.permutation(len(pats))
            folds = folds[np.argsort(perm)]
            fused = {k: np.zeros(len(pats)) for k in (1, 3, 10)}
            chosen = []
            al = [aligned(s.get(p, {}), li.get(p, {}), truth[p]) for p in pats]
            cache = {wt: {k: fused_hits(al, wt, k) for k in (1, 3, 10)} for wt in weights}
            for f in range(5):
                tr, te = folds != f, folds == f
                # pick by top-1, then top-10 to break ties
                best = max(weights, key=lambda wt: (cache[wt][1][tr].mean(), cache[wt][10][tr].mean()))
                chosen.append(best)
                for k in (1, 3, 10):
                    fused[k][te] = cache[best][k][te]
            rows[f"Ensemble {v} + LIRICAL (w {min(chosen)}–{max(chosen)})"] = fused
        lines += [f"## {arm}  (n = {len(pats)})", "",
                  "| Method | Top-1 | Top-3 | Top-10 | Top-1 vs LIRICAL |", "|---|---|---|---|---|"]
        base = rows["LIRICAL"][1]
        for name, h in rows.items():
            if name == "LIRICAL":
                diff = "–"
            else:
                d = h[1] - base
                lo, hi = boot(d, rng)
                diff = f"{d.mean():+.1%} [{lo:+.1%}, {hi:+.1%}]" + (" *" if lo > 0 or hi < 0 else "")
            lines.append(f"| {name} | {h[1].mean():.1%} | {h[3].mean():.1%} | {h[10].mean():.1%} | {diff} |")
        lines.append("")
    lines.append("\\* the 95% paired-bootstrap interval excludes zero. Ties count as broken at random.")
    text = "\n".join(lines)
    print(text)
    with open(os.path.join(args.run, "lirical_ideas.md"), "w", encoding="utf-8") as fh:
        fh.write(text + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["score", "report", "setup_leakfree"])
    ap.add_argument("--out", default=os.path.join(ROOT, "compare", "dev_leakfree"), help="setup_leakfree: new run folder")
    ap.add_argument("--leakfree", action="store_true", help="score: remove the run's patients' papers from the knowledge")
    ap.add_argument("--run", default=os.path.join(ROOT, "compare", "dev_exam"))
    ap.add_argument("--variant", default="base", help="a name from VARIANTS, or any new name used with --set")
    ap.add_argument("--set", nargs="*", default=[], help="Config overrides key=value")
    ap.add_argument("--only", default="", help="report: comma-separated variants to show")
    ap.add_argument("--arms", default=",".join(ARMS))
    ap.add_argument("--keep", type=int, default=3000, help="genes kept per patient")
    ap.add_argument("--lirical-data", default="data_leakfree", help="setup_leakfree: LIRICAL data folder to write")
    args = ap.parse_args()
    {"score": score, "report": report, "setup_leakfree": setup_leakfree}[args.cmd](args)


if __name__ == "__main__":
    main()

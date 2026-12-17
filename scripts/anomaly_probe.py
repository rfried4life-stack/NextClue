"""How much do symptoms that don't fit the true disease move its ranking?

Runs Twenty Genes on the leak-free DNA head-to-head patients (scripts/dna_h2h.py) and, for each
patient and arm, reports:
  - how many of the recorded "yes" symptoms the true disease doesn't explain (natural anomalies)
  - for misses: what puts the leading wrong gene ahead (prior, symptoms it explains that the true
    disease doesn't, symptoms only the true disease explains, "no" answers), and whether removing
    ONE symptom would put the true gene first
  - robustness: top-1 after adding 1 or 2 random stray findings (a symptom of a random other
    disease that the true disease doesn't explain)

    py scripts/anomaly_probe.py --run compare/dna_leakfree [--set key=value ...] [--limit N]
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import time
from dataclasses import replace

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

from dna_h2h import read_packet  # noqa: E402

EXPLAINED = 0.05     # a "yes" with P(symptom | true disease) below this is an anomaly for that disease


def parse_set(cfg, items):
    for k, v in (kv.split("=", 1) for kv in items):
        cur = getattr(cfg, k)
        cfg = replace(cfg, **{k: (v.lower() in ("1", "true", "yes")) if isinstance(cur, bool) else type(cur)(v)})
    return cfg


def rank_of(ranked, gene):
    sc = dict(ranked)
    if gene not in sc:
        return 10 ** 6
    return sum(1 for _, v in ranked if v >= sc[gene])


def contributions(b):
    """Single-cause log score parts per unit: prior, per-'yes' and per-'no' log-likelihood ratios
    against 'unsolved' (so a symptom no hypothesis explains contributes ~0 to everyone)."""
    from twentygenes.model import noise
    cfg = b.cfg
    yes = [t for t, a in b.answers.items() if a == "yes"]
    no = [t for t, a in b.answers.items() if a == "no"]
    Y, _ = b.unit_probs(yes)
    _, N = b.unit_probs(no)
    ly, ln = b.leaks(yes), b.leaks(no)
    fp_y, fn_y = noise(cfg, [t in b.asked for t in yes])
    fp_n, fn_n = noise(cfg, [t in b.asked for t in no])
    py = 1 - (1 - Y) * (1 - ly)
    pn = 1 - (1 - N) * (1 - ln)
    cy = np.log(py * (1 - fn_y) + (1 - py) * fp_y) - np.log(ly * (1 - fn_y) + (1 - ly) * fp_y)
    cn = np.log(pn * fn_n + (1 - pn) * (1 - fp_n)) - np.log(ln * fn_n + (1 - ln) * (1 - fp_n))
    return yes, no, Y, np.log(b.unit_prior + 1e-300), cy, cn


def analyse(b, gene):
    yes, no, Y, prior, cy, cn = contributions(b)
    genes = np.array(b.unit_genes)
    total = prior + cy.sum(1) + cn.sum(1)
    tu = np.where(genes == gene)[0]
    if not len(tu):
        return None
    t = tu[np.argmax(total[tu])]
    other = np.where(genes != gene)[0]
    r = other[np.argmax(total[other])]
    anomalies = [j for j in range(len(yes)) if Y[tu, j].max() < EXPLAINED]
    gap = total[r] - total[t]
    dy = cy[r] - cy[t]
    out = {
        "n_yes": len(yes), "n_no": len(no), "n_anom": len(anomalies),
        "gap": float(gap),
        "prior": float(prior[r] - prior[t]),
        "yes_rival_only": float(dy[dy > 0].sum()),       # symptoms the rival explains better
        "yes_true_only": float(-dy[dy < 0].sum()),       # symptoms the true disease explains better
        "anom_part": float(dy[anomalies].clip(0).sum()) if anomalies else 0.0,
        "no_part": float((cn[r] - cn[t]).sum()),         # >0: "no"s hurt the true disease more
        "max_single_yes": float(dy.max()) if len(dy) else 0.0,
        "flip_by_one_yes": bool(gap > 0 and len(dy) and dy.max() > gap),
        "true_n_terms": len(b.kb.direct_terms[b.unit_rows[t]]) if b.unit_rows[t] >= 0 else -1,
        "rival_n_terms": len(b.kb.direct_terms[b.unit_rows[r]]) if b.unit_rows[r] >= 0 else -1,
        "rival_new": bool(b.unit_rows[r] < 0), "true_new": bool(b.unit_rows[t] < 0),
        "flip_by_one_no": bool(gap > 0 and len(no) and (cn[r] - cn[t]).max() > gap),
    }
    return out


def stray_terms(b, kb, gene, rng, k, present):
    """k random symptoms of random other diseases that the true disease doesn't explain."""
    genes = np.array(b.unit_genes)
    tu = np.where(genes == gene)[0]
    out, tries = [], 0
    while len(out) < k and tries < 200:
        tries += 1
        d = int(rng.integers(len(kb.diseases)))
        if gene in kb.disease_genes[d]:
            continue
        terms = [t for t in kb.direct_terms[d] if t not in present and t not in out]
        if not terms:
            continue
        cand = terms[int(rng.integers(len(terms)))]
        Y, _ = b.unit_probs([cand])
        if len(tu) == 0 or Y[tu, 0].max() < EXPLAINED:   # no unit for the gene: it explains nothing
            out.append(cand)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", default="compare/dna_leakfree")
    ap.add_argument("--set", nargs="*", default=[])
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--out", default="")
    ap.add_argument("--full-breadth", action="store_true",
                    help="breadth_weight uses each disease's breadth from the FULL annotations (removing the "
                         "patient's own paper shrinks the true disease, which a breadth penalty would reward)")
    args = ap.parse_args()
    sys.stdout.reconfigure(encoding="utf-8")
    from twentygenes.config import Config
    from twentygenes.knowledge import Knowledge
    from twentygenes.leakfree import RawAnnotations
    from twentygenes.model import Belief
    from twentygenes.variants import annotate, gene_calls, read_vcf
    run = os.path.join(ROOT, args.run) if not os.path.isabs(args.run) else args.run
    kb = Knowledge.load(os.path.join(ROOT, "data", "knowledge.pkl"))
    papers = set(open(os.path.join(run, "papers_removed.txt"), encoding="utf-8").read().split())
    raw = RawAnnotations(kb, os.path.join(ROOT, "data", "phenotype.hpoa"))
    kb_lf = kb.with_annotations(*raw.without_papers(papers))
    if args.full_breadth:
        kb_lf._breadth = kb.breadth()
    cfg = parse_set(replace(Config(), use_age=True), args.set)
    with open(os.path.join(run, "manifest.csv"), encoding="utf-8") as fh:
        man = list(csv.DictReader(fh))[:args.limit or None]
    rows = []
    t0 = time.time()
    for n, m in enumerate(man):
        pid, gene = m["patient"], m["gene"]
        _, age, sex, first, _ = read_packet(os.path.join(run, "first_visit", pid + ".json"))
        _, _, _, pres, exc = read_packet(os.path.join(run, "all_recorded", pid + ".json"))
        variants = read_vcf(os.path.join(run, "vcf", pid + ".vcf"))
        annotate(variants, None, sex=sex)
        calls, _ = gene_calls(variants, sex=sex)
        rng = np.random.default_rng(args.seed * 100003 + n)
        for arm, ys, ns in (("first_visit", list(first), []), ("all_recorded", list(pres),
                                                               [t for t in exc if t not in pres])):
            b = Belief(kb_lf, cfg, calls, age, sex, allow_pairs=True, allow_new=True)
            for t in ys:
                b.set_answer(t, "yes")
            for t in ns:
                b.set_answer(t, "no")
            b.update()
            row = {"patient": pid, "gene": gene, "arm": arm, "rank": rank_of(b.ranked_genes(), gene)}
            a = analyse(b, gene)
            row.update(a or {})
            strays = stray_terms(b, kb_lf, gene, rng, 2, set(ys) | set(ns))
            for k in (1, 2):
                if len(strays) < k:
                    row[f"rank_plus{k}"] = row["rank"]
                    continue
                for t in strays[k - 1:k]:
                    b.set_answer(t, "yes")
                b.update()
                row[f"rank_plus{k}"] = rank_of(b.ranked_genes(), gene)
            rows.append(row)
        if (n + 1) % 20 == 0:
            print(f"  {n + 1}/{len(man)} ({time.time() - t0:.0f}s)", flush=True)
    out = args.out or os.path.join(run, "anomaly_probe" + ("_" + "_".join(args.set) if args.set else "") + ("_fullE" if args.full_breadth else "") + ".json")
    with open(out, "w", encoding="utf-8") as fh:
        json.dump({"set": args.set, "rows": rows}, fh)
    summarise(rows)
    print(f"wrote {out} ({time.time() - t0:.0f}s)")


def summarise(rows):
    for arm in ("first_visit", "all_recorded"):
        R = [r for r in rows if r["arm"] == arm]
        if not R:
            continue
        n = len(R)
        top1 = lambda key: 100 * sum(r[key] == 1 for r in R) / n  # noqa: E731
        print(f"\n== {arm} (n = {n})")
        print(f"top-1 {top1('rank'):.1f} | +1 stray finding {top1('rank_plus1'):.1f} | +2 {top1('rank_plus2'):.1f}")
        hits = [r for r in R if r["rank"] == 1]
        lost1 = sum(r["rank_plus1"] > 1 for r in hits)
        print(f"of {len(hits)} correct, one stray finding knocks {lost1} out of first place")
        A = [r for r in R if "n_yes" in r]
        print(f"'yes' symptoms the true disease doesn't explain: {np.mean([r['n_anom'] for r in A]):.2f} of "
              f"{np.mean([r['n_yes'] for r in A]):.2f} on average; patients with >= 1: "
              f"{100 * np.mean([r['n_anom'] > 0 for r in A]):.0f}%")
        miss = [r for r in A if r["rank"] > 1 and r["gap"] > 0]
        if miss:
            f = lambda k: np.mean([r[k] for r in miss])  # noqa: E731
            print(f"misses with the true gene behind on the single-cause score: {len(miss)}")
            print(f"  mean gap {f('gap'):.2f} nats = prior {f('prior'):+.2f} + rival-only symptoms "
                  f"{f('yes_rival_only'):+.2f} - true-only symptoms {f('yes_true_only'):.2f} + 'no's {f('no_part'):+.2f}")
            print(f"  of the rival-only part, symptoms the true disease doesn't explain at all: {f('anom_part'):.2f}")
            print(f"  removing ONE 'yes' would put the true gene ahead: {sum(r['flip_by_one_yes'] for r in miss)}"
                  f"; ONE 'no': {sum(r['flip_by_one_no'] for r in miss)}")
            tn = [r["true_n_terms"] for r in miss if r["true_n_terms"] >= 0]
            rn = [r["rival_n_terms"] for r in miss if r["rival_n_terms"] >= 0]
            print(f"  symptoms listed: true disease median {np.median(tn):.0f}, winning wrong disease median {np.median(rn):.0f}"
                  f"; winner is an undescribed-disease unit {sum(r['rival_new'] for r in miss)}, true is {sum(r['true_new'] for r in miss)}")
            print(f"  prior is the larger part of the gap: {sum(r['prior'] > r['yes_rival_only'] - r['yes_true_only'] for r in miss)}")


if __name__ == "__main__":
    main()

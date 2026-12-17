"""Why does LIRICAL beat Twenty Genes on symptoms alone, leak-free? (dev split, exploratory)

Scores the leak-free head-to-head patients (compare/dev_leakfree, see scripts/lirical_ideas.py)
with Twenty Genes' likelihoods but different ways of turning them into a gene ranking, to separate
"the symptom model" from "how diseases become a gene list":

  sum        Twenty Genes as it is: P(gene) = sum over its diseases, prior split evenly per gene
  max        a gene scores as its best disease, every disease equal prior (LIRICAL's way)
  omim       like sum, but only OMIM + DECIPHER diseases (LIRICAL's default disease set)
  omim_max   both

  py scripts/lirical_gap.py --arm all_recorded [--set key=value ...]

Prints top-1/3/10 per variant, next to LIRICAL, and the per-patient table to
<run>/lirical_gap_<arm>.csv.
"""
import argparse
import csv
import os
import sys
from dataclasses import replace

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "scripts"))

from compare_score import boot, hit_k, tie_pos  # noqa: E402
from lirical_ideas import read_packet, read_scores, run_papers  # noqa: E402
from twentygenes.config import Config  # noqa: E402
from twentygenes.knowledge import Knowledge  # noqa: E402
from twentygenes.leakfree import RawAnnotations  # noqa: E402
from twentygenes.model import Belief, answer_prob_no, answer_prob_yes  # noqa: E402

VARIANTS = ("sum", "max", "omim", "omim_max")


def unit_loglik(b, cfg):
    """log P(answers | unit) for every unit (single-cause hypotheses), as in Belief.update."""
    yes = [t for t, a in b.answers.items() if a == "yes"]
    no = [t for t, a in b.answers.items() if a == "no"]
    Y, _ = b.unit_probs(yes)
    _, N = b.unit_probs(no)
    ly, ln = b.leaks(yes), b.leaks(no)
    return (np.log(answer_prob_yes(1 - (1 - Y) * (1 - ly), cfg)).sum(-1)
            + np.log(answer_prob_no(1 - (1 - N) * (1 - ln), cfg)).sum(-1))


def gene_scores(b, ll, variant, kb):
    keep = np.ones(len(ll), bool)
    if variant.startswith("omim"):
        names = kb.disease_ids_by_row
        keep = np.array([names[r].split(":")[0] in ("OMIM", "DECIPHER") for r in b.unit_rows])
    out = {}
    if variant.endswith("max"):
        for i in np.flatnonzero(keep):
            g = b.unit_genes[i]
            out[g] = max(out.get(g, -np.inf), ll[i])
    else:
        lp = ll + np.log(b.unit_prior + 1e-300)
        for i in np.flatnonzero(keep):
            g = b.unit_genes[i]
            out[g] = np.logaddexp(out.get(g, -np.inf), lp[i])
    return {g: round(float(v), 9) for g, v in out.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", default=os.path.join(ROOT, "compare", "dev_leakfree"))
    ap.add_argument("--arm", default="all_recorded")
    ap.add_argument("--set", nargs="*", default=[])
    ap.add_argument("--leaky", action="store_true", help="keep the patients' papers (default: remove them)")
    args = ap.parse_args()
    over = {}
    for kv in args.set:
        k, v = kv.split("=")
        cur = getattr(Config(), k)
        over[k] = (v.lower() in ("1", "true", "yes")) if isinstance(cur, bool) else type(cur)(v)
    cfg = replace(Config(), **over)
    kb = Knowledge.load(os.path.join(ROOT, "data", "knowledge.pkl"))
    papers = set() if args.leaky else run_papers(args.run)
    if "default_freq" in over:
        # frequency-less annotations are filled in at build time: rebuild every disease's profile
        raw = RawAnnotations(kb, os.path.join(ROOT, "data", "phenotype.hpoa"), cfg)
        kb = kb.with_annotations(*raw.without_papers(papers, diseases=list(kb.disease_index)))
    elif papers:
        raw = RawAnnotations(kb, os.path.join(ROOT, "data", "phenotype.hpoa"))
        kb = kb.with_annotations(*raw.without_papers(papers))
    kb.disease_ids_by_row = {r: d for d, r in kb.disease_index.items()}
    with open(os.path.join(args.run, "manifest.csv"), encoding="utf-8") as fh:
        man = list(csv.DictReader(fh))
    li = read_scores(os.path.join(args.run, "lirical", args.arm + ".tsv"))
    rows, hits = [], {v: {k: [] for k in (1, 3, 10)} for v in VARIANTS + ("LIRICAL",)}
    for m in man:
        pid, gene = m["patient"], m["gene"].upper()
        _, age, sex, pres, exc = read_packet(os.path.join(args.run, args.arm, pid + ".json"))
        b = Belief(kb, cfg, None, age, sex, allow_pairs=False, allow_new=False)
        for t in pres:
            b.set_answer(t, "yes")
        for t in exc:
            if t not in pres:
                b.set_answer(t, "no")
        ll = unit_loglik(b, cfg)
        row = {"patient": pid, "gene": gene, "disease": m["disease"], "n_yes": len(pres), "n_no": len(exc)}
        # annotations the true disease has left after the leak removal
        rws = [kb.disease_index[d] for d in m["disease"].split("|") if d in kb.disease_index]
        row["true_annotations_left"] = max((kb.F[r].nnz for r in rws), default=0)
        for v in VARIANTS:
            pos = tie_pos(gene_scores(b, ll, v, kb), gene)
            row[v] = "" if pos is None else f"{pos[0]}:{pos[1]}"
            for k in (1, 3, 10):
                hits[v][k].append(hit_k(pos, k))
        pos = tie_pos(li.get(pid, {}), gene)
        row["LIRICAL"] = "" if pos is None else f"{pos[0]}:{pos[1]}"
        for k in (1, 3, 10):
            hits["LIRICAL"][k].append(hit_k(pos, k))
        rows.append(row)
    rng = np.random.default_rng(0)
    base = np.array(hits["LIRICAL"][1])
    print(f"{args.run} {args.arm} {'leaky' if args.leaky else 'leak-free'} {over or ''} (n = {len(rows)})")
    print("variant    top1   top3   top10  top1 vs LIRICAL")
    for v in ("LIRICAL",) + VARIANTS:
        h = {k: np.array(x) for k, x in hits[v].items()}
        d = h[1] - base
        lo, hi = boot(d, rng)
        print(f"{v:9s} {h[1].mean():6.1%} {h[3].mean():6.1%} {h[10].mean():6.1%}  {d.mean():+.1%} [{lo:+.1%}, {hi:+.1%}]")
    out = os.path.join(args.run, f"lirical_gap_{args.arm}.csv")
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()

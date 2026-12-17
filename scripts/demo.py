"""Interactive demo: you play the clinician and answer Twenty Genes' questions.

  py scripts/demo.py --terms HP:0001250,HP:0001263 --age 2 --genes candidates.tsv
  py scripts/demo.py --case data/phenopackets/.../some_case.json      (uses that case's first 3 features)

candidates.tsv columns: gene  score  zygosity     (without --genes: phenotype-only mode)
Answer each question with y / n / u (unknown) / q (quit).
"""
import argparse
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from twentygenes.config import Config  # noqa: E402
from twentygenes.evidence import GeneEvidence  # noqa: E402
from twentygenes.genotype import load_candidates_tsv, synth_candidates  # noqa: E402
from twentygenes.knowledge import Knowledge  # noqa: E402
from twentygenes.model import Belief  # noqa: E402
from twentygenes.phenopackets_io import read_phenopacket  # noqa: E402
from twentygenes.questions import choose_question  # noqa: E402


def show(belief, kb):
    print("\n  Top explanations:")
    for genes, p in belief.top_gene_sets(5):
        label = " + ".join(genes) if genes else "(none of the candidates / unsolved)"
        print(f"    {p:6.1%}  {label}")
    groups, unexplained = belief.explain()
    for i, terms in groups.items():
        print(f"  {belief.unit_label(i)} explains: " + ", ".join(kb.onto.name(t) for t in terms))
    if belief.p_new_disease() >= 0.2:
        print(f"  ! {belief.p_new_disease():.0%} chance this involves a disease not yet described: "
              "consider matchmaking (GeneMatcher) and research reanalysis")
    if unexplained:
        print("  Unexplained: " + ", ".join(kb.onto.name(t) for t in unexplained))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kb", default=os.path.join(ROOT, "data", "knowledge.pkl"))
    ap.add_argument("--terms", default="")
    ap.add_argument("--age", type=float, default=None)
    ap.add_argument("--sex", default=None)
    ap.add_argument("--genes", default=None)
    ap.add_argument("--case", default=None)
    args = ap.parse_args()

    kb = Knowledge.load(args.kb)
    cfg = Config()
    terms = [t.strip() for t in args.terms.split(",") if t.strip()]
    age, sex, cands = args.age, args.sex, None
    if args.case:
        case = read_phenopacket(args.case)
        terms = terms or sorted(t for t in case.present if t in kb.term_index)[:3]
        age, sex = age or case.age_years, sex or case.sex
        cands = synth_candidates(case.genes, kb, np.random.default_rng(0))
        print(f"Case {case.case_id}: (hidden answer: {case.genes})")
    if args.genes:
        cands = load_candidates_tsv(args.genes)

    evidence = GeneEvidence.load(os.path.join(os.path.dirname(args.kb), "evidence.pkl"))
    belief = Belief(kb, cfg, cands, age, sex, evidence=evidence)
    for t in terms:
        belief.set_answer(t, "yes")
    belief.update()
    print("Starting symptoms: " + "; ".join(kb.onto.name(t) for t in terms))
    show(belief, kb)
    for _ in range(cfg.max_questions * 2):
        top = belief.ranked_genes()
        if top and top[0][1] >= cfg.stop_confidence:
            print(f"\nConfident: {top[0][0]} ({top[0][1]:.0%}). Stopping.")
            break
        q, ig = choose_question(belief)
        if q is None:
            print("\nNo useful questions left.")
            break
        ans = input(f"\nQ: {kb.onto.name(q)} ({q})?  [y/n/u/q] (info gain {ig:.2f}) ").strip().lower()
        if ans.startswith("q"):
            break
        belief.set_answer(q, {"y": "yes", "n": "no"}.get(ans[:1], "unknown"))
        belief.update()
        show(belief, kb)
    print("\nResearch prototype only - not for clinical decisions.")


if __name__ == "__main__":
    main()

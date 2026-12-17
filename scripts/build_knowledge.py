"""Step 2: turn the HPO files into data/knowledge.pkl (takes ~1 minute)."""
import argparse
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from twentygenes.evidence import GeneEvidence  # noqa: E402
from twentygenes.knowledge import Knowledge  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=os.path.join(ROOT, "data"))
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    t0 = time.time()
    kb = Knowledge.build(os.path.join(args.data, "hp.obo"),
                         os.path.join(args.data, "phenotype.hpoa"),
                         os.path.join(args.data, "genes_to_disease.txt"))
    out = args.out or os.path.join(args.data, "knowledge.pkl")
    kb.save(out)
    print(f"diseases: {len(kb.diseases)}   symptom terms: {len(kb.terms)}   "
          f"genes: {len(kb.gene_diseases)}   nonzero links: {kb.F.nnz}")
    print(f"diseases with inheritance mode: {sum(1 for s in kb.inheritance if s)}   "
          f"with onset: {int((kb.disease_onset > 0).sum())}")
    print(f"saved {out} in {time.time() - t0:.0f}s")

    ev = GeneEvidence.build(args.data)
    ev.save(os.path.join(os.path.dirname(out), "evidence.pkl"))
    print("gene evidence: " + ("; ".join(ev.notes) if ev.notes else
                               "none found (run download_data.py --extras for the new-disease features)"))


if __name__ == "__main__":
    main()

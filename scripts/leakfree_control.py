"""Control for experiment 1: the same patients and pipeline, but the patient's own paper is NOT removed.

Rules out a bug in leave-one-paper-out: if accuracy comes back here, the leak-free drop is real.

  py scripts/leakfree_control.py --out results/control_full_kb.csv
  (then compare with results/leakfree_questions.csv; see README "Leak-free results")
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

import twentygenes.leakfree as lf  # noqa: E402

# Patched at import, so worker processes (which re-import this file) get it too.
lf.RawAnnotations.without_papers = lambda self, papers, diseases=None, only=None: ({}, {})

import leakfree_benchmark as lb  # noqa: E402

lb.RawAnnotations = lf.RawAnnotations

if __name__ == "__main__":
    out = sys.argv[sys.argv.index("--out") + 1] if "--out" in sys.argv else "results/control_full_kb.csv"
    sys.argv = [os.path.join(HERE, "leakfree_benchmark.py"), "questions", "--strategies",
                "pheno_only,pheno_static,twentygenes", "--workers", "1", "--out", out]
    lb.main()

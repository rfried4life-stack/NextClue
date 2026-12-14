"""Candidate genes from the patient's sequencing.

Phase 1 uses SYNTHETIC candidate lists (true gene(s) + realistic decoys) so you can
benchmark without patient data. Later, swap in real lists with load_candidates_tsv(),
for example from Exomiser output: one row per gene with a 0-1 variant score and zygosity.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass


@dataclass
class GeneCall:
    symbol: str
    score: float      # 0-1: how damaging the gene's best variant looks
    zygosity: str     # het | hom | hemi | comphet


def synth_candidates(true_genes, kb, rng, n_decoys: int = 150, n_unknown: int = 0, unknown_pool=None):
    """true_genes: [(symbol, zygosity)]. Returns a shuffled list of GeneCall.

    n_decoys  : decoys drawn from known disease genes
    n_unknown : decoys drawn from genes with NO known disease (most real rare variants sit in
                such genes; they matter for the new-disease test). unknown_pool lists real gene
                names (from gnomAD/HPA); without it, placeholder names are used.

    True variants get scores from Beta(5,2) (mean ~0.71); decoys from Beta(2,4)
    (mean ~0.33). The distributions overlap on purpose so the variant score alone
    is not enough to find the answer.
    """
    truth = {g for g, _ in true_genes}
    pool = [g for g in kb.gene_pool() if g not in truth]
    picks = [pool[i] for i in rng.choice(len(pool), size=min(n_decoys, len(pool)), replace=False)]
    if n_unknown:
        upool = sorted(set(unknown_pool or []) - set(kb.gene_pool()) - truth)
        if len(upool) >= n_unknown:
            picks += [upool[i] for i in rng.choice(len(upool), size=n_unknown, replace=False)]
        else:
            picks += [f"UNCHAR{i}" for i in range(n_unknown)]
    calls = [GeneCall(g, float(rng.beta(5, 2)), z) for g, z in true_genes]
    for g in picks:
        r = rng.random()
        z = "het" if r < 0.85 else ("hom" if r < 0.95 else "comphet")
        calls.append(GeneCall(g, float(rng.beta(2, 4)), z))
    rng.shuffle(calls)
    return calls


def load_candidates_tsv(path: str):
    """TSV with columns: gene, score, zygosity."""
    out = []
    with open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            out.append(GeneCall(row["gene"], float(row["score"]), row.get("zygosity", "het")))
    return out


def inheritance_fits(modes: set, zygosity: str, sex: str | None) -> bool:
    """Does this genotype fit any of the disease's inheritance modes?"""
    if not modes:
        return True
    two_hits = zygosity in ("hom", "comphet")
    for m in modes:
        if m in ("AD", "XLD", "MT", "YL"):
            return True
        if m == "AR" and two_hits:
            return True
        if m in ("XLR", "XL"):
            if two_hits or zygosity == "hemi":
                return True
            if m == "XL" or (sex or "").upper() == "MALE":
                return True  # male X variants are often reported as het; XL is ambiguous
    return False

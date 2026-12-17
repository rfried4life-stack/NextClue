"""Which diseases are rare, from the Mondo Disease Ontology (CC BY 4.0, data/mondo.obo).

Mondo tags a disease `rare` when a rare-disease source (Orphanet, NORD, GARD, DOID rare) lists it.
The threshold is lenient: under 200,000 people in the US, so lupus counts as rare. A disease with an
exact Mondo match (MONDO:equivalentTo) that is NOT tagged rare AND has an ICD-10 code is treated as
"more common" (30 of the knowledge base's diseases: diabetes, schizophrenia, osteoporosis...). That's a
coarse two-level stand-in for prevalence; no per-disease prevalence numbers are used.
"""
from __future__ import annotations

import re

_XREF = re.compile(r"^xref: (OMIM|Orphanet|DECIPHER):(\S+) \{[^}]*MONDO:equivalentTo")
_PREFIX = {"OMIM": "OMIM", "Orphanet": "ORPHA", "DECIPHER": "DECIPHER"}


def apply_disease_options(kb, cfg, data_dir: str):
    """The knowledge base with the optional extra diseases and rarity flags of cfg applied.

    cfg.gene_links "all": also link genes to diseases that genes_to_disease.txt marks POLYGENIC or
    UNKNOWN (susceptibility and more common conditions; ~2,700 extra diseases).
    cfg.common_weight != 1: diseases Mondo doesn't tag rare get this prior weight."""
    import os
    if cfg.gene_links != "mendelian":
        types = {"MENDELIAN", "POLYGENIC", "UNKNOWN"} if cfg.gene_links == "all" else \
                {"MENDELIAN"} | {t.strip().upper() for t in cfg.gene_links.split(",")}
        kb = kb.with_gene_links(os.path.join(data_dir, "genes_to_disease.txt"), types)
    if cfg.common_weight != 1.0:
        kb = kb.with_rarity(mondo_rarity(os.path.join(data_dir, "mondo.obo")))
    if cfg.prevalence_weight > 0:
        from twentygenes.orphanet import prevalence_for
        kb = kb.with_prevalence(prevalence_for(set(kb.disease_index),
                                               os.path.join(data_dir, "orphanet", "en_product9_prev.xml"),
                                               os.path.join(data_dir, "mondo.obo")))
    return kb


def mondo_rarity(path: str) -> dict:
    """{disease id (OMIM:/ORPHA:/DECIPHER:): True if rare, False if Mondo doesn't tag it rare}."""
    out = {}
    ids, rare, icd, obsolete = [], False, False, False

    def flush():
        if ids and not obsolete:
            # "common" needs an ICD-10 code too: many newly described ultra-rare syndromes lack the
            # rare tag only because rare-disease registries haven't catalogued them yet
            r = rare or not icd
            for d in ids:
                out[d] = out.get(d, False) or r   # several Mondo terms: rare if any says so
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("[Term]") or line.startswith("[Typedef]"):
                flush()
                ids, rare, icd, obsolete = [], False, False, False
            elif line.startswith("subset: rare"):
                rare = True
            elif line.startswith("is_obsolete: true"):
                obsolete = True
            elif line.startswith("xref: ICD10"):
                icd = True
            elif line.startswith("xref: "):
                m = _XREF.match(line)
                if m:
                    ids.append(f"{_PREFIX[m.group(1)]}:{m.group(2)}")
        flush()
    return out

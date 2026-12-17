"""Read GA4GH phenopackets (v2 JSON) into simple Case objects."""
from __future__ import annotations

import json
import os
import re
from dataclasses import dataclass, field

from .knowledge import ONSET_CODE, ONSETS

ZYGOSITY = {
    "GENO:0000135": "het", "heterozygous": "het",
    "GENO:0000136": "hom", "homozygous": "hom",
    "GENO:0000134": "hemi", "hemizygous": "hemi",
    "GENO:0000402": "comphet", "compound heterozygous": "comphet",
}


@dataclass
class Case:
    case_id: str
    present: set = field(default_factory=set)
    excluded: set = field(default_factory=set)
    age_years: float | None = None
    sex: str | None = None
    diseases: list = field(default_factory=list)
    genes: list = field(default_factory=list)  # [(symbol, zygosity)]
    onset_age: float | None = None             # age when the disease began (medical history)
    feature_onset: dict = field(default_factory=dict)  # present term -> age it began, when recorded
    deceased: bool | None = None               # vitalStatus DECEASED / ALIVE; None if not recorded


def parse_iso_age(text: str):
    """'P3Y6M' -> 3.5 years; returns None if it can't be read."""
    m = re.fullmatch(r"P(?:(\d+)Y)?(?:(\d+)M)?(?:(\d+)W)?(?:(\d+)D)?", (text or "").strip())
    if not m or not any(m.groups()):
        return None
    y, mo, w, d = (int(g) if g else 0 for g in m.groups())
    return y + mo / 12 + w / 52 + d / 365


def _age_from(obj):
    if not isinstance(obj, dict):
        return None
    if "age" in obj:
        return parse_iso_age(obj["age"].get("iso8601duration", ""))
    oc = obj.get("ontologyClass", {}).get("id")
    if oc in ONSET_CODE:
        _, lo, hi = ONSETS[ONSET_CODE[oc] - 1]
        return (lo + hi) / 2
    return None


def read_phenopacket(path: str) -> Case:
    with open(path, encoding="utf-8") as fh:
        pp = json.load(fh)
    subj = pp.get("subject", {})
    case = Case(case_id=pp.get("id", os.path.basename(path)))
    case.sex = subj.get("sex")
    case.age_years = _age_from(subj.get("timeAtLastEncounter"))
    vs = (subj.get("vitalStatus") or {}).get("status")
    case.deceased = {"DECEASED": True, "ALIVE": False}.get(vs)

    for feat in pp.get("phenotypicFeatures", []):
        tid = feat.get("type", {}).get("id")
        if tid:
            (case.excluded if feat.get("excluded") else case.present).add(tid)
            if not feat.get("excluded") and "onset" in feat:
                a = _age_from(feat["onset"])
                if a is not None:
                    case.feature_onset[tid] = a
    onsets = [a for d in pp.get("diseases", []) if "onset" in d for a in [_age_from(d["onset"])] if a is not None]
    case.onset_age = min(onsets) if onsets else None

    gene_alleles: dict = {}
    for interp in pp.get("interpretations", []):
        diag = interp.get("diagnosis", {})
        did = diag.get("disease", {}).get("id")
        if did and did not in case.diseases:
            case.diseases.append(did)
        for gi in diag.get("genomicInterpretations", []):
            vd = gi.get("variantInterpretation", {}).get("variationDescriptor", {})
            sym = vd.get("geneContext", {}).get("symbol") or gi.get("gene", {}).get("symbol")
            if not sym:
                continue
            st = vd.get("allelicState", {})
            zyg = ZYGOSITY.get(st.get("id")) or ZYGOSITY.get(st.get("label", "").lower(), "het")
            gene_alleles.setdefault(sym, []).append(zyg)
    for sym, zs in gene_alleles.items():
        if "hom" in zs:
            z = "hom"
        elif "hemi" in zs:
            z = "hemi"
        elif "comphet" in zs or zs.count("het") >= 2:
            z = "comphet"
        else:
            z = "het"
        case.genes.append((sym, z))
    return case


def load_cases(folder: str) -> list:
    cases = []
    for root, _, files in os.walk(folder):
        for f in files:
            if f.endswith(".json"):
                try:
                    cases.append(read_phenopacket(os.path.join(root, f)))
                except (json.JSONDecodeError, KeyError, AttributeError):
                    pass
    return cases


def usable_cases(cases, kb, min_terms: int = 3) -> list:
    """Keep single-gene cases whose disease and gene are in the knowledge base."""
    out = []
    for c in cases:
        if len(c.genes) != 1 or not c.diseases:
            continue
        sym = c.genes[0][0]
        if sym not in kb.gene_diseases:
            continue
        c.feature_onset = {kb.onto.canonical(t): a for t, a in c.feature_onset.items() if t in kb.onto}
        c.present = {kb.onto.canonical(t) for t in c.present if t in kb.onto}
        c.excluded = {kb.onto.canonical(t) for t in c.excluded if t in kb.onto}
        if sum(1 for t in c.present if t in kb.term_index) >= min_terms:
            out.append(c)
    return out

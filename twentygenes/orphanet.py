"""Orphanet disease data (CC BY 4.0, orphadata.com), downloaded to data/orphanet/.

- en_product4.xml: clinical signs. Each Orphanet disorder's HPO terms with a frequency class.
  HPO's own ORPHA: annotations come from this file, so the new information is copying these
  profiles onto the OMIM entries for the same disease (exact matches in Mondo).
- en_product9_prev.xml: prevalence. Point/birth prevalence classes per disorder, used as a prior.

Caveat: Orphanet curates from the literature, so these profiles can't be removed paper by paper
in leave-one-paper-out benchmarks; gains may be partly a leak.
"""
from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from collections import defaultdict

# midpoint of each Orphanet frequency class (Obligate kept below 1: shrinkage logic, see freq_shrink)
SIGN_FREQ = {"Obligate": 0.9, "Very frequent": 0.9, "Frequent": 0.55, "Occasional": 0.17, "Very rare": 0.025}

# point/birth prevalence classes -> cases per million (midpoints)
PREV_CLASS = {">1 / 1000": 2000.0, "6-9 / 10 000": 750.0, "1-5 / 10 000": 300.0,
              "1-9 / 100 000": 50.0, "1-9 / 1 000 000": 5.0, "<1 / 1 000 000": 0.5}
CASES_ONLY = 0.3   # per million, for disorders Orphanet knows only from case/family counts

_XREF = re.compile(r"^xref: (OMIM|Orphanet|DECIPHER):(\S+) \{[^}]*MONDO:equivalentTo")
_PREFIX = {"OMIM": "OMIM", "Orphanet": "ORPHA", "DECIPHER": "DECIPHER"}


def mondo_groups(path: str) -> list:
    """Lists of disease ids (OMIM:/ORPHA:/DECIPHER:) that one Mondo term marks as exactly equivalent."""
    out, ids, obsolete = [], [], False
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("[Term]") or line.startswith("[Typedef]"):
                if len(ids) > 1 and not obsolete:
                    out.append(ids)
                ids, obsolete = [], False
            elif line.startswith("is_obsolete: true"):
                obsolete = True
            elif line.startswith("xref: "):
                m = _XREF.match(line)
                if m:
                    ids.append(f"{_PREFIX[m.group(1)]}:{m.group(2)}")
    if len(ids) > 1 and not obsolete:
        out.append(ids)
    return out


def orpha_to_others(mondo_path: str) -> dict:
    """{ORPHA:x: [OMIM/DECIPHER ids of the same disease]}."""
    out = defaultdict(list)
    for ids in mondo_groups(mondo_path):
        orpha = [d for d in ids if d.startswith("ORPHA:")]
        others = [d for d in ids if not d.startswith("ORPHA:")]
        for o in orpha:
            out[o].extend(others)
    return out


def clinical_signs(path: str) -> dict:
    """{ORPHA:x: [(HPO id, frequency)]}; 'Excluded' signs are left out."""
    out = {}
    for _, el in ET.iterparse(path):
        if el.tag != "Disorder" or el.find("HPODisorderAssociationList") is None:
            continue
        code = el.findtext("OrphaCode")
        terms = []
        for a in el.iter("HPODisorderAssociation"):
            hpo = a.findtext("HPO/HPOId")
            cls = (a.findtext("HPOFrequency/Name") or "").split(" (")[0]
            if hpo and cls in SIGN_FREQ:
                terms.append((hpo, SIGN_FREQ[cls]))
        if code and terms:
            out[f"ORPHA:{code}"] = terms
        el.clear()
    return out


def signs_for(kb_diseases, signs_path: str, mondo_path: str) -> dict:
    """Orphanet's clinical signs mapped onto the knowledge base's non-Orphanet diseases.
    {disease id: [(term, freq)]}. A disease matching several Orphanet entries gets the higher frequency."""
    signs = clinical_signs(signs_path)
    out = defaultdict(dict)
    for orpha, others in orpha_to_others(mondo_path).items():
        for d in others:
            if d in kb_diseases and orpha in signs:
                for t, f in signs[orpha]:
                    out[d][t] = max(f, out[d].get(t, 0.0))
    return {d: list(ts.items()) for d, ts in out.items()}


def prevalence(path: str) -> dict:
    """{ORPHA:x: cases per million}. Worldwide point/birth prevalence preferred, then Europe, then any
    region; disorders with only case counts get CASES_ONLY."""
    out = {}
    rank = {"Worldwide": 0, "Europe": 1}
    for _, el in ET.iterparse(path):
        if el.tag != "Disorder" or el.find("PrevalenceList") is None:
            continue
        code = el.findtext("OrphaCode")
        best, cases = None, False
        for p in el.iter("Prevalence"):
            typ = p.findtext("PrevalenceType/Name") or ""
            cls = p.findtext("PrevalenceClass/Name")
            geo = p.findtext("PrevalenceGeographic/Name") or ""
            if typ == "Cases/families":
                cases = True
            elif typ in ("Point prevalence", "Birth prevalence") and cls in PREV_CLASS:
                key = (rank.get(geo, 2), 0 if typ == "Point prevalence" else 1)
                if best is None or key < best[0]:
                    best = (key, PREV_CLASS[cls])
        if code and (best or cases):
            out[f"ORPHA:{code}"] = best[1] if best else CASES_ONLY
        el.clear()
    return out


def prevalence_for(kb_diseases, prev_path: str, mondo_path: str) -> dict:
    """{knowledge-base disease id: cases per million}, for ORPHA ids and their Mondo-equivalent ids."""
    prev = prevalence(prev_path)
    out = {d: v for d, v in prev.items() if d in kb_diseases}
    for orpha, others in orpha_to_others(mondo_path).items():
        if orpha in prev:
            for d in others:
                if d in kb_diseases:
                    out[d] = max(out.get(d, 0.0), prev[orpha])
    return out

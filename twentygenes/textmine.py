"""Extra disease knowledge from text: HPO symptoms named in Mondo disease definitions.

data/disease_info.pkl holds Mondo's definition of ~8,700 diseases (CC BY 4.0), written from Orphanet,
OMIM and NCIt summaries. Symptoms named there that HPO's annotations lack are added at a modest
frequency (cfg.text_freq). Matching is plain dictionary lookup of HPO names and EXACT synonyms
(longest match first); a mention right after "no", "not", "without" or "absence of" is skipped.

These annotations cite "MONDO_DEF", not a paper, so leave-one-paper-out can't remove them. Summaries
may be based on the patient's own paper, so benchmark gains are an upper bound.
"""
from __future__ import annotations

import pickle
import re

_WORD = re.compile(r"[a-z0-9]+")
_NEG = {"no", "not", "without", "absence", "absent", "lack", "lacking", "free"}


def hpo_phrases(obo_path: str, onto, min_depth: int = 3) -> dict:
    """{normalized phrase: HPO term} from names and EXACT synonyms of specific phenotype terms."""
    out = {}
    cur, in_term = None, False
    with open(obo_path, encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if line.startswith("["):
                in_term, cur = line == "[Term]", None
                continue
            if not in_term:
                continue
            if line.startswith("id: "):
                cur = line[4:]
            elif cur and (line.startswith("name: ") or (line.startswith("synonym: ") and " EXACT" in line)):
                text = line[6:] if line.startswith("name: ") else line.split('"')[1]
                words = _WORD.findall(text.lower())
                if len(" ".join(words)) < 5 or not onto.is_phenotype(cur) or onto.depth(cur) < min_depth:
                    continue
                out.setdefault(" ".join(words), cur)
    return out


def mine_definitions(info_path: str, phrases: dict, diseases=None, max_words: int = 8) -> dict:
    """{disease id: sorted HPO terms named in its Mondo definition}."""
    with open(info_path, "rb") as fh:
        info = pickle.load(fh)["diseases"]
    out = {}
    for d, rec in info.items():
        if diseases is not None and d not in diseases:
            continue
        text = rec.get("definition") or ""
        words = _WORD.findall(text.lower())
        found, i = set(), 0
        while i < len(words):
            hit = None
            for n in range(min(max_words, len(words) - i), 0, -1):   # longest match first
                t = phrases.get(" ".join(words[i:i + n]))
                if t:
                    hit = (t, n)
                    break
            if hit:
                prev = words[max(0, i - 3):i]
                if not (_NEG & set(prev)):
                    found.add(hit[0])
                i += hit[1]
            else:
                i += 1
        if found:
            out[d] = sorted(found)
    return out

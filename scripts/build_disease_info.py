"""Build data/disease_info.pkl: descriptions, synonyms and GeneReviews links for every disease. Run:
  py scripts/build_disease_info.py [--kb data/knowledge.pkl] [--data data] [--out data/disease_info.pkl]

Inputs (from scripts/download_disease_info.py):
  mondo.obo                                MONDO (CC BY 4.0): definitions + OMIM/Orphanet xrefs
  GRshortname_NBKid_genesymbol_dzname.txt  GeneReviews: gene symbol -> chapter
"""
import argparse
import os
import pickle
import re
import sys
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from twentygenes.diseaseinfo import FORMAT_VERSION, GENEREVIEWS_URL  # noqa: E402
from twentygenes.knowledge import Knowledge  # noqa: E402

PREFIX = {"Orphanet": "ORPHA", "ORPHA": "ORPHA", "OMIM": "OMIM", "DECIPHER": "DECIPHER"}
DEF_RE = re.compile(r'^"(.*)"\s*\[(.*)\]')
SYN_RE = re.compile(r'^"(.*)"\s+(EXACT|RELATED|BROAD|NARROW)')
# MONDO grouping classes -> knowledge-base inheritance codes ('mitochondrial disease' is left out:
# it also covers nuclear-gene disorders, so it does not mean maternal inheritance)
MONDO_INHERITANCE = {"MONDO:0000426": "AD", "MONDO:0006025": "AR", "MONDO:0000425": "XL",
                     "MONDO:0020604": "XLD", "MONDO:0020605": "XLR", "MONDO:0000428": "YL"}


def parse_mondo(path):
    """Yield one dict per non-obsolete MONDO term: id, name, definition, refs, synonyms, xrefs."""
    version, cur = "", None
    with open(path, encoding="utf-8") as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if line.startswith("data-version:"):
                version = line.split(":", 1)[1].strip()
            if line.startswith("["):
                if cur and cur["id"].startswith("MONDO:") and not cur["obsolete"]:
                    yield cur
                cur = {"id": "", "name": "", "definition": "", "refs": [], "synonyms": [], "parents": [],
                       "xrefs": {}, "obsolete": False, "version": version} if line == "[Term]" else None
                continue
            if cur is None or ": " not in line:
                continue
            key, _, val = line.partition(": ")
            if key == "id":
                cur["id"] = val.strip()
            elif key == "name":
                cur["name"] = val.strip()
            elif key == "is_a":
                cur["parents"].append(val.split()[0])
            elif key == "is_obsolete":
                cur["obsolete"] = val.strip() == "true"
            elif key == "def":
                m = DEF_RE.match(val)
                if m:
                    cur["definition"] = m.group(1).replace('\\"', '"')
                    cur["refs"] = [r.strip() for r in m.group(2).split(",") if r.strip()]
            elif key == "synonym":
                m = SYN_RE.match(val)
                if m and m.group(2) == "EXACT" and "ABBREVIATION" not in val:
                    cur["synonyms"].append(m.group(1).replace('\\"', '"'))
            elif key == "xref":
                ident = val.split()[0]
                exact = "MONDO:equivalentTo" in val
                cur["xrefs"][ident] = cur["xrefs"].get(ident, False) or exact
            elif key == "property_value" and val.startswith("skos:exactMatch "):
                ident = val.split()[1]
                cur["xrefs"][ident] = True
    if cur and cur["id"].startswith("MONDO:") and not cur["obsolete"]:
        yield cur


def mondo_inheritance(term_id, parents, cache):
    """Inheritance codes implied by is_a ancestors such as 'autosomal recessive disease'."""
    if term_id in cache:
        return cache[term_id]
    cache[term_id] = set()          # guards against cycles
    modes = {MONDO_INHERITANCE[term_id]} if term_id in MONDO_INHERITANCE else set()
    for p in parents.get(term_id, ()):
        modes |= mondo_inheritance(p, parents, cache)
    cache[term_id] = modes
    return modes


def kb_id(xref):
    """'Orphanet:558' -> 'ORPHA:558', 'OMIM:154700' -> 'OMIM:154700', else None."""
    pre, _, num = xref.partition(":")
    pre = PREFIX.get(pre)
    return f"{pre}:{num}" if pre and num else None


def parse_genereviews(path):
    """gene symbol -> [{'nbk', 'title', 'url'}], one entry per chapter."""
    out = defaultdict(dict)
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("|")
            if len(parts) < 4 or not parts[1].startswith("NBK"):
                continue
            gene, nbk, title = parts[2].strip(), parts[1].strip(), parts[3].strip()
            if not gene or gene.lower() in ("not applicable", "genesymbol", "-"):
                continue
            out[gene].setdefault(nbk, {"nbk": nbk, "title": title, "url": GENEREVIEWS_URL.format(nbk[3:])})
    return {g: list(chapters.values()) for g, chapters in out.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kb", default=os.path.join(ROOT, "data", "knowledge.pkl"))
    ap.add_argument("--data", default=os.path.join(ROOT, "data"))
    ap.add_argument("--out", default=os.path.join(ROOT, "data", "disease_info.pkl"))
    a = ap.parse_args()

    kb = Knowledge.load(a.kb)
    wanted = set(kb.diseases)
    print(f"knowledge base: {len(wanted)} diseases")

    best = {}          # kb disease id -> (exact?, mondo term)
    version, n_terms, parents = "", 0, {}
    for term in parse_mondo(os.path.join(a.data, "mondo.obo")):
        n_terms += 1
        version = term["version"]
        parents[term["id"]] = term["parents"]
        for xref, exact in term["xrefs"].items():
            did = kb_id(xref)
            if did in wanted:
                old = best.get(did)
                # exact/equivalent beats plain xref; among equals, one with a definition wins
                score = (exact, bool(term["definition"]))
                if old is None or score > old[0]:
                    best[did] = (score, term)
    print(f"MONDO {version}: {n_terms} terms")

    diseases, inh_cache = {}, {}
    for did, ((exact, _), t) in best.items():
        modes = mondo_inheritance(t["id"], parents, inh_cache)
        if "XLD" in modes or "XLR" in modes:
            modes = modes - {"XL"}
        diseases[did] = {
            "mondo": t["id"], "mondo_name": t["name"], "definition": t["definition"],
            "def_refs": t["refs"][:5], "synonyms": t["synonyms"][:5], "exact": exact,
            "inheritance": sorted(modes),
        }
    gr = parse_genereviews(os.path.join(a.data, "GRshortname_NBKid_genesymbol_dzname.txt"))

    info = {"format": FORMAT_VERSION, "mondo_version": version, "diseases": diseases, "genereviews": gr}
    with open(a.out, "wb") as fh:
        pickle.dump(info, fh, protocol=pickle.HIGHEST_PROTOCOL)

    # coverage
    n = len(wanted)
    by_pre = defaultdict(lambda: [0, 0, 0])
    for did in wanted:
        pre = did.split(":")[0]
        by_pre[pre][0] += 1
        if did in diseases:
            by_pre[pre][1] += 1
            by_pre[pre][2] += bool(diseases[did]["definition"])
    n_mondo = len(diseases)
    n_def = sum(bool(d["definition"]) for d in diseases.values())
    n_exact = sum(d["exact"] for d in diseases.values())
    print(f"matched to MONDO: {n_mondo}/{n} ({100 * n_mondo / n:.1f}%), {n_exact} exact/equivalent")
    print(f"with a definition: {n_def}/{n} ({100 * n_def / n:.1f}%)")
    no_inh = [d for d in wanted if not kb.inheritance[kb.disease_index[d]]]
    filled = sum(1 for d in no_inh if diseases.get(d, {}).get("inheritance"))
    print(f"inheritance missing in HPO for {len(no_inh)} diseases; MONDO supplies it for {filled}")
    for pre, (tot, m, dfn) in sorted(by_pre.items()):
        print(f"  {pre:9s} {tot:6d} diseases  {m:6d} matched  {dfn:6d} defined")
    kb_genes = set(kb.gene_diseases)
    n_gr = len(kb_genes & set(gr))
    print(f"GeneReviews: {sum(len(v) for v in gr.values())} gene-chapter links, {len(gr)} genes; "
          f"{n_gr}/{len(kb_genes)} knowledge-base genes have a chapter")
    rows_gr = sum(1 for gs in kb.disease_genes if any(g in gr for g in gs))
    print(f"diseases with a GeneReviews chapter via their gene: {rows_gr}/{n}")
    print(f"wrote {a.out} ({os.path.getsize(a.out) / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()

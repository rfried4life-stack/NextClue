"""Offline tests for disease descriptions, the care guide and the trials lookup. Run:
  py tests/test_diseaseinfo.py

Uses a tiny made-up knowledge base (built in a temp folder) and, if data/knowledge.pkl exists,
a few quick checks on the real one. No network access is needed.
"""
import importlib.util
import os
import sys
import tempfile
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from twentygenes import diseaseinfo as di  # noqa: E402
from twentygenes.diseaseinfo import (SYSTEMS, DiseaseInfo, care_guide, describe, fetch_trials,  # noqa: E402
                                  involved_systems, top_features)
from twentygenes.knowledge import Knowledge  # noqa: E402
from twentygenes.ontology import Ontology  # noqa: E402

TERMS = [  # id, name, parent
    ("HP:0000001", "All", None),
    ("HP:0000118", "Phenotypic abnormality", "HP:0000001"),
    ("HP:0000707", "Abnormality of the nervous system", "HP:0000118"),
    ("HP:0012638", "Abnormal nervous system physiology", "HP:0000707"),
    ("HP:0001250", "Seizure", "HP:0012638"),
    ("HP:0007359", "Focal-onset seizure", "HP:0001250"),
    ("HP:0012759", "Neurodevelopmental abnormality", "HP:0012638"),
    ("HP:0001263", "Global developmental delay", "HP:0012759"),
    ("HP:0001626", "Abnormality of the cardiovascular system", "HP:0000118"),
    ("HP:0001638", "Cardiomyopathy", "HP:0001626"),
    ("HP:0000598", "Abnormality of the ear", "HP:0000118"),
    ("HP:0000365", "Hearing impairment", "HP:0000598"),
    ("HP:0000119", "Abnormality of the genitourinary system", "HP:0000118"),
    ("HP:0000079", "Abnormality of the urinary system", "HP:0000119"),
    ("HP:0000077", "Abnormality of the kidney", "HP:0000079"),
    ("HP:0000107", "Renal cyst", "HP:0000077"),
    ("HP:0000478", "Abnormality of the eye", "HP:0000118"),
    ("HP:0000505", "Visual impairment", "HP:0000478"),
    ("HP:0000005", "Mode of inheritance", "HP:0000001"),
    ("HP:0000006", "Autosomal dominant inheritance", "HP:0000005"),
    ("HP:0000007", "Autosomal recessive inheritance", "HP:0000005"),
    ("HP:0001419", "X-linked recessive inheritance", "HP:0000005"),
    ("HP:0001427", "Mitochondrial inheritance", "HP:0000005"),
    ("HP:0003674", "Onset", "HP:0000001"),
    ("HP:0003593", "Infantile onset", "HP:0003674"),
    ("HP:0003581", "Adult onset", "HP:0003674"),
]

# disease, name, gene, mode (or ""), onset, [(term, frequency)]
DISEASES = [
    ("OMIM:200001", "Epilepsy A", "GENEA", "HP:0000006", "HP:0003593",
     [("HP:0007359", "HP:0040281"), ("HP:0001263", "HP:0040280"), ("HP:0000505", "HP:0040283")]),
    ("OMIM:200002", "Cystic kidney B", "GENEB", "HP:0000007", "HP:0003581",
     [("HP:0000107", "HP:0040280"), ("HP:0000365", "HP:0040282")]),
    ("ORPHA:300", "Cardiac X", "GENEC", "HP:0001419", "",
     [("HP:0001638", "HP:0040281")]),
    ("ORPHA:301", "Mito D", "GENED", "HP:0001427", "",
     [("HP:0000365", "HP:0040281"), ("HP:0000505", "HP:0040282")]),
    ("ORPHA:302", "Unknown E", "GENEE", "", "",
     [("HP:0001638", "HP:0040283")]),
]

FAKE_INFO = {
    "format": 1, "mondo_version": "test",
    "diseases": {
        "OMIM:200001": {"mondo": "MONDO:0000001", "mondo_name": "epilepsy A",
                        "definition": "A made-up epilepsy.", "def_refs": ["OMIM:200001", "https://orcid.org/x"],
                        "synonyms": ["Epilepsy A", "EPA syndrome"], "exact": True, "inheritance": ["AD"]},
        "ORPHA:302": {"mondo": "MONDO:0000002", "mondo_name": "unknown E", "definition": "",
                      "def_refs": [], "synonyms": [], "exact": True, "inheritance": ["AR"]},
    },
    "genereviews": {"GENEA": [{"nbk": "NBK1", "title": "GENEA Disorders",
                               "url": "https://www.ncbi.nlm.nih.gov/books/NBK1/"}]},
}


def build_kb(folder):
    with open(os.path.join(folder, "hp.obo"), "w", encoding="utf-8") as fh:
        fh.write("format-version: 1.2\n\n")
        for tid, name, parent in TERMS:
            fh.write(f"[Term]\nid: {tid}\nname: {name}\n" + (f"is_a: {parent} ! p\n" if parent else "") + "\n")
    with open(os.path.join(folder, "phenotype.hpoa"), "w", encoding="utf-8") as fh:
        fh.write("database_id\tdisease_name\tqualifier\thpo_id\treference\tevidence\tonset\tfrequency\t"
                 "sex\tmodifier\taspect\tbiocuration\n")
        for did, name, _, mode, onset, anns in DISEASES:
            if mode:
                fh.write(f"{did}\t{name}\t\t{mode}\tPMID:1\tTAS\t\t\t\t\tI\tx\n")
            if onset:
                fh.write(f"{did}\t{name}\t\t{onset}\tPMID:1\tTAS\t\t\t\t\tC\tx\n")
            for t, f in anns:
                fh.write(f"{did}\t{name}\t\t{t}\tPMID:1\tPCS\t\t{f}\t\t\tP\tx\n")
    with open(os.path.join(folder, "genes_to_disease.txt"), "w", encoding="utf-8") as fh:
        fh.write("ncbi_gene_id\tgene_symbol\tassociation_type\tdisease_id\tsource\n")
        for i, (did, _, gene, *_rest) in enumerate(DISEASES):
            fh.write(f"NCBIGene:{i}\t{gene}\tMENDELIAN\t{did}\tx\n")
    return Knowledge.build(*(os.path.join(folder, f) for f in ("hp.obo", "phenotype.hpoa", "genes_to_disease.txt")))


def test_load_missing():
    info = DiseaseInfo.load(os.path.join(tempfile.gettempdir(), "no_such_disease_info.pkl"))
    assert info.diseases == {} and info.chapters("GENEA") == [] and info.get("OMIM:1") is None


def test_describe(kb, info):
    d = describe(kb, kb.disease_index["OMIM:200001"], gene="GENEA", info=info)
    assert d["description"]["text"] == "A made-up epilepsy." and not d["description"]["auto"]
    assert "CC BY 4.0" in d["description"]["source"] and "OMIM:200001" in d["description"]["source"]
    assert "orcid" not in d["description"]["source"]
    assert d["synonyms"] == ["EPA syndrome"], d["synonyms"]          # own name dropped
    urls = {x["label"]: x["url"] for x in d["links"]}
    assert urls["OMIM"] == "https://omim.org/entry/200001"
    assert urls["MONDO / Monarch"] == "https://monarchinitiative.org/MONDO:0000001"
    assert urls["GeneReviews: GENEA Disorders"] == "https://www.ncbi.nlm.nih.gov/books/NBK1/"
    assert urls["MedlinePlus Genetics"] == "https://medlineplus.gov/search/?query=Epilepsy%20A"
    assert urls["ClinicalTrials.gov"].startswith("https://clinicaltrials.gov/search?cond=Epilepsy%20A")
    assert d["inheritance"] == ["autosomal dominant"] and d["onset"] == "infantile onset"

    # no MONDO definition -> auto summary from HPO annotations
    d2 = describe(kb, kb.disease_index["OMIM:200002"], info=info)
    desc = d2["description"]
    assert desc["auto"] and desc["label"] == "Auto-generated from HPO annotations", desc
    assert "autosomal recessive" in desc["text"] and "adult" in desc["text"]
    assert "renal cyst (always)" in desc["text"] and "hearing impairment (frequent)" in desc["text"], desc
    assert d2["mondo"] is None
    urls = {x["label"]: x["url"] for x in describe(kb, kb.disease_index["ORPHA:300"], info=info)["links"]}
    assert urls["Orphanet"] == "https://www.orpha.net/en/disease/detail/300"
    # MONDO fills in inheritance that HPO lacks
    d3 = describe(kb, kb.disease_index["ORPHA:302"], info=info)
    assert d3["inheritance"] == ["autosomal recessive"] and d3["inheritance_source"] == "MONDO"
    # works with an empty DiseaseInfo too
    assert describe(kb, 0, info=DiseaseInfo())["description"]["auto"]


def test_top_features(kb):
    feats = top_features(kb, kb.disease_index["OMIM:200001"])
    names = [f["name"] for f in feats]
    # occasional (0.17) visual impairment is left out; GDD (always) comes before focal seizure (0.9)
    assert names == ["Global developmental delay", "Focal-onset seizure"], names


def test_systems(kb):
    hp = Ontology.from_obo(os.path.join(ROOT, "data", "hp.obo")) if os.path.exists(
        os.path.join(ROOT, "data", "hp.obo")) else None
    if hp is not None:   # every id in the mapping is a real, current HPO phenotype term
        for terms, label, _ in SYSTEMS:
            for t in terms:
                assert t in hp.parents and hp.canonical(t) == t and hp.is_phenotype(t), (t, label)
                assert hp.name(t).startswith(("Abnormality", "Abnormal", "Seizure", "Growth", "Neoplasm",
                                              "Atypical", "Neurodevelopmental")), (t, hp.name(t))
    got = {s["system"] for s in involved_systems(kb, kb.disease_index["OMIM:200001"])}
    assert got == {"Nervous system", "Seizures", "Development and behavior"}, got   # eye is only 0.17
    got = {s["system"] for s in involved_systems(kb, kb.disease_index["OMIM:200002"])}
    assert got == {"Kidney and urinary tract", "Ear and hearing"}, got
    got = {s["system"] for s in involved_systems(kb, kb.disease_index["ORPHA:300"])}
    assert got == {"Heart and blood vessels"}, got
    ev = " ".join(care_guide(kb, kb.disease_index["OMIM:200001"], info=DiseaseInfo())["evaluations"])
    assert "EEG" in ev and "MRI" in ev and "speech therapy" in ev and "echocardiogram" not in ev


def test_care_guide(kb, info):
    sections = ("confirm", "evaluations", "counseling", "therapy_approaches", "disclaimer")
    by = {}
    for did, *_ in DISEASES:
        g = care_guide(kb, kb.disease_index[did], gene=None, info=info)
        assert g["section_order"] == list(sections)
        for s in sections:
            assert g[s] and all(isinstance(x, str) and x for x in g[s]), (did, s)
        by[did] = g
    c = " ".join(by["OMIM:200001"]["counseling"])
    assert "50%" in c and "de novo" in c and "25%" not in c
    c = " ".join(by["OMIM:200002"]["counseling"])
    assert "25%" in c and "carrier" in c and "50% chance of inheriting" not in c
    assert "Autosomal recessive" in " ".join(by["ORPHA:302"]["counseling"])          # via MONDO
    c = " ".join(by["ORPHA:300"]["counseling"])
    assert "X-linked" in c and "sons" in c
    assert "mother" in " ".join(by["ORPHA:301"]["counseling"])
    assert "replace or restore" in " ".join(by["OMIM:200002"]["therapy_approaches"])
    assert "harmful protein" in " ".join(by["OMIM:200001"]["therapy_approaches"])
    assert "mitochondrial" in " ".join(by["ORPHA:301"]["therapy_approaches"])
    for g in by.values():
        t = " ".join(g["therapy_approaches"])
        assert "GeneReviews" in t and "not a statement" in t
        assert "not medical advice" in " ".join(g["disclaimer"])
        assert "CLIA" in g["confirm"][0] and "geneticist" in " ".join(g["confirm"])
    g = care_guide(kb, kb.disease_index["OMIM:200001"], gene="GENEA", info=info)
    assert "GENEA variant" in g["confirm"][0] and g["genereviews"][0]["nbk"] == "NBK1"


def test_trials_offline():
    di._TRIAL_CACHE.clear()
    t0 = time.time()
    r = fetch_trials("Dravet syndrome", gene="SCN1A", timeout=2, api_url="http://127.0.0.1:9/api/v2/studies")
    assert r["ok"] is False and r["trials"] == [] and r["error"], r
    assert r["search_url"] == "https://clinicaltrials.gov/search?cond=Dravet%20syndrome&term=SCN1A"
    assert time.time() - t0 < 10
    assert fetch_trials("")["ok"] is False

    # canned API response: parsing, status ordering, gene fallback, cache
    calls = []

    def fake(api_url, condition, gene, page, timeout, statuses=None):
        calls.append(gene)
        if gene:
            return {"studies": []}
        mk = lambda nct, st, ph, it, cs: {"protocolSection": {  # noqa: E731
            "identificationModule": {"nctId": nct, "briefTitle": f"Study {nct}"},
            "statusModule": {"overallStatus": st}, "designModule": {"phases": ph} if ph else {},
            "armsInterventionsModule": {"interventions": [{"type": x} for x in it]},
            "conditionsModule": {"conditions": ["X"]},
            "contactsLocationsModule": {"locations": [{"country": c} for c in cs]}}}
        return {"totalCount": 3, "studies": [
            mk("NCT1", "COMPLETED", ["PHASE2"], ["DRUG"], ["France"]),
            mk("NCT2", "RECRUITING", ["PHASE1", "PHASE2"], ["GENETIC", "GENETIC"], ["US", "US", "Japan"]),
            mk("NCT3", "UNKNOWN", None, [], [])]}

    real = di._query_trials
    di._query_trials = fake
    try:
        r = fetch_trials("Made-up disease", gene="GENEZ", max_results=2)
        assert r["ok"] and not r["gene_used"] and calls == ["GENEZ", "GENEZ", None, None], (r, calls)
        assert [t["nct_id"] for t in r["trials"]] == ["NCT2", "NCT1"], r["trials"]
        t = r["trials"][0]
        assert t["intervention_types"] == ["GENETIC"] and t["countries"] == ["US", "Japan"]
        assert t["phases"] == ["PHASE1", "PHASE2"] and t["url"] == "https://clinicaltrials.gov/study/NCT2"
        assert r["total"] == 3 and r["search_url"] == "https://clinicaltrials.gov/search?cond=Made-up%20disease"
        fetch_trials("Made-up disease", gene="GENEZ", max_results=2)
        assert len(calls) == 4, "second call should come from the cache"
    finally:
        di._query_trials = real
        di._TRIAL_CACHE.clear()


def test_real_kb():
    """Quick checks on the real knowledge base, if it has been built."""
    kbp = os.path.join(ROOT, "data", "knowledge.pkl")
    if not os.path.exists(kbp):
        print("    (skipped: no data/knowledge.pkl)")
        return
    kb = Knowledge.load(kbp)
    info = DiseaseInfo.load()
    for did in ("OMIM:607208", "ORPHA:586"):
        if did not in kb.disease_index:
            continue
        row = kb.disease_index[did]
        d = describe(kb, row, info=info)
        assert d["description"]["text"] and d["links"]
        g = care_guide(kb, row, info=info)
        assert g["evaluations"] and g["counseling"]
    # a few hundred random rows never crash
    for row in range(0, len(kb.diseases), 50):
        describe(kb, row, info=info)
        care_guide(kb, row, info=info)


if __name__ == "__main__":
    t0 = time.time()
    test_load_missing()
    with tempfile.TemporaryDirectory() as tmp:
        kb = build_kb(tmp)
    info = DiseaseInfo(FAKE_INFO)
    for fn, args in ((test_describe, (kb, info)), (test_top_features, (kb,)), (test_systems, (kb,)),
                     (test_care_guide, (kb, info)), (test_trials_offline, ()), (test_real_kb, ())):
        fn(*args)
        print(f"ok  {fn.__name__}")
    # the build script's MONDO / GeneReviews parsers on a tiny made-up file
    spec = importlib.util.spec_from_file_location("bdi", os.path.join(ROOT, "scripts", "build_disease_info.py"))
    bdi = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(bdi)
    with tempfile.TemporaryDirectory() as tmp:
        p = os.path.join(tmp, "m.obo")
        with open(p, "w", encoding="utf-8") as fh:
            fh.write('data-version: test\n\n[Term]\nid: MONDO:1\nname: thing\n'
                     'def: "A \\"quoted\\" thing." [OMIM:200001, PMID:1]\n'
                     'synonym: "thing syndrome" EXACT []\nsynonym: "TS" EXACT ABBREVIATION []\n'
                     'xref: OMIM:200001 {source="MONDO:equivalentTo"}\nxref: Orphanet:9 {source="MONDO:relatedTo"}\n'
                     'is_a: MONDO:0006025 ! autosomal recessive disease\n\n'
                     '[Term]\nid: MONDO:2\nname: old\nis_obsolete: true\nxref: OMIM:5\n')
        terms = list(bdi.parse_mondo(p))
        assert len(terms) == 1 and terms[0]["definition"] == 'A "quoted" thing.', terms
        assert terms[0]["synonyms"] == ["thing syndrome"] and terms[0]["refs"] == ["OMIM:200001", "PMID:1"]
        assert terms[0]["xrefs"] == {"OMIM:200001": True, "Orphanet:9": False}
        assert bdi.kb_id("Orphanet:9") == "ORPHA:9" and bdi.kb_id("UMLS:C1") is None
        assert bdi.mondo_inheritance("MONDO:1", {"MONDO:1": ["MONDO:0006025"]}, {}) == {"AR"}
        g = os.path.join(tmp, "gr.txt")
        with open(g, "w", encoding="utf-8") as fh:
            fh.write("GR_shortname|NBK_id|genesymbol|disease_name\nscn1a|NBK1318|SCN1A|SCN1A Seizure Disorders\n"
                     "x|NBK9|Not applicable|Something\n")
        gr = bdi.parse_genereviews(g)
        assert gr == {"SCN1A": [{"nbk": "NBK1318", "title": "SCN1A Seizure Disorders",
                                 "url": "https://www.ncbi.nlm.nih.gov/books/NBK1318/"}]}, gr
    print("ok  build parsers")
    print(f"\nALL TESTS PASSED ({time.time() - t0:.1f} s)")

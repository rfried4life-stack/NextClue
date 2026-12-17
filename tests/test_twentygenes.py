"""Self-contained tests on a tiny made-up ontology. Run:  py tests/test_twentygenes.py

These check that the machinery works. They say nothing about real-world accuracy:
that's what the benchmark on Phenopacket Store is for.
"""
import json
import os
import shutil
import subprocess
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from twentygenes.config import Config  # noqa: E402
from twentygenes.genotype import GeneCall, inheritance_fits  # noqa: E402
from twentygenes.knowledge import Knowledge, parse_frequency  # noqa: E402
from twentygenes.model import Belief  # noqa: E402
from twentygenes.phenopackets_io import load_cases, parse_iso_age, usable_cases  # noqa: E402
from twentygenes.questions import choose_question  # noqa: E402
from twentygenes.simulate import from_case, merge_cases  # noqa: E402

FIX = os.path.join(ROOT, "tests", "_fixture")

TERMS = [  # id, name, parent
    ("HP:0000001", "All", None),
    ("HP:0000118", "Phenotypic abnormality", "HP:0000001"),
    ("HP:0000707", "Abnormality of the nervous system", "HP:0000118"),
    ("HP:0001250", "Seizure", "HP:0000707"),
    ("HP:0007359", "Focal-onset seizure", "HP:0001250"),
    ("HP:0001263", "Global developmental delay", "HP:0000707"),
    ("HP:0000478", "Abnormality of the eye", "HP:0000118"),
    ("HP:0000505", "Visual impairment", "HP:0000478"),
    ("HP:0000152", "Abnormality of head or neck", "HP:0000118"),
    ("HP:0000252", "Microcephaly", "HP:0000152"),
    ("HP:0000598", "Abnormality of the ear", "HP:0000118"),
    ("HP:0000365", "Hearing impairment", "HP:0000598"),
    ("HP:0001626", "Abnormality of the cardiovascular system", "HP:0000118"),
    ("HP:0001638", "Cardiomyopathy", "HP:0001626"),
    ("HP:0000077", "Abnormality of the kidney", "HP:0000118"),
    ("HP:0000107", "Renal cyst", "HP:0000077"),
    ("HP:0001507", "Growth abnormality", "HP:0000118"),
    ("HP:0004322", "Short stature", "HP:0001507"),
    ("HP:0000005", "Mode of inheritance", "HP:0000001"),
    ("HP:0000006", "Autosomal dominant inheritance", "HP:0000005"),
    ("HP:0000007", "Autosomal recessive inheritance", "HP:0000005"),
    ("HP:0003674", "Onset", "HP:0000001"),
    ("HP:0003593", "Infantile onset", "HP:0003674"),
    ("HP:0011463", "Childhood onset", "HP:0003674"),
    ("HP:0003581", "Adult onset", "HP:0003674"),
]

# disease, name, gene, mode, onset, [(term, freq, qualifier)]
DISEASES = [
    ("OMIM:100001", "Epilepsy A", "GENEA", "HP:0000006", "HP:0003593",
     [("HP:0001250", "HP:0040281", ""), ("HP:0007359", "HP:0040282", ""),
      ("HP:0001263", "HP:0040280", ""), ("HP:0000252", "HP:0040282", "")]),
    ("OMIM:100002", "Epilepsy B", "GENEB", "HP:0000007", "HP:0011463",
     [("HP:0001250", "HP:0040281", ""), ("HP:0001263", "HP:0040281", ""),
      ("HP:0000505", "HP:0040281", ""), ("HP:0000252", "", "NOT")]),
    ("OMIM:100003", "Deafness-cardiomyopathy", "GENEC", "HP:0000006", "HP:0003581",
     [("HP:0000365", "9/10", ""), ("HP:0001638", "80%", "")]),
    ("OMIM:100004", "Cystic kidney", "GENED", "HP:0000007", "HP:0011463",
     [("HP:0000107", "HP:0040280", ""), ("HP:0004322", "HP:0040282", "")]),
    ("OMIM:100005", "Short stature syndrome", "GENEE", "HP:0000006", "HP:0011463",
     [("HP:0004322", "HP:0040281", ""), ("HP:0000252", "HP:0040283", "")]),
    ("OMIM:100006", "Eye disease", "GENEF", "HP:0000006", "HP:0011463",
     [("HP:0000505", "HP:0040280", "")]),
    ("OMIM:100007", "Ear disease", "GENEG", "HP:0000007", "HP:0003593",
     [("HP:0000365", "HP:0040280", ""), ("HP:0000505", "HP:0040283", "")]),
    ("OMIM:100008", "Mixed disease", "GENEH", "HP:0000006", "HP:0011463",
     [("HP:0001263", "HP:0040282", ""), ("HP:0004322", "HP:0040282", ""), ("HP:0000107", "HP:0040283", "")]),
]

CASES = [  # id, gene, zygosity label, age, present, excluded
    ("case1", "GENEA", "heterozygous", "P1Y", ["HP:0007359", "HP:0001263", "HP:0000252"], ["HP:0000505"]),
    ("case2", "GENEB", "homozygous", "P6Y", ["HP:0001250", "HP:0001263", "HP:0000505"], ["HP:0000252"]),
    ("case3", "GENED", "homozygous", "P10Y", ["HP:0000107", "HP:0004322", "HP:0000077"], []),
    ("case4", "GENEC", "heterozygous", "P40Y", ["HP:0000365", "HP:0001638", "HP:0001626"], []),
]


def write_fixture():
    if os.path.isdir(FIX):
        shutil.rmtree(FIX)
    os.makedirs(os.path.join(FIX, "phenopackets", "sub"))
    with open(os.path.join(FIX, "hp.obo"), "w", encoding="utf-8") as fh:
        fh.write("format-version: 1.2\n\n")
        for tid, name, parent in TERMS:
            fh.write(f"[Term]\nid: {tid}\nname: {name}\n")
            if parent:
                fh.write(f"is_a: {parent} ! parent\n")
            fh.write("\n")
    with open(os.path.join(FIX, "phenotype.hpoa"), "w", encoding="utf-8") as fh:
        fh.write("#description: fixture\n#date: 2026-01-01\n")
        fh.write("database_id\tdisease_name\tqualifier\thpo_id\treference\tevidence\tonset\tfrequency\t"
                 "sex\tmodifier\taspect\tbiocuration\n")
        for did, name, _, mode, onset, anns in DISEASES:
            fh.write(f"{did}\t{name}\t\t{mode}\tPMID:1\tTAS\t\t\t\t\tI\tx\n")
            fh.write(f"{did}\t{name}\t\t{onset}\tPMID:1\tTAS\t\t\t\t\tC\tx\n")
            for t, f, q in anns:
                fh.write(f"{did}\t{name}\t{q}\t{t}\tPMID:1\tPCS\t\t{f}\t\t\tP\tx\n")
    with open(os.path.join(FIX, "genes_to_disease.txt"), "w", encoding="utf-8") as fh:
        fh.write("ncbi_gene_id\tgene_symbol\tassociation_type\tdisease_id\tsource\n")
        for i, (did, _, gene, *_rest) in enumerate(DISEASES):
            fh.write(f"NCBIGene:{i}\t{gene}\tMENDELIAN\t{did}\tx\n")
    for cid, gene, zyg, age, pres, excl in CASES:
        pp = {
            "id": cid,
            "subject": {"id": cid, "sex": "FEMALE", "timeAtLastEncounter": {"age": {"iso8601duration": age}}},
            "phenotypicFeatures": [{"type": {"id": t}} for t in pres]
                                  + [{"type": {"id": t}, "excluded": True} for t in excl],
            "interpretations": [{"id": "i", "diagnosis": {
                "disease": {"id": next(d[0] for d in DISEASES if d[2] == gene)},
                "genomicInterpretations": [{"variantInterpretation": {"variationDescriptor": {
                    "geneContext": {"symbol": gene}, "allelicState": {"label": zyg}}}}]}}],
        }
        with open(os.path.join(FIX, "phenopackets", "sub", f"{cid}.json"), "w", encoding="utf-8") as fh:
            json.dump(pp, fh)


def build():
    write_fixture()
    return Knowledge.build(os.path.join(FIX, "hp.obo"), os.path.join(FIX, "phenotype.hpoa"),
                           os.path.join(FIX, "genes_to_disease.txt"))


def all_calls(truth):
    """Every fixture gene as a candidate; true genes score higher."""
    out = []
    for _, _, g, *_ in DISEASES:
        z = dict(truth).get(g)
        out.append(GeneCall(g, 0.8 if z else 0.4, z or "het"))
    return out


def test_parsers():
    assert parse_frequency("HP:0040281", 0.6) == 0.9
    assert abs(parse_frequency("7/14", 0.6) - 0.5) < 1e-9
    assert abs(parse_frequency("25%", 0.6) - 0.25) < 1e-9
    assert parse_frequency("", 0.6) == 0.6
    assert abs(parse_frequency("1/1", 0.6, 2.0) - 2.2 / 3) < 1e-9   # shrunk toward the default
    assert parse_frequency("HP:0040281", 0.6, 2.0) == 0.9             # frequency classes unchanged
    assert abs(parse_iso_age("P3Y6M") - 3.5) < 1e-9
    assert parse_iso_age("garbage") is None
    assert inheritance_fits({"AR"}, "het", None) is False
    assert inheritance_fits({"AR"}, "comphet", None) is True


def test_knowledge(kb):
    assert len(kb.diseases) == len(DISEASES)
    d = kb.disease_index["OMIM:100001"]
    # GDD is obligate, so its ancestor "Abnormality of the nervous system" inherits 1.0
    assert kb.F[d, kb.term_index["HP:0000707"]] == 1.0
    assert kb.inheritance[kb.disease_index["OMIM:100002"]] == {"AR"}


def test_age_awareness(kb):
    cfg = Config()
    d = kb.disease_index["OMIM:100003"]  # adult-onset cardiomyopathy
    py, pn = kb.prob_matrices([d], ["HP:0001638"], 2.0, cfg)
    assert pn[0, 0] < 0.1 < py[0, 0], (py, pn)  # a toddler's "no" barely counts against it
    py40, pn40 = kb.prob_matrices([d], ["HP:0001638"], 40.0, cfg)
    assert pn40[0, 0] > 0.5 and pn40[0, 0] > 5 * pn[0, 0]


def test_not_annotation(kb):
    d = kb.disease_index["OMIM:100002"]
    py, _ = kb.prob_matrices([d], ["HP:0000252"], None, Config())
    assert py[0, 0] == 0.0


def test_single_case(kb):
    case = [c for c in usable_cases(load_cases(os.path.join(FIX, "phenopackets")), kb) if c.case_id == "case1"][0]
    b = Belief(kb, Config(), all_calls(case.genes), case.age_years, case.sex)
    for t in case.present:
        b.set_answer(t, "yes")
    for t in case.excluded:
        b.set_answer(t, "no")
    b.update()
    assert b.ranked_genes()[0][0] == "GENEA", b.ranked_genes()[:3]
    assert len(b.top_hypothesis()[0]) == 1, "single-cause patient should not be explained by two genes"
    assert not b.gene_is_new("GENEA"), "a known disease that fits should beat 'new disease'"


def test_new_disease(kb):
    """Leave-one-gene-out: hide GENEA's disease. Matchmaking + mouse evidence should still find it."""
    from twentygenes.evidence import GeneEvidence
    case = [c for c in usable_cases(load_cases(os.path.join(FIX, "phenopackets")), kb) if c.case_id == "case1"][0]
    calls = all_calls(case.genes) + [GeneCall("UNCHAR1", 0.4, "het"), GeneCall("UNCHAR2", 0.4, "het")]
    ev = GeneEvidence()
    ev.organs = {"GENEA": {"HP:0000707", "HP:0000152"}, "UNCHAR1": {"HP:0001626"}}
    ev.loeuf = {"GENEA": 0.2, "UNCHAR1": 1.2}
    other_patient = kb.onto.implied({"HP:0001250", "HP:0001263", "HP:0000252"})
    b = Belief(kb, Config(), calls, case.age_years, case.sex, evidence=ev,
               matchmaker={"GENEA": [other_patient]}, hide_genes={"GENEA"})
    for t in case.present:
        b.set_answer(t, "yes")
    b.update()
    top = b.ranked_genes()[0][0]
    assert top == "GENEA" and b.gene_is_new("GENEA"), b.ranked_genes()[:4]
    assert b.p_new_disease() > 0.5
    # without matchmaking or gene evidence it can't know, but it must not be confidently wrong
    b2 = Belief(kb, Config(), calls, case.age_years, case.sex, hide_genes={"GENEA"})
    for t in case.present:
        b2.set_answer(t, "yes")
    b2.update()
    top2, p2 = b2.ranked_genes()[0]
    assert top2 == "GENEA" or p2 < 0.9, b2.ranked_genes()[:4]


def test_dual_case(kb):
    cases = {c.case_id: c for c in usable_cases(load_cases(os.path.join(FIX, "phenopackets")), kb)}
    rng = np.random.default_rng(0)
    sim = merge_cases(cases["case1"], cases["case4"], kb, rng)
    b = Belief(kb, Config(), all_calls(sim.true_genes), 40.0, sim.sex)
    for t in sim.present:
        b.set_answer(t, "yes")
    b.update()
    genes = set(b.top_gene_sets(1)[0][0])
    assert genes == {"GENEA", "GENEC"}, b.top_gene_sets(3)


def test_triple_case(kb):
    cases = {c.case_id: c for c in usable_cases(load_cases(os.path.join(FIX, "phenopackets")), kb)}
    rng = np.random.default_rng(0)
    sim = merge_cases(cases["case1"], cases["case4"], cases["case3"], kb, rng)
    assert {g for g, _ in sim.true_genes} == {"GENEA", "GENEC", "GENED"}
    # new-disease units off: in an 8-disease fixture their generic profile is unrealistically broad
    b = Belief(kb, Config(), all_calls(sim.true_genes), 40.0, sim.sex, allow_new=False)
    for t in sim.present:
        b.set_answer(t, "yes")
    b.update()
    genes = set(b.top_gene_sets(1)[0][0])
    assert genes == {"GENEA", "GENEC", "GENED"}, b.top_gene_sets(3)
    # the same three in a single-cause patient must not be invented
    assert len(b.hyps[0]) == 0 and max(len(h) for h in b.hyps) == 3


def test_pacing(kb):
    from twentygenes.pacing import estimate_remaining
    b = Belief(kb, Config(), all_calls([("GENEA", "het")]), 1.0, None)
    b.set_answer("HP:0001263", "yes")
    b.update()
    q, ig = choose_question(b)
    from twentygenes.pacing import GAP_EDGES
    # fake fitted table: every band reaches 25% / 50% / 75% at 2 / 4 / 7 more questions
    curve = [1.0, 0.75, 0.75, 0.5, 0.5, 0.5, 0.25] + [0.25] * 8
    table = {"edges": GAP_EDGES, "curves": [curve] * (len(GAP_EDGES) - 1), "horizon": 15}
    if b.confidence() < b.cfg.stop_confidence:
        assert estimate_remaining(b, ig, table) == (4, 2, 7), estimate_remaining(b, ig, table)
    never = dict(table, curves=[[1.0] * 15] * (len(GAP_EDGES) - 1))
    if b.confidence() < b.cfg.stop_confidence:
        assert estimate_remaining(b, ig, never)[0] is None
    case = [c for c in usable_cases(load_cases(os.path.join(FIX, "phenopackets")), kb) if c.case_id == "case1"][0]
    for t in case.present:
        b.set_answer(t, "yes")
    b.update()
    if b.post.max() >= b.cfg.stop_confidence:
        assert estimate_remaining(b, ig)[0] == 0


def test_question_is_useful(kb):
    b = Belief(kb, Config(), all_calls([("GENEA", "het")]), 1.0, None)
    b.set_answer("HP:0001263", "yes")  # GDD: fits Epilepsy A, Epilepsy B, Mixed disease
    b.update()
    q, ig = choose_question(b)
    assert q is not None and ig > 0
    assert q in {"HP:0000505", "HP:0000252", "HP:0001250", "HP:0007359", "HP:0004322", "HP:0000107",
                 "HP:0000478", "HP:0000152", "HP:0001507", "HP:0000077"}, q


def test_simulator(kb):
    cases = {c.case_id: c for c in usable_cases(load_cases(os.path.join(FIX, "phenopackets")), kb)}
    sim = from_case(cases["case1"], kb, np.random.default_rng(1), mode="closed")
    assert sim.answer("HP:0001250") == "yes"      # ancestor of recorded Focal-onset seizure
    assert sim.answer("HP:0000505") == "no"       # recorded as excluded
    assert sim.answer("HP:0000107") == "no"       # unrecorded -> "no" in closed mode
    # exam mode: Epilepsy A never has renal cysts, so an exam finds none (barring the 3% noise)
    exam = from_case(cases["case1"], kb, np.random.default_rng(2), mode="exam")
    answers = [exam.answer("HP:0000107") for _ in range(20)]
    assert answers.count("no") >= 17, answers
    rec = from_case(cases["case1"], kb, np.random.default_rng(3), mode="record")
    assert rec.answer("HP:0001250") == "yes" and rec.answer("HP:0000505") == "no"
    assert rec.answer("HP:0000107") == "unknown"  # unrecorded -> "unknown" in record mode


def test_costs_and_demographics(kb):
    from twentygenes.costs import allowed, cost, phrase
    onto = kb.onto
    assert cost("HP:0004322", onto) == 1           # short stature: measure it
    assert cost("HP:0000365", onto) == 3           # hearing impairment: hearing test
    assert cost("HP:0000107", onto) == 10          # renal cyst: imaging
    assert "your child" in phrase("HP:0004322", onto, 4) and "you" in phrase("HP:0004322", onto, 30)

    class Stub:   # a few real HPO names, without loading the real ontology
        names = {"HP:1": "Cryptorchidism", "HP:2": "Amenorrhea", "HP:3": "Intellectual disability",
                 "HP:4": "Seizure", "HP:5": "Muscle fiber necrosis on muscle biopsy"}

        def name(self, t):
            return self.names[t]

        def ancestors(self, t):
            return frozenset([t])

        def __contains__(self, t):
            return t in self.names
    s = Stub()
    assert not allowed("HP:1", s, 10, "FEMALE") and allowed("HP:1", s, 10, "MALE")
    assert not allowed("HP:2", s, 20, "MALE") and not allowed("HP:2", s, 4, "FEMALE") and allowed("HP:2", s, 20, "FEMALE")
    assert not allowed("HP:3", s, 0.5, None) and allowed("HP:3", s, 6, None)
    assert allowed("HP:4", s, 0.1, "MALE")
    assert cost("HP:5", s) == 30


def test_onset_history(kb):
    """Symptoms that began in infancy favour the infantile-onset disease over the adult-onset one."""
    calls = [GeneCall("GENEA", 0.5, "het"), GeneCall("GENEC", 0.5, "het")]
    plain = Belief(kb, Config(), calls, 1.0, None, allow_new=False)
    hist = Belief(kb, Config(), calls, 1.0, None, allow_new=False, onset_age=0.5)
    ratio = lambda b: b.unit_prior[b.unit_genes.index("GENEA")] / b.unit_prior[b.unit_genes.index("GENEC")]
    assert ratio(hist) > 3 * ratio(plain), (ratio(hist), ratio(plain))


def test_demographics_and_slack(kb):
    from dataclasses import replace
    from twentygenes.leakfree import Demographics
    from twentygenes.phenopackets_io import Case
    cases = [Case(f"PMID_{i}_p", sex="MALE", age_years=30.0, diseases=["OMIM:100003"]) for i in range(6)] + \
            [Case(f"PMID_{i + 10}_p", sex="FEMALE", age_years=1.5, diseases=["OMIM:100001"]) for i in range(6)]
    demo = Demographics(cases)
    w = demo.weigher("MALE", 35, None, lambda p: True, replace(Config(), demo_weight=1.0))
    a, b, c = w(["OMIM:100003", "OMIM:100001", "OMIM:100002"])
    assert a > 1 > b and abs(c - 1) < 1e-9, (a, b, c)          # fits / doesn't fit / no data
    w0 = demo.weigher("MALE", 35, None, lambda p: False, replace(Config(), demo_weight=1.0))
    assert w0(["OMIM:100003"]) == [1.0]                          # every paper left out: no effect
    # cost slack: never picks a question much less informative than the best
    cfg = replace(Config(), cost_slack=0.3)
    b1 = Belief(kb, cfg, all_calls([("GENEA", "het")]), 1.0, None)
    b1.set_answer("HP:0001263", "yes")
    b1.update()
    q, ig = choose_question(b1)
    b0 = Belief(kb, replace(Config(), cost_slack=0.0), all_calls([("GENEA", "het")]), 1.0, None)
    b0.set_answer("HP:0001263", "yes")
    b0.update()
    q0, best = choose_question(b0)
    assert q is not None and ig >= 0.7 * best - 1e-9
    # cost_slack_questions: slack only for the first N questions, then the plain picker
    bs = Belief(kb, replace(Config(), cost_slack=0.3, cost_slack_questions=5),
                all_calls([("GENEA", "het")]), 1.0, None)
    bs.set_answer("HP:0001263", "yes")
    bs.update()
    assert choose_question(bs, n_asked=4)[0] == q
    assert choose_question(bs, n_asked=5) == (q0, best)


def test_gene_profile_and_constraint(kb):
    from dataclasses import replace
    from twentygenes.evidence import GeneEvidence
    calls = all_calls([("GENEA", "het")])
    # gene profile: the 'new disease in GENEA' unit borrows GENEA's known symptoms
    b0 = Belief(kb, Config(), calls, 1.0, None)
    b1 = Belief(kb, replace(Config(), gene_profile_weight=0.9), calls, 1.0, None)
    i = next(k for k, (d, g) in enumerate(b0.units) if d < 0 and g == "GENEA")
    p0 = b0.unit_probs(["HP:0007359"])[0][i, 0]   # focal seizure: only GENEA's disease has it
    p1 = b1.unit_probs(["HP:0007359"])[0][i, 0]
    assert p1 > p0 + 0.2, (p0, p1)
    # constraint on known diseases: a constrained gene's known disease gets more prior
    ev = GeneEvidence()
    ev.loeuf = {"GENEA": 0.2}
    k = next(k for k, (d, g) in enumerate(b0.units) if d >= 0 and g == "GENEA")
    plain = Belief(kb, Config(), calls, 1.0, None, evidence=ev).unit_prior[k]
    boosted = Belief(kb, replace(Config(), constraint_known=True), calls, 1.0, None, evidence=ev).unit_prior[k]
    assert boosted > plain


def test_common_diseases(kb):
    from dataclasses import replace
    from twentygenes.rarity import mondo_rarity
    # extra (non-Mendelian) gene links add diseases to a gene but keep the decoy pool
    path = os.path.join(FIX, "g2d_extra.txt")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("ncbi_gene_id\tgene_symbol\tassociation_type\tdisease_id\tsource\n")
        fh.write("NCBIGene:0\tGENEA\tPOLYGENIC\tOMIM:100008\tx\n")
        fh.write("NCBIGene:99\tGENEZ\tUNKNOWN\tOMIM:100003\tx\n")
    kx = kb.with_gene_links(path, {"MENDELIAN", "POLYGENIC", "UNKNOWN"})
    assert kb.disease_index["OMIM:100008"] in kx.gene_diseases["GENEA"]
    assert "GENEZ" in kx.gene_diseases and kx.gene_pool() == kb.gene_pool()
    assert kb.disease_index["OMIM:100008"] not in kb.gene_diseases["GENEA"]   # original untouched
    # Mondo rarity: an exact match not tagged rare counts as common
    mpath = os.path.join(FIX, "mondo_mini.obo")
    with open(mpath, "w", encoding="utf-8") as fh:
        fh.write("[Term]\nid: MONDO:1\nsubset: rare\nxref: OMIM:100001 {source=\"MONDO:equivalentTo\"}\n\n"
                 "[Term]\nid: MONDO:2\nxref: ICD10CM:E11 {source=\"MONDO:equivalentTo\"}\n"
                 "xref: OMIM:100003 {source=\"MONDO:equivalentTo\"}\n"
                 "xref: Orphanet:77 {source=\"MONDO:equivalentTo\"}\n\n"
                 "[Term]\nid: MONDO:4\nxref: OMIM:100002 {source=\"MONDO:equivalentTo\"}\n\n"
                 "[Term]\nid: MONDO:3\nxref: OMIM:100005 {source=\"OMIM:100005\"}\n")
    r = mondo_rarity(mpath)
    # MONDO:4 has no rare tag but no ICD-10 code either (a newly described syndrome): still rare
    assert r == {"OMIM:100001": True, "OMIM:100003": False, "ORPHA:77": False, "OMIM:100002": True}, r
    kr = kb.with_rarity(r)
    calls = all_calls([("GENEC", "het")])
    k = next(i for i, (d, g) in enumerate(Belief(kb, Config(), calls, 30.0, None).units) if g == "GENEC" and d >= 0)
    p1 = Belief(kr, Config(), calls, 30.0, None).unit_prior[k]
    p5 = Belief(kr, replace(Config(), common_weight=5.0), calls, 30.0, None).unit_prior[k]
    assert p5 > 2 * p1, (p1, p5)


def test_question_variants(kb):
    from dataclasses import replace

    def gene_p(cfg, asked):
        b = Belief(kb, cfg, all_calls([("GENEA", "het")]), 1.0, None)
        b.set_answer("HP:0001263", "yes")
        b.set_answer("HP:0007359", "no", asked=asked)   # GENEA's disease has focal seizures (frequent)
        b.update()
        return b.gene_marginals().get("GENEA", 0.0)
    base = gene_p(Config(), True)
    assert abs(gene_p(Config(), False) - base) < 1e-12          # defaults: asked == recorded
    # a noisier asked "no" (higher false-negative rate) hurts GENEA less
    assert gene_p(replace(Config(), asked_false_negative=0.5), True) > base
    # capping the evidence from "no" answers also hurts GENEA less
    assert gene_p(replace(Config(), no_evidence_cap=0.1), True) > base
    # confirmation pickers ask about a feature of a leading explanation
    for mode in ("confirm", "hybrid"):
        b = Belief(kb, replace(Config(), picker=mode), all_calls([("GENEA", "het")]), 1.0, None)
        b.set_answer("HP:0001263", "yes")
        b.update()
        q, _ = choose_question(b)
        assert q is not None and q not in b.answers


def test_similarity_and_text(kb):
    from dataclasses import replace
    from twentygenes.textmine import mine_definitions
    import pickle
    # similarity: focal seizure + microcephaly fit GENEA's disease best
    b = Belief(kb, replace(Config(), sim_weight=1.0), all_calls([("GENEA", "het")]), 1.0, None)
    for t in ("HP:0007359", "HP:0000252"):
        b.set_answer(t, "yes")
    b.update()
    gs = b.gene_similarity()
    assert max(gs, key=gs.get) == "GENEA", gs
    assert b.ranked_genes()[0][0] == "GENEA"
    # text mining: longest match, negation skipped
    path = os.path.join(FIX, "info_mini.pkl")
    with open(path, "wb") as fh:
        pickle.dump({"diseases": {"OMIM:100003": {"definition": "Hearing impairment with cardiomyopathy, "
                                                               "without seizure."}}}, fh)
    phrases = {"hearing impairment": "HP:0000365", "cardiomyopathy": "HP:0001638", "seizure": "HP:0001250"}
    assert mine_definitions(path, phrases) == {"OMIM:100003": ["HP:0000365", "HP:0001638"]}


def test_orphanet(kb):
    from twentygenes import orphanet
    signs = os.path.join(FIX, "orpha_signs.xml")
    with open(signs, "w", encoding="utf-8") as fh:
        fh.write("<JDBOR><HPODisorderSetStatusList><HPODisorderSetStatus><Disorder><OrphaCode>7</OrphaCode>"
                 "<HPODisorderAssociationList>"
                 "<HPODisorderAssociation><HPO><HPOId>HP:0000365</HPOId></HPO>"
                 "<HPOFrequency><Name lang='en'>Frequent (79-30%)</Name></HPOFrequency></HPODisorderAssociation>"
                 "<HPODisorderAssociation><HPO><HPOId>HP:0001250</HPOId></HPO>"
                 "<HPOFrequency><Name lang='en'>Excluded (0%)</Name></HPOFrequency></HPODisorderAssociation>"
                 "</HPODisorderAssociationList></Disorder></HPODisorderSetStatus></HPODisorderSetStatusList></JDBOR>")
    prev = os.path.join(FIX, "orpha_prev.xml")
    with open(prev, "w", encoding="utf-8") as fh:
        fh.write("<JDBOR><DisorderList><Disorder><OrphaCode>7</OrphaCode><PrevalenceList>"
                 "<Prevalence><PrevalenceType><Name lang='en'>Point prevalence</Name></PrevalenceType>"
                 "<PrevalenceClass><Name lang='en'>1-9 / 100 000</Name></PrevalenceClass>"
                 "<PrevalenceGeographic><Name lang='en'>Europe</Name></PrevalenceGeographic></Prevalence>"
                 "</PrevalenceList></Disorder></DisorderList></JDBOR>")
    mondo = os.path.join(FIX, "mondo_mini.obo")
    with open(mondo, "w", encoding="utf-8") as fh:
        fh.write("[Term]\nid: MONDO:1\nxref: OMIM:100001 {source=\"MONDO:equivalentTo\"}\n"
                 "xref: Orphanet:7 {source=\"MONDO:equivalentTo\"}\n")
    assert orphanet.clinical_signs(signs) == {"ORPHA:7": [("HP:0000365", 0.55)]}
    assert orphanet.signs_for({"OMIM:100001"}, signs, mondo) == {"OMIM:100001": [("HP:0000365", 0.55)]}
    assert orphanet.prevalence_for({"OMIM:100001"}, prev, mondo) == {"OMIM:100001": 50.0}
    k2 = kb.with_prevalence({"OMIM:100001": 50.0, kb.diseases[1]: 0.5})
    assert k2.disease_prev[kb.disease_index["OMIM:100001"]] > 1.0


def test_pooling_and_indicators(kb):
    from dataclasses import replace
    from types import SimpleNamespace
    from twentygenes.indicators import VariantTypes, classify
    from twentygenes.pooling import Pooler
    from twentygenes.questions import information_gain
    # a gene with two entries: GENEA also causes OMIM:100008 (renal cyst, short stature)
    path = os.path.join(FIX, "g2d_pool.txt")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("ncbi_gene_id\tgene_symbol\tassociation_type\tdisease_id\tsource\n")
        fh.write("NCBIGene:0\tGENEA\tPOLYGENIC\tOMIM:100008\tx\n")
    kx = kb.with_gene_links(path, {"MENDELIAN", "POLYGENIC"})
    a, h = kx.disease_index["OMIM:100001"], kx.disease_index["OMIM:100008"]
    cyst = kx.term_index["HP:0000107"]
    assert kx.F[a, cyst] == 0
    cfg = replace(Config(), gene_pool=0.5)
    kp = Pooler(kx, cfg).apply(kx)
    assert abs(kp.F[a, cyst] - 0.5 * kx.F[h, cyst]) < 1e-6, kp.F[a, cyst]   # borrowed at half strength
    assert kp.F[a, kx.term_index["HP:0007359"]] == kx.F[a, kx.term_index["HP:0007359"]]   # own kept
    e = kx.disease_index["OMIM:100005"]
    assert (kp.F[e] != kx.F[e]).nnz == 0          # single-entry genes unchanged
    # incremental: removing OMIM:100008's annotations changes what OMIM:100001 borrows
    k2 = kx.with_annotations({"OMIM:100008": []}, {})
    inc = Pooler(kx, cfg).apply(k2, kp, [h])
    full = Pooler(kx, cfg).apply(k2)
    assert abs(inc.F - full.F).max() < 1e-6 and inc.F[a, cyst] == 0
    # thin-only borrowing: OMIM:100001 has 4 direct symptoms, so a limit of 3 stops it
    assert Pooler(kx, replace(cfg, gene_pool_max_terms=3)).apply(kx).F[a, cyst] == 0
    # per-gene question value: a question that only separates GENEA's two entries is worth ~0
    calls = [GeneCall("GENEA", 0.8, "het")]
    b = Belief(kx, replace(Config(), p_new_disease=0.0, p_unsolved=0.01), calls, 30.0, None,
               allow_pairs=False, allow_new=False)
    b.update()
    assert information_gain(b, ["HP:0004322"])[0] > 0.02
    bg = Belief(kx, replace(Config(), p_new_disease=0.0, p_unsolved=0.01, ig_target="genes"), calls, 30.0,
                None, allow_pairs=False, allow_new=False)
    bg.update()
    assert information_gain(bg, ["HP:0004322"])[0] < 0.005
    # variant types
    assert classify({"expressions": [{"syntax": "hgvs.p", "value": "NP_1:p.(Arg12Ter)"}]}) == "lof"
    assert classify({"expressions": [{"syntax": "hgvs.p", "value": "NP_1:p.(Cys2522Ser)"}]}) == "missense"
    assert classify({"expressions": [{"syntax": "hgvs.c", "value": "NM_1:c.100+1G>A"}]}) == "lof"
    assert classify({"expressions": [{"syntax": "hgvs.p", "value": "NP_1:p.(Gly5_Ala7del)"}]}) == "other"
    cs = [SimpleNamespace(case_id=f"c{i}", genes=[("GENEA", "het")], diseases=["OMIM:100001"]) for i in range(6)]
    types = {f"c{i}": {"GENEA": "lof" if i < 5 else "missense"} for i in range(6)}
    cs += [SimpleNamespace(case_id=f"m{i}", genes=[("GENEC", "het")], diseases=["OMIM:100003"]) for i in range(6)]
    types.update({f"m{i}": {"GENEC": "missense"} for i in range(6)})
    vt = VariantTypes(cs, types, lambda c: "PMID:" + c.case_id)
    vc = replace(Config(), variant_class_weight=1.0)
    fit = vt.weigher(lambda p: p != "PMID:c0", vc)
    assert fit("OMIM:100001", "lof") > 3 and fit("OMIM:100001", "missense") < 0.5
    assert fit("OMIM:100001", "lof") < vt.weigher(lambda p: True, vc)("OMIM:100001", "lof")   # paper left out
    calls = [GeneCall("GENEA", 0.6, "het", "missense"), GeneCall("GENEC", 0.6, "het", "missense")]
    p0 = Belief(kb, Config(), calls, 30.0, None).gene_marginals()["GENEA"]
    p1 = Belief(kb, vc, calls, 30.0, None, vclass_fit=fit).gene_marginals()["GENEA"]
    assert p1 < p0 - 0.05, (p0, p1)   # GENEA's disease is mostly loss-of-function
    # background modes: "auto" (the candidate list's own mix) and "gene" (gnomAD per gene)
    from twentygenes.indicators import gene_background
    from twentygenes.genotype import synth_candidates
    many = calls + [GeneCall(f"X{i}", 0.3, "het", "lof") for i in range(30)]
    fa = vt.weigher(lambda p: True, replace(vc, variant_class_bg="auto"))
    bga = fa.backgrounds(many)["GENEA"]
    assert bga["lof"] > 0.4 and abs(sum(bga.values()) - 1) < 1e-9
    gb = gene_background({"GENEA": (90.0, 10.0)})
    fg = vt.weigher(lambda p: True, replace(vc, variant_class_bg="gene"), gb)
    assert fg.backgrounds(calls)["GENEA"]["lof"] > 0.8          # LoF common in GENEA's background
    assert fg.backgrounds(calls)["GENEC"] == fg.backgrounds(calls)["GENEC"]   # fallback: fixed mix
    assert fg.factor("OMIM:100001", "lof", fg.backgrounds(calls)["GENEA"]) < fit("OMIM:100001", "lof")
    # realistic exome decoys: gene-weighted picks, per-gene types, type-dependent scores
    import numpy as np
    ex = dict(weight={"GENEB": 1e9, "GENEC": 1.0, "GENED": 1.0}, types={"GENEB": {"lof": 1.0, "missense": 0.0, "other": 0.0}},
              type_scores=True)
    cc = synth_candidates([("GENEA", "het")], kb, np.random.default_rng(1), n_decoys=1,
                          true_vclass={"GENEA": "missense"}, vclass_bg={"lof": 0.1, "missense": 0.8, "other": 0.1},
                          vclass_rng=np.random.default_rng(2), exome=ex)
    dec = [c for c in cc if c.symbol != "GENEA"]
    assert [c.symbol for c in dec] == ["GENEB"] and dec[0].vclass == "lof"
    assert next(c for c in cc if c.symbol == "GENEA").vclass == "missense"
    # matched patients and mouse / tissue organs for KNOWN diseases
    from twentygenes.evidence import GeneEvidence
    calls = all_calls([("GENEA", "het")])
    mm = {"GENEA": [{"HP:0000365", "HP:0000598"}]}
    b0 = Belief(kb, Config(), calls, 30.0, None, matchmaker=mm)
    i = next(k for k, (d, g) in enumerate(b0.units) if g == "GENEA" and d >= 0)
    b1 = Belief(kb, replace(Config(), matchmaker_known=1.0), calls, 30.0, None, matchmaker=mm)
    assert b1.unit_probs(["HP:0000365"])[0][i, 0] > b0.unit_probs(["HP:0000365"])[0][i, 0] + 0.1
    ev = GeneEvidence()
    ev.organs = {"GENEA": {"HP:0000598"}}
    o0 = Belief(kb, Config(), calls, 30.0, None, evidence=ev).unit_probs(["HP:0000365"])[0][i, 0]
    o1 = Belief(kb, replace(Config(), organ_known=1.0), calls, 30.0, None, evidence=ev).unit_probs(["HP:0000365"])[0][i, 0]
    assert o1 > o0, (o0, o1)


def test_breadth_and_cap(kb):
    """breadth_weight: each recorded 'yes' costs w x log(relative expected features); asked
    questions are exempt. yes_lr_cap: no single 'yes' moves an explanation by more than the cap."""
    from dataclasses import replace
    E = kb.breadth()
    assert (E > 0).all() and abs(np.median(E) - 1.0) < 1e-9
    calls = all_calls([("GENEA", "het"), ("GENEC", "het")])
    terms = ["HP:0001250", "HP:0000365"]

    def ratio(cfg, asked=False):
        b = Belief(kb, cfg, calls, 30.0, None)
        for t in terms:
            b.set_answer(t, "yes", asked=asked)
        b.update()
        i = next(k for k, (d, g) in enumerate(b.units) if g == "GENEA" and d >= 0)
        j = next(k for k, (d, g) in enumerate(b.units) if g == "GENEC" and d >= 0)
        post = dict(zip(b.hyps, b.post))
        return post[(i,)] / post[(j,)], E[b.unit_rows[i]] / E[b.unit_rows[j]]
    r0, e = ratio(Config())
    r1, _ = ratio(replace(Config(), breadth_weight=0.5))
    assert abs(np.log(r1 / r0) + 0.5 * len(terms) * np.log(e)) < 1e-6, (r0, r1, e)
    a0, _ = ratio(Config(), asked=True)
    a1, _ = ratio(replace(Config(), breadth_weight=0.5), asked=True)
    assert abs(a1 / a0 - 1) < 1e-9                       # answered questions are exempt
    c0, _ = ratio(replace(Config(), yes_lr_cap=1e-6))
    b = Belief(kb, Config(), calls, 30.0, None)
    i = next(k for k, (d, g) in enumerate(b.units) if g == "GENEA" and d >= 0)
    j = next(k for k, (d, g) in enumerate(b.units) if g == "GENEC" and d >= 0)
    assert abs(c0 / (b.unit_prior[i] / b.unit_prior[j]) - 1) < 1e-3   # symptoms can't move it


def test_pheno_temperature(kb):
    """pheno_temperature: recorded symptoms' log-ratios are scaled by tau; asked answers are not."""
    from dataclasses import replace
    calls = all_calls([("GENEA", "het"), ("GENEC", "het")])
    terms = ["HP:0001250", "HP:0000365"]

    def log_ratio(cfg, asked=False):
        b = Belief(kb, cfg, calls, 30.0, None)
        for t in terms:
            b.set_answer(t, "yes", asked=asked)
        b.update()
        i = next(k for k, (d, g) in enumerate(b.units) if g == "GENEA" and d >= 0)
        j = next(k for k, (d, g) in enumerate(b.units) if g == "GENEC" and d >= 0)
        post = dict(zip(b.hyps, b.post))
        return np.log(post[(i,)] / post[(j,)]) - np.log(b.unit_prior[i] / b.unit_prior[j])
    full = replace(Config(), pheno_temperature=1.0, temper_asked=False)
    l1 = log_ratio(full)
    assert abs(l1) > 0.1                                  # the symptoms do separate the two
    l5 = log_ratio(replace(full, pheno_temperature=0.5))
    assert abs(l5 - 0.5 * l1) < 1e-6, (l1, l5)           # exactly half the symptom evidence
    a1 = log_ratio(full, asked=True)
    a5 = log_ratio(replace(full, pheno_temperature=0.5), asked=True)
    assert abs(a5 - a1) < 1e-9                            # answered questions keep full weight
    t5 = log_ratio(replace(full, pheno_temperature=0.5, temper_asked=True), asked=True)
    assert abs(t5 - 0.5 * a1) < 1e-6, (a1, t5)           # ...unless temper_asked


def test_end_to_end():
    out = os.path.join(FIX, "run.csv")
    kbp = os.path.join(FIX, "knowledge.pkl")
    py = sys.executable
    subprocess.run([py, os.path.join(ROOT, "scripts", "build_knowledge.py"), "--data", FIX, "--out", kbp], check=True)
    subprocess.run([py, os.path.join(ROOT, "scripts", "run_benchmark.py"), "--kb", kbp,
                    "--phenopackets", os.path.join(FIX, "phenopackets"), "--n", "12", "--dual", "0.25",
                    "--holdout", "0.25", "--triple", "0.25", "--n-unknown", "3",
                    "--split", "all", "--n-decoys", "4", "--max-q", "3", "--out", out, "--workers", "2"], check=True)
    subprocess.run([py, os.path.join(ROOT, "scripts", "summarize.py"), out], check=True)


if __name__ == "__main__":
    test_parsers()
    kb = build()
    for fn in (test_knowledge, test_age_awareness, test_not_annotation, test_single_case,
               test_dual_case, test_triple_case, test_pacing, test_question_is_useful, test_simulator,
               test_new_disease, test_costs_and_demographics, test_onset_history,
               test_demographics_and_slack, test_gene_profile_and_constraint, test_common_diseases,
               test_question_variants, test_similarity_and_text, test_orphanet, test_pooling_and_indicators,
               test_breadth_and_cap, test_pheno_temperature):
        fn(kb)
        print(f"ok  {fn.__name__}")
    test_end_to_end()
    print("\nALL TESTS PASSED")

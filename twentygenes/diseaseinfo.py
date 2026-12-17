"""Disease descriptions, a general care guide and a clinical-trials lookup.

Everything here is general and educational. It is NOT medical advice and NOT a treatment plan:
decisions belong to the patient's own clinicians.

Data (optional; see scripts/download_disease_info.py and scripts/build_disease_info.py):
  data/disease_info.pkl   MONDO definitions + synonyms (CC BY 4.0) and GeneReviews chapters by gene
Without it, descriptions fall back to a summary generated from the HPO annotations.
"""
from __future__ import annotations

import json
import os
import pickle
import urllib.error
import urllib.parse
import urllib.request

from .knowledge import ONSETS

FORMAT_VERSION = 1
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_PATH = os.path.join(ROOT, "data", "disease_info.pkl")

GENEREVIEWS_URL = "https://www.ncbi.nlm.nih.gov/books/NBK{}/"
TRIALS_API = "https://clinicaltrials.gov/api/v2/studies"
USER_AGENT = "twentygenes-research-script"
MONDO_SOURCE = "Mondo Disease Ontology (MONDO), CC BY 4.0, https://mondo.monarchinitiative.org"
MONDO_LICENSE = "https://creativecommons.org/licenses/by/4.0/"
AUTO_SOURCE = "Auto-generated from HPO annotations (Human Phenotype Ontology, https://hpo.jax.org)"

INHERITANCE_WORDS = {
    "AD": "autosomal dominant", "AR": "autosomal recessive", "XL": "X-linked",
    "XLR": "X-linked recessive", "XLD": "X-linked dominant", "MT": "mitochondrial", "YL": "Y-linked",
}

# Organ systems -> who to see and what to check. Each entry fires when any of its HPO terms has a
# (propagated) frequency >= SYSTEM_MIN_FREQ for the disease. Ids checked against hp.obo:
# all are direct children of HP:0000118 'Phenotypic abnormality' except seizure (HP:0001250),
# neurodevelopmental abnormality (HP:0012759) and atypical behavior (HP:0000708), which sit under
# the nervous system, and urinary system (HP:0000079, includes kidney HP:0000077) and genital
# system (HP:0000078), the two children of genitourinary HP:0000119 (split so that e.g. an absent
# vas deferens does not trigger kidney tests).
SYSTEM_MIN_FREQ = 0.25
SYSTEMS = [
    (("HP:0000707",), "Nervous system",
     "Neurology: neurological exam; brain MRI if not already done"),
    (("HP:0001250",), "Seizures",
     "EEG to characterise seizures, with a seizure plan from neurology"),
    (("HP:0012759", "HP:0000708"), "Development and behavior",
     "Developmental pediatrics: developmental assessment; early intervention; physical, "
     "occupational and speech therapy as needed"),
    (("HP:0001626",), "Heart and blood vessels",
     "Cardiology: echocardiogram and ECG"),
    (("HP:0000478",), "Eye",
     "Ophthalmology: full eye exam"),
    (("HP:0000598",), "Ear and hearing",
     "Audiology: hearing test; ENT if needed"),
    (("HP:0000079",), "Kidney and urinary tract",
     "Nephrology/urology: kidney function blood and urine tests; kidney ultrasound"),
    (("HP:0000078",), "Genital system",
     "Urology or gynecology for genital differences; fertility counseling when relevant"),
    (("HP:0001939",), "Metabolism",
     "Biochemical genetics / metabolic specialist: baseline metabolic tests"),
    (("HP:0033127", "HP:0040064"), "Muscles, bones and limbs",
     "Orthopedics and physical therapy: musculoskeletal and spine exam"),
    (("HP:0001507",), "Growth",
     "Growth monitoring (height, weight, head size); endocrinology if growth is abnormal"),
    (("HP:0000818",), "Endocrine system",
     "Endocrinology: hormone tests as indicated"),
    (("HP:0002715",), "Immune system",
     "Immunology: immune function tests if infections are frequent"),
    (("HP:0001871",), "Blood",
     "Hematology: complete blood count; clotting tests if bleeding is a feature"),
    (("HP:0000152",), "Head and neck",
     "Craniofacial team (genetics, plastic surgery, ENT, dental) for head and face differences"),
    (("HP:0025031",), "Digestive system",
     "Gastroenterology and nutrition: feeding, growth and liver review"),
    (("HP:0002086",), "Respiratory system",
     "Pulmonology: breathing assessment; sleep study if indicated"),
    (("HP:0001574",), "Skin, hair and nails",
     "Dermatology: skin exam"),
    (("HP:0000769",), "Breast",
     "Breast evaluation as advised by the specialist"),
    (("HP:0002664",), "Tumors",
     "Cancer surveillance per specialist guidance (oncology or cancer genetics)"),
]

TRIAL_STATUS_ORDER = ["RECRUITING", "NOT_YET_RECRUITING", "ENROLLING_BY_INVITATION",
                      "ACTIVE_NOT_RECRUITING", "AVAILABLE", "COMPLETED"]
OPEN_STATUSES = TRIAL_STATUS_ORDER[:4]
_TRIAL_CACHE: dict = {}


class DiseaseInfo:
    """Lookup of MONDO descriptions (by knowledge-base disease id) and GeneReviews chapters (by gene)."""

    _default = None

    def __init__(self, data: dict | None = None):
        data = data or {}
        self.diseases: dict = data.get("diseases", {})
        self.genereviews: dict = data.get("genereviews", {})
        self.mondo_version: str = data.get("mondo_version", "")

    @classmethod
    def load(cls, path: str = DEFAULT_PATH) -> "DiseaseInfo":
        """Load the built pickle; a missing file gives an empty (but working) instance."""
        if not os.path.exists(path):
            return cls()
        with open(path, "rb") as fh:
            return cls(pickle.load(fh))

    @classmethod
    def default(cls) -> "DiseaseInfo":
        if cls._default is None:
            cls._default = cls.load(DEFAULT_PATH)
        return cls._default

    def get(self, disease_id: str) -> dict | None:
        return self.diseases.get(disease_id)

    def chapters(self, gene: str | None) -> list:
        return list(self.genereviews.get(gene, [])) if gene else []


# ---------------------------------------------------------------------- helpers
def _q(text: str) -> str:
    return urllib.parse.quote(text or "", safe="")


def _freq(kb, row, term) -> float:
    ti = kb.term_index.get(term)
    return float(kb.F[row, ti]) if ti is not None else 0.0


def inheritance_words(modes) -> list:
    order = ["AD", "AR", "XLD", "XLR", "XL", "MT", "YL"]
    return [INHERITANCE_WORDS[m] for m in order if m in modes]


def onset_text(kb, row) -> str | None:
    code = int(kb.disease_onset[row]) if kb.disease_onset is not None else 0
    if code <= 0 or code > len(ONSETS):
        return None
    return kb.onto.name(ONSETS[code - 1][0]).lower()


def top_features(kb, row, min_freq=0.3, limit=8) -> list:
    """Most frequent direct features, most specific first: [{'hpo', 'name', 'frequency'}]."""
    onto = kb.onto
    cands = [(t, _freq(kb, row, t)) for t in kb.direct_terms[row]]
    cands = [(t, f) for t, f in cands if f >= min_freq]
    chosen = {t for t, _ in cands}
    # drop a term when a more specific listed term already implies it
    implied = set()
    for t in chosen:
        implied |= onto.ancestors(t) - {t}
    cands = [(t, f) for t, f in cands if t not in implied]
    # frequency band first (always / very frequent / frequent), then most specific
    cands.sort(key=lambda tf: (-_band(tf[1]), -onto.depth(tf[0]), -tf[1], tf[0]))
    return [{"hpo": t, "name": onto.name(t), "frequency": round(f, 2)} for t, f in cands[:limit]]


def involved_systems(kb, row, min_freq=SYSTEM_MIN_FREQ) -> list:
    """SYSTEMS entries this disease touches: [{'hpo', 'system', 'evaluation', 'frequency'}]."""
    out = []
    for terms, label, evaluation in SYSTEMS:
        best = max((( _freq(kb, row, t), t) for t in terms), default=(0.0, terms[0]))
        if best[0] >= min_freq:
            out.append({"hpo": best[1], "system": label, "evaluation": evaluation,
                        "frequency": round(best[0], 2)})
    return out


def _lower_first(s: str) -> str:
    """'Seizure' -> 'seizure', but keep 'EEG abnormality' / 'LDL-C' as written."""
    return s[0].lower() + s[1:] if len(s) > 1 and s[1].islower() else s


def _band(f: float) -> int:
    return 2 if f >= 0.99 else 1 if f >= 0.8 else 0


def _frequency_word(f: float) -> str:
    return ("frequent", "very frequent", "always")[_band(f)]


def disease_modes(kb, row, info: DiseaseInfo | None = None):
    """(set of inheritance codes, where they came from): HPO annotations first, else MONDO's classes."""
    modes = set(kb.inheritance[row])
    if modes:
        return modes, "HPO"
    rec = (info or DiseaseInfo.default()).get(kb.diseases[row]) or {}
    modes = set(rec.get("inheritance", []))
    return modes, ("MONDO" if modes else "")


def auto_summary(kb, row, info: DiseaseInfo | None = None) -> str:
    """Plain-English summary built only from the knowledge base (plus MONDO inheritance if HPO has none)."""
    parts = [f"{kb.disease_names[row]}."]
    inh = inheritance_words(disease_modes(kb, row, info)[0])
    parts.append(f"Inheritance: {' or '.join(inh)}." if inh else "Inheritance: not recorded.")
    onset = onset_text(kb, row)
    if onset:
        parts.append(f"Typical onset: {onset.replace(' onset', '')}.")
    feats = top_features(kb, row)
    if feats:
        listed = "; ".join(f"{_lower_first(f['name'])} ({_frequency_word(f['frequency'])})" for f in feats)
        parts.append(f"Most frequent features: {listed}.")
    else:
        parts.append("No frequent features are recorded.")
    return " ".join(parts)


def _def_source(rec: dict) -> str:
    refs = [r for r in rec.get("def_refs", []) if not r.startswith("http")]
    src = f"{MONDO_SOURCE} ({rec['mondo']})"
    return src + (f"; definition cites {', '.join(refs[:3])}" if refs else "")


def _gene_list(kb, row, gene):
    genes = list(kb.disease_genes[row]) if kb.disease_genes else []
    if gene and gene not in genes:
        genes = [gene] + genes
    elif gene:
        genes = [gene] + [g for g in genes if g != gene]
    return genes


def trials_search_url(condition: str, gene: str | None = None) -> str:
    url = f"https://clinicaltrials.gov/search?cond={_q(condition)}"
    return url + (f"&term={_q(gene)}" if gene else "")


# ---------------------------------------------------------------------- public
def describe(kb, row, gene=None, info: DiseaseInfo | None = None) -> dict:
    """Description, synonyms and links for one disease (row of the knowledge base).

    description['auto'] is True when the text was generated from the HPO annotations
    (no MONDO definition); description['source'] is the attribution to show.
    """
    info = info or DiseaseInfo.default()
    did, name = kb.diseases[row], kb.disease_names[row]
    rec = info.get(did) or {}
    if rec.get("definition"):
        desc = {"text": rec["definition"], "source": _def_source(rec), "license": MONDO_LICENSE,
                "auto": False, "label": "Definition from MONDO"}
    else:
        desc = {"text": auto_summary(kb, row, info), "source": AUTO_SOURCE, "license": "",
                "auto": True, "label": "Auto-generated from HPO annotations"}

    genes = _gene_list(kb, row, gene)
    links = []
    pre, _, num = did.partition(":")
    if pre == "OMIM":
        links.append({"label": "OMIM", "url": f"https://omim.org/entry/{num}"})
    elif pre == "ORPHA":
        links.append({"label": "Orphanet", "url": f"https://www.orpha.net/en/disease/detail/{num}"})
    elif pre == "DECIPHER":
        links.append({"label": "DECIPHER", "url": f"https://www.deciphergenomics.org/syndrome/{num}"})
    if rec.get("mondo"):
        links.append({"label": "MONDO / Monarch", "url": f"https://monarchinitiative.org/{rec['mondo']}"})
    chapters = []
    for g in ([gene] if gene else genes):
        for ch in info.chapters(g):
            if ch["nbk"] not in {c["nbk"] for c in chapters}:
                chapters.append(dict(ch, gene=g))
    for ch in chapters:
        links.append({"label": f"GeneReviews: {ch['title']}", "url": ch["url"]})
    links.append({"label": "MedlinePlus Genetics", "url": f"https://medlineplus.gov/search/?query={_q(name)}"})
    links.append({"label": "ClinicalTrials.gov", "url": trials_search_url(name)})
    modes, modes_src = disease_modes(kb, row, info)
    synonyms = [s for s in rec.get("synonyms", []) if s.lower() != name.lower()][:5]

    return {
        "id": did, "name": name, "mondo": rec.get("mondo"), "mondo_name": rec.get("mondo_name"),
        "description": desc, "synonyms": synonyms,
        "inheritance": inheritance_words(modes), "inheritance_source": modes_src,
        "onset": onset_text(kb, row),
        "features": top_features(kb, row), "genes": genes, "genereviews": chapters, "links": links,
    }


def _counseling(modes) -> list:
    out = ["See a genetic counselor to go over the result, what it means for the family, and "
           "options for future pregnancies (such as prenatal or preimplantation testing)."]
    if len(modes) > 1:
        out.append("This condition has been reported with more than one inheritance pattern; which one "
                   "applies depends on the specific variant(s) found in this family.")
    if "AD" in modes:
        out.append("Autosomal dominant: one changed copy of the gene is enough. Each child of an affected "
                   "parent has a 50% chance of inheriting it.")
        out.append("The variant can also be new (de novo) in the child. Then the risk for brothers and "
                   "sisters is low, but not zero, because a parent can carry it in some egg or sperm cells.")
        out.append("Severity can differ between relatives with the same variant, and some carriers may "
                   "show few or no signs.")
    if "AR" in modes:
        out.append("Autosomal recessive: both copies of the gene are changed. When both parents are "
                   "carriers, each pregnancy has a 25% chance of an affected child, a 50% chance of a "
                   "carrier, and a 25% chance of neither.")
        out.append("Brothers and sisters and other relatives can be offered carrier testing once the "
                   "family's variants are known.")
    if "XLR" in modes or ("XL" in modes and "XLD" not in modes):
        out.append("X-linked (recessive): mainly affects males. A carrier mother has a 50% chance of "
                   "passing the variant to each child; sons who inherit it are usually affected and "
                   "daughters who inherit it are usually carriers, sometimes with milder signs.")
        out.append("An affected father passes the variant to all of his daughters and none of his sons.")
    if "XLD" in modes:
        out.append("X-linked dominant: one changed copy on the X chromosome causes the condition in both "
                   "sexes, often more mildly in females. An affected mother has a 50% chance of passing it "
                   "to each child; an affected father passes it to all daughters and no sons.")
    if "MT" in modes:
        out.append("Mitochondrial: passed down through the mother, not the father. Because the share of "
                   "changed mitochondria varies, how strongly a child is affected is hard to predict.")
    if "YL" in modes:
        out.append("Y-linked: passed from a father to all of his sons; daughters are not affected.")
    if not modes:
        out.append("The inheritance pattern is not recorded here; a genetic counselor can estimate "
                   "recurrence risks from the family history and test results.")
    return out


def _therapy(modes) -> list:
    out = ["Most care for rare genetic conditions is supportive and symptom-directed: treating "
           "specific problems as they come up and therapies such as physical, occupational and "
           "speech therapy."]
    if modes & {"AR", "XLR", "XL"}:
        out.append("Recessive conditions usually come from missing or reduced function of a gene. For "
                   "some such conditions, approaches that replace or restore the missing function exist "
                   "or are being studied (for example enzyme replacement, diet or cofactor treatment in "
                   "some metabolic disorders, or gene replacement).")
    if modes & {"AD", "XLD"}:
        out.append("In dominant conditions the variant may either remove function from one copy or add "
                   "a harmful effect. Which one applies matters: for some conditions, approaches that "
                   "boost the remaining healthy copy are being studied, and for others, approaches that "
                   "lower or block a harmful protein exist or are being studied.")
    if "MT" in modes:
        out.append("For mitochondrial conditions care is mainly supportive; specific treatments exist for "
                   "only a few, and others are being studied in research.")
    out.append("This is a general overview of kinds of treatment, not a statement that any of them "
               "exists for this condition.")
    out.append("For condition-specific care, see the 'Management' section of the GeneReviews chapter "
               "(if there is one) and ask the treating specialists.")
    out.append("Research studies, including clinical trials, may be an option; ClinicalTrials.gov lists them.")
    return out


def care_guide(kb, row, gene=None, info: DiseaseInfo | None = None) -> dict:
    """General, educational next steps for one disease: NOT a treatment plan.

    Returns {'id', 'name', 'inheritance', 'systems', 'genereviews', 'section_order',
             'confirm', 'evaluations', 'counseling', 'therapy_approaches', 'disclaimer'};
    each section is a list of short plain-English bullet strings.
    """
    info = info or DiseaseInfo.default()
    did, name = kb.diseases[row], kb.disease_names[row]
    modes, modes_src = disease_modes(kb, row, info)
    variant = f"the {gene} variant" if gene else "the variant(s)"

    confirm = [
        f"Confirm {variant} in a clinical (CLIA-certified or accredited) laboratory if it was found "
        "in a research setting.",
        "Test parents and, where useful, other relatives to see whether the variant tracks with the "
        "condition in the family (segregation) and whether it is inherited or new.",
        "Review the result and the patient's features with a clinical geneticist: the match to this "
        "condition is a research suggestion from Twenty Genes, not a diagnosis.",
    ]
    if modes & {"AR"}:
        confirm.append("For a recessive condition, check that two changed copies are present and that "
                       "they are on different copies of the gene (one from each parent).")

    systems = involved_systems(kb, row)
    evaluations = [f"{s['evaluation']} ({s['system'].lower()})" for s in systems]
    evaluations.append("Primary care / pediatrics to coordinate the specialists and keep a shared care plan.")
    chapters = []
    for g in ([gene] if gene else kb.disease_genes[row]):
        chapters.extend(dict(ch, gene=g) for ch in info.chapters(g))
    if chapters:
        evaluations.append("GeneReviews lists recommended baseline evaluations for this gene: see "
                           + ", ".join(f"'{c['title']}'" for c in chapters[:2]) + ".")

    counseling = _counseling(modes)
    if modes_src == "MONDO":
        counseling.insert(1, "(The inheritance pattern below comes from MONDO's disease classification, "
                             "because the HPO annotations for this entry do not record one.)")

    disclaimer = [
        "This guide is generated automatically from public databases and is general, educational "
        "information, not medical advice and not a treatment plan.",
        "It may be incomplete or not apply to this patient. All decisions about testing, "
        "monitoring and treatment belong to the patient and their clinicians.",
    ]
    return {
        "id": did, "name": name, "gene": gene, "inheritance": inheritance_words(modes),
        "inheritance_source": modes_src, "systems": systems, "genereviews": chapters,
        "section_order": ["confirm", "evaluations", "counseling", "therapy_approaches", "disclaimer"],
        "confirm": confirm, "evaluations": evaluations, "counseling": counseling,
        "therapy_approaches": _therapy(modes), "disclaimer": disclaimer,
    }


def _trial(study: dict) -> dict:
    ps = study.get("protocolSection", {})
    nct = ps.get("identificationModule", {}).get("nctId", "")
    countries = []
    for loc in ps.get("contactsLocationsModule", {}).get("locations", []) or []:
        c = loc.get("country")
        if c and c not in countries:
            countries.append(c)
    itypes = []
    for iv in ps.get("armsInterventionsModule", {}).get("interventions", []) or []:
        t = iv.get("type")
        if t and t not in itypes:
            itypes.append(t)
    return {
        "nct_id": nct,
        "title": ps.get("identificationModule", {}).get("briefTitle", ""),
        "status": ps.get("statusModule", {}).get("overallStatus", ""),
        "phases": ps.get("designModule", {}).get("phases", []) or [],
        "intervention_types": itypes,
        "conditions": (ps.get("conditionsModule", {}).get("conditions", []) or [])[:6],
        "countries": countries[:5], "n_countries": len(countries),
        "url": f"https://clinicaltrials.gov/study/{nct}",
    }


def _status_rank(status: str) -> int:
    return TRIAL_STATUS_ORDER.index(status) if status in TRIAL_STATUS_ORDER else len(TRIAL_STATUS_ORDER)


def _query_trials(api_url, condition, gene, page_size, timeout, statuses=None):
    params = {"query.cond": condition, "pageSize": page_size, "countTotal": "true", "format": "json",
              "fields": "NCTId,BriefTitle,OverallStatus,Phase,InterventionType,Condition,LocationCountry"}
    if gene:
        params["query.term"] = gene
    if statuses:
        params["filter.overallStatus"] = ",".join(statuses)
    req = urllib.request.Request(f"{api_url}?{urllib.parse.urlencode(params)}",
                                 headers={"User-Agent": USER_AGENT, "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))


def fetch_trials(condition, gene=None, max_results=8, timeout=8, api_url=TRIALS_API) -> dict:
    """Studies on ClinicalTrials.gov for a condition (and gene), open studies first. Never raises.

    Sends only the condition name and gene symbol. Returns
    {'ok', 'trials': [{'nct_id', 'title', 'status', 'phases', 'intervention_types', 'conditions',
    'countries', 'n_countries', 'url'}], 'total', 'total_open', 'gene_used', 'search_url', 'source',
    'error'}. Makes two API calls (open studies, then all) so open studies come first even for
    conditions with thousands of studies. If the gene narrows the search to nothing, it is retried
    with the condition alone.
    """
    condition = (condition or "").strip()
    key = (condition.lower(), gene, max_results, api_url)
    if key in _TRIAL_CACHE:
        return _TRIAL_CACHE[key]
    out = {"ok": False, "trials": [], "total": None, "total_open": None, "gene_used": bool(gene),
           "search_url": trials_search_url(condition, gene), "source": "ClinicalTrials.gov", "error": ""}
    if not condition:
        out["error"] = "no condition given"
        return out
    page = min(100, max(10, 2 * max_results))
    try:
        # open studies first (one call), then fill up from all studies (a second call, if needed)
        open_data = _query_trials(api_url, condition, gene, page, timeout, OPEN_STATUSES)
        all_data = _query_trials(api_url, condition, gene, page, timeout)
        if gene and not all_data.get("studies"):
            open_data = _query_trials(api_url, condition, None, page, timeout, OPEN_STATUSES)
            all_data = _query_trials(api_url, condition, None, page, timeout)
            out["gene_used"] = False
            out["search_url"] = trials_search_url(condition)
        studies, seen = [], set()
        for s in (open_data.get("studies") or []) + (all_data.get("studies") or []):
            t = _trial(s)
            if t["nct_id"] and t["nct_id"] not in seen:
                seen.add(t["nct_id"])
                studies.append(t)
        studies.sort(key=lambda t: _status_rank(t["status"]))   # stable: keeps API relevance order
        out.update(ok=True, trials=studies[:max_results], total=all_data.get("totalCount", len(studies)),
                   total_open=open_data.get("totalCount"))
        _TRIAL_CACHE[key] = out
    except (urllib.error.URLError, OSError, ValueError, TimeoutError) as e:
        out["error"] = f"{type(e).__name__}: {e}"
    except Exception as e:  # noqa: BLE001  -- never raise into the web server
        out["error"] = f"{type(e).__name__}: {e}"
    return out

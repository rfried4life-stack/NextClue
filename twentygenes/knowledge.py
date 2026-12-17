"""Disease -> symptom knowledge built from HPO annotation files.

Inputs (from the HPO release page):
  hp.obo               the ontology
  phenotype.hpoa       disease -> HPO term, with frequency and onset
  genes_to_disease.txt gene -> disease (Mendelian links)
"""
from __future__ import annotations

import pickle
from collections import defaultdict

import numpy as np
from scipy import sparse

from .config import Config
from .ontology import Ontology

# HPO frequency terms -> representative probability
FREQ_TERMS = {
    "HP:0040280": 1.0,    # Obligate (100%)
    "HP:0040281": 0.90,   # Very frequent (80-99%)
    "HP:0040282": 0.55,   # Frequent (30-79%)
    "HP:0040283": 0.17,   # Occasional (5-29%)
    "HP:0040284": 0.025,  # Very rare (1-4%)
    "HP:0040285": 0.0,    # Excluded (0%)
}

# HPO onset terms -> (earliest, latest) age in years
ONSETS = [
    ("HP:0030674", 0.0, 0.0),     # Antenatal onset
    ("HP:0011460", 0.0, 0.0),     # Embryonal onset
    ("HP:0011461", 0.0, 0.0),     # Fetal onset
    ("HP:0003577", 0.0, 0.0),     # Congenital onset
    ("HP:0003623", 0.0, 0.08),    # Neonatal onset
    ("HP:0003593", 0.08, 1.0),    # Infantile onset
    ("HP:0410280", 0.0, 15.0),    # Pediatric onset
    ("HP:0011463", 1.0, 5.0),     # Childhood onset
    ("HP:0003621", 5.0, 15.0),    # Juvenile onset
    ("HP:0003581", 16.0, 80.0),   # Adult onset
    ("HP:0011462", 16.0, 40.0),   # Young adult onset
    ("HP:0025708", 16.0, 19.0),   # Early young adult onset
    ("HP:0025709", 19.0, 25.0),   # Intermediate young adult onset
    ("HP:0025710", 25.0, 40.0),   # Late young adult onset
    ("HP:0003596", 40.0, 60.0),   # Middle age onset
    ("HP:0003584", 60.0, 90.0),   # Late onset
]
ONSET_CODE = {t: i + 1 for i, (t, _, _) in enumerate(ONSETS)}  # 0 = unknown

INHERITANCE = {
    "HP:0000006": "AD", "HP:0000007": "AR", "HP:0001417": "XL",
    "HP:0001419": "XLR", "HP:0001423": "XLD", "HP:0001427": "MT",
    "HP:0001450": "YL",
}


def parse_frequency(raw: str, default: float, shrink: float = 0.0) -> float:
    """shrink > 0: a count like 1/1 from a small case report is pulled toward `default` with that many
    pseudo-patients, (a + shrink x default) / (b + shrink). 1/1 is then not 'every patient has it'."""
    raw = (raw or "").strip()
    if not raw:
        return default
    if raw in FREQ_TERMS:
        return FREQ_TERMS[raw]
    try:
        if "/" in raw:
            a, b = raw.split("/")
            if float(b) <= 0:
                return default
            return (float(a) + shrink * default) / (float(b) + shrink)
        if raw.endswith("%"):
            return float(raw[:-1]) / 100.0
    except ValueError:
        pass
    return default


def onset_factor_table(age_years) -> np.ndarray:
    """P(feature has appeared by this age) for every onset code (index 0 = unknown -> 1.0)."""
    table = np.ones(len(ONSETS) + 1)
    if age_years is None:
        return table
    for t, code in ONSET_CODE.items():
        _, lo, hi = ONSETS[code - 1]
        if hi <= lo:
            table[code] = 1.0 if age_years >= lo else 0.0
        else:
            # assume most patients show the feature by the middle of its onset window
            table[code] = float(np.clip((age_years - lo) / (0.5 * (hi - lo)), 0.0, 1.0))
    return np.maximum(table, 0.05)  # onset ranges are rough; never fully rule out


def _read_table(path: str):
    """Yield dict rows from a tab-separated file whose header may start with '#'."""
    header = None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            if header is None:
                if line.startswith("#") and "\t" not in line:
                    continue  # metadata comment like "#date: ..."
                header = [h.strip().lower().replace("_", "") for h in line.lstrip("#").split("\t")]
                continue
            if line.startswith("#"):
                continue
            parts = line.split("\t")
            yield dict(zip(header, parts))


def parse_hpoa(hpoa: str, onto, cfg: Config):
    """Read phenotype.hpoa. Each annotation keeps its references (the papers/databases it came from).

    Returns ann {disease: [(term, freq, onset_code, refs)]}, nots {disease: [(term, refs)]},
    names, inheritance {disease: modes}, disease onset {disease: code},
    onset rows {disease: [(code, refs)]}.
    """
    ann, nots = defaultdict(list), defaultdict(list)
    names, inh, d_onset, onset_rows = {}, defaultdict(set), {}, defaultdict(list)
    for row in _read_table(hpoa):
        did = row.get("databaseid")
        term = onto.canonical(row.get("hpoid", ""))
        if not did or term not in onto:
            continue
        names.setdefault(did, row.get("diseasename", did))
        refs = tuple(r.strip() for r in row.get("reference", "").split(";") if r.strip())
        aspect = row.get("aspect", "P")
        if aspect == "I" and term in INHERITANCE:
            inh[did].add(INHERITANCE[term])
        elif aspect == "C" and term in ONSET_CODE:
            d_onset[did] = min(d_onset.get(did, 99), ONSET_CODE[term])
            onset_rows[did].append((ONSET_CODE[term], refs))
        elif aspect == "P" and onto.is_phenotype(term):
            if row.get("qualifier", "").strip().upper() == "NOT":
                nots[did].append((term, refs))
                continue
            f = parse_frequency(row.get("frequency", ""), cfg.default_freq, cfg.freq_shrink)
            oc = ONSET_CODE.get(onto.canonical(row.get("onset", "").strip()), 0)
            ann[did].append((term, f, oc, refs))
    return ann, nots, names, inh, d_onset, onset_rows


def propagate(onto, annotations) -> dict:
    """Carry each (term, freq, onset) annotation up to every ancestor, keeping the max frequency."""
    best = {}
    for term, f, oc in annotations:
        for anc in onto.ancestors(term):
            if not onto.is_phenotype(anc):
                continue
            if anc not in best or f > best[anc][0]:
                best[anc] = (f, oc)
    return best


class Knowledge:
    def __init__(self):
        self.onto: Ontology | None = None
        self.terms: list = []
        self.term_index: dict = {}
        self.diseases: list = []
        self.disease_names: list = []
        self.disease_index: dict = {}
        self.F = None                 # D x T propagated frequency (csr)
        self.O = None                 # D x T onset code of that annotation (csr, int8)
        self.disease_onset = None     # D onset code (int8)
        self.not_terms: dict = {}     # disease idx -> frozenset of excluded terms
        self.inheritance: list = []   # disease idx -> set of modes
        self.direct_terms: list = []  # disease idx -> list of directly annotated terms
        self.disease_genes: list = []
        self.gene_diseases: dict = {}

    # ------------------------------------------------------------------ build
    @classmethod
    def build(cls, obo: str, hpoa: str, genes_to_disease: str, cfg: Config | None = None) -> "Knowledge":
        cfg = cfg or Config()
        kb = cls()
        onto = Ontology.from_obo(obo)
        kb.onto = onto

        raw_ann, raw_nots, names, inh, d_onset, _ = parse_hpoa(hpoa, onto, cfg)
        ann = {d: [(t, f, oc) for t, f, oc, _ in lst] for d, lst in raw_ann.items()}   # disease -> [(term, freq, onset)]
        nots = {d: {t for t, _ in lst} for d, lst in raw_nots.items()}

        kb.diseases = sorted(ann)
        kb.disease_index = {d: i for i, d in enumerate(kb.diseases)}
        kb.disease_names = [names[d] for d in kb.diseases]
        kb.inheritance = [inh.get(d, set()) for d in kb.diseases]
        kb.disease_onset = np.array([d_onset.get(d, 0) % 99 for d in kb.diseases], dtype=np.int8)
        kb.not_terms = {kb.disease_index[d]: frozenset(s) for d, s in nots.items() if d in kb.disease_index}
        kb.direct_terms = [sorted({t for t, _, _ in ann[d]}) for d in kb.diseases]

        # propagate each annotation up to all ancestors, keeping the max frequency
        term_set = set()
        rows_data = []
        for d in kb.diseases:
            best = propagate(onto, ann[d])
            rows_data.append(best)
            term_set |= best.keys()
        kb.terms = sorted(term_set)
        kb.term_index = {t: i for i, t in enumerate(kb.terms)}

        indptr, idx, fdat, odat = [0], [], [], []
        for best in rows_data:
            cols = sorted((kb.term_index[t], v) for t, v in best.items())
            idx.extend(c for c, _ in cols)
            fdat.extend(v[0] for _, v in cols)
            odat.extend(v[1] for _, v in cols)
            indptr.append(len(idx))
        shape = (len(kb.diseases), len(kb.terms))
        kb.F = sparse.csr_matrix((np.array(fdat, np.float32), idx, indptr), shape=shape)
        kb.O = sparse.csr_matrix((np.array(odat, np.int8), idx, indptr), shape=shape)

        # genes
        gd = defaultdict(set)
        for row in _read_table(genes_to_disease):
            sym = row.get("genesymbol")
            did = row.get("diseaseid")
            assoc = row.get("associationtype", "MENDELIAN").upper()
            if sym and did in kb.disease_index and assoc == "MENDELIAN":
                gd[sym].add(kb.disease_index[did])
        kb.gene_diseases = {g: sorted(ds) for g, ds in gd.items()}
        kb.disease_genes = [[] for _ in kb.diseases]
        for g, ds in kb.gene_diseases.items():
            for d in ds:
                kb.disease_genes[d].append(g)
        return kb

    def with_onsets(self, onsets: dict) -> "Knowledge":
        """A copy with some diseases' typical onset replaced: {disease id: onset code (0 = unknown)}."""
        if not onsets:
            return self
        new = Knowledge.__new__(Knowledge)
        new.__dict__.update(self.__dict__)
        new.disease_onset = self.disease_onset.copy()
        for d, c in onsets.items():
            if d in self.disease_index:
                new.disease_onset[self.disease_index[d]] = c
        return new

    def with_annotations(self, ann: dict, nots: dict | None = None) -> "Knowledge":
        """A copy with some diseases' annotations replaced: ann {disease id: [(term, freq, onset)]}.

        Used for leave-one-paper-out and learned-frequency experiments (twentygenes/leakfree.py).
        Terms outside this knowledge base's vocabulary are dropped; the vocabulary is unchanged.
        """
        new = Knowledge.__new__(Knowledge)
        new.__dict__.update({k: v for k, v in self.__dict__.items() if k not in ("_colmean", "_breadth")})
        rows = sorted(self.disease_index[d] for d in ann if d in self.disease_index)
        if rows:
            R, T = self.F.shape
            idx, fd, od, indptr = [], [], [], [0]
            for r in rows:
                best = propagate(self.onto, ann[self.diseases[r]])
                cols = sorted((self.term_index[t], v) for t, v in best.items() if t in self.term_index)
                idx.extend(c for c, _ in cols)
                fd.extend(v[0] for _, v in cols)
                od.extend(v[1] for _, v in cols)
                indptr.append(len(idx))
            sel = sparse.csr_matrix((np.ones(len(rows)), (rows, rows)), shape=(R, R))
            place = sparse.csr_matrix((np.ones(len(rows)), (rows, np.arange(len(rows)))), shape=(R, len(rows)))
            NF = sparse.csr_matrix((np.array(fd, np.float32), idx, indptr), shape=(len(rows), T))
            NO = sparse.csr_matrix((np.array(od, np.float32), idx, indptr), shape=(len(rows), T))
            new.F = (self.F - sel @ self.F + place @ NF).tocsr().astype(np.float32)
            new.O = (self.O.astype(np.float32) - sel @ self.O.astype(np.float32) + place @ NO).tocsr()
            new.F.eliminate_zeros()
            new.O.eliminate_zeros()
            new.O = new.O.astype(np.int8)
            new.direct_terms = list(self.direct_terms)
            for r in rows:
                new.direct_terms[r] = sorted({t for t, _, _ in ann[self.diseases[r]] if t in self.term_index})
        if nots is not None:
            new.not_terms = dict(self.not_terms)
            for d, s in nots.items():
                if d in self.disease_index:
                    new.not_terms[self.disease_index[d]] = frozenset(s)
            new.__dict__.pop("_not_by_term", None)
            new.__dict__.pop("_plan_cache", None)   # plans include NOT diseases
        return new

    def with_gene_links(self, genes_to_disease: str, types) -> "Knowledge":
        """A copy whose gene -> disease links also include these association types (e.g. POLYGENIC,
        UNKNOWN). The decoy gene pool (gene_pool) stays the Mendelian one, so simulated patients and
        their candidate lists don't change."""
        new = Knowledge.__new__(Knowledge)
        new.__dict__.update(self.__dict__)
        new.pool_genes = self.gene_pool()
        gd = {g: set(ds) for g, ds in self.gene_diseases.items()}
        for row in _read_table(genes_to_disease):
            sym, did = row.get("genesymbol"), row.get("diseaseid")
            if sym and did in self.disease_index and row.get("associationtype", "").upper() in types:
                gd.setdefault(sym, set()).add(self.disease_index[did])
        new.gene_diseases = {g: sorted(ds) for g, ds in gd.items()}
        new.disease_genes = [[] for _ in self.diseases]
        for g, ds in new.gene_diseases.items():
            for d in ds:
                new.disease_genes[d].append(g)
        return new

    def with_rarity(self, rarity: dict) -> "Knowledge":
        """A copy with disease_common[d] = True where Mondo has the disease and doesn't tag it rare."""
        new = Knowledge.__new__(Knowledge)
        new.__dict__.update(self.__dict__)
        new.disease_common = np.array([rarity.get(d) is False for d in self.diseases], bool)
        return new

    def with_prevalence(self, prev: dict) -> "Knowledge":
        """A copy with disease_prev[d] = prevalence relative to the median known one (1 when unknown)."""
        new = Knowledge.__new__(Knowledge)
        new.__dict__.update(self.__dict__)
        vals = [prev[d] for d in self.diseases if d in prev]
        med = float(np.median(vals)) if vals else 1.0
        new.disease_prev = np.array([prev.get(d, med) / med for d in self.diseases], float)
        return new

    def save(self, path: str):
        with open(path, "wb") as fh:
            pickle.dump(self, fh, protocol=pickle.HIGHEST_PROTOCOL)

    @staticmethod
    def load(path: str) -> "Knowledge":
        with open(path, "rb") as fh:
            return pickle.load(fh)

    # ------------------------------------------------------------------ query
    def prob_matrices(self, rows, terms, age_years, cfg: Config):
        """P(symptom | disease) for each (row, term).

        Returns (p_yes, p_no): p_yes is used when the answer was "yes", p_no when it was "no".
        They differ only by the age adjustment: a missing symptom says little if the
        patient is younger than its usual onset.
        """
        rows = np.asarray(rows, dtype=int)
        R, T = len(rows), len(terms)
        if R == 0 or T == 0:
            P = np.zeros((R, T))
            return P, P.copy()
        chunk = 128   # bound memory: (rows x back-off columns) per chunk of terms
        if T > chunk:
            parts = [self.prob_matrices(rows, terms[i:i + chunk], age_years, cfg) for i in range(0, T, chunk)]
            return np.hstack([p[0] for p in parts]), np.hstack([p[1] for p in parts])

        # Each term's plan (its own column, back-off ancestor columns + weights, NOT diseases)
        # is computed once and cached. Then all columns come out in one dense slice and the
        # back-off max is done with numpy instead of Python loops.
        plans = [self._term_plan(t, cfg) for t in terms]
        needed = {}
        for ti, bcols, _, _ in plans:
            if ti >= 0:
                needed.setdefault(ti, len(needed))
            for c in bcols:
                needed.setdefault(int(c), len(needed))
        cols = list(needed)
        sub = self.F[rows]
        if cols:
            denseF = np.hstack([sub[:, cols].toarray(), np.zeros((R, 1))])     # last col = "absent"
            denseO = np.hstack([self.O[rows][:, cols].toarray(), np.zeros((R, 1), np.int8)])
        else:
            denseF, denseO = np.zeros((R, 1)), np.zeros((R, 1), np.int8)
        zero = denseF.shape[1] - 1

        direct = np.array([needed[ti] if ti >= 0 else zero for ti, _, _, _ in plans])
        P_direct = denseF[:, direct]
        OC = denseO[:, direct].astype(np.int8)

        # back off to ancestors when the disease is only annotated with something broader
        bj = np.concatenate([np.full(len(b), j) for j, (_, b, _, _) in enumerate(plans)]).astype(int)
        if len(bj):
            bc = np.concatenate([[needed[int(c)] for c in b] for _, b, _, _ in plans if len(b)]).astype(int)
            bw = np.concatenate([w for _, b, w, _ in plans if len(b)])
            # bj is sorted by term, so each term's back-off columns are contiguous: max per group
            starts = np.flatnonzero(np.r_[True, bj[1:] != bj[:-1]])
            P_back = np.zeros((R, T))
            P_back[:, bj[starts]] = np.maximum.reduceat(denseF[:, bc] * bw, starts, axis=1)
            OC_no = OC.copy()
            OC = np.where(P_back > P_direct, 0, OC).astype(np.int8)
            P = np.maximum(P_direct, P_back)
        else:
            P = P_direct.copy()
            OC_no = OC
        # "no" answers: by default the same probabilities as "yes". With backoff_for_no off, a
        # missing specific symptom only counts against a disease annotated with that symptom (or
        # something more specific), not one annotated with a broader parent - as in LIRICAL,
        # where an excluded term the disease isn't annotated with is near neutral.
        if cfg.backoff_for_no:
            Pn = P
        else:
            Pn, OC_no = P_direct.copy(), OC_no

        # explicit NOT annotations: the disease is documented to lack this feature
        for j, (_, _, _, nots) in enumerate(plans):
            if len(nots):
                hit = np.isin(rows, nots)
                P[hit, j] = 0.0
                if Pn is not P:
                    Pn[hit, j] = 0.0

        if not cfg.use_age or age_years is None:
            return P, Pn.copy()
        table = onset_factor_table(age_years)
        codes = np.where(OC > 0, OC, self.disease_onset[rows][:, None])
        codes_no = np.where(OC_no > 0, OC_no, self.disease_onset[rows][:, None])
        return P * np.maximum(table[codes], cfg.yes_age_floor), Pn * table[codes_no]

    def _term_plan(self, term, cfg: Config):
        """(own column or -1, back-off columns, back-off weights, diseases with a NOT on it). Cached."""
        ratio = cfg.backoff_mode == "ratio"
        key = (term, cfg.backoff_mode, cfg.ratio_min_depth, cfg.leak) if ratio else \
              (term, cfg.backoff_beta, cfg.backoff_max_steps, cfg.backoff_min_depth)
        cache = self.__dict__.setdefault("_plan_cache", {})
        if key in cache:
            return cache[key]
        onto = self.onto
        t = onto.canonical(term)
        ti = self.term_index.get(t, -1)
        bcols, bw = [], []
        if ratio:
            # LIRICAL-style partial match (idea from its published docs, our own code): a disease
            # annotated only with a broader term A still makes the asked term t likely in proportion
            # to how often t comes with A across all diseases:  P(t | D) ~ P(A | D) x bg(t) / bg(A).
            # Any ancestor down to ratio_min_depth counts (LIRICAL: any non-root common ancestor).
            if getattr(self, "_colmean", None) is None:
                self._colmean = np.asarray(self.F.mean(axis=0)).ravel()
            bg_t = max(cfg.leak, self._colmean[ti]) if ti >= 0 else cfg.leak
            for anc, k in onto.ancestor_distances(t).items():
                if k >= 1 and onto.depth(anc) >= cfg.ratio_min_depth:
                    ai = self.term_index.get(anc)
                    if ai is not None and self._colmean[ai] > 0:
                        bcols.append(ai)
                        bw.append(min(1.0, bg_t / self._colmean[ai]))
        else:
            for anc, k in onto.ancestor_distances(t).items():
                if 1 <= k <= cfg.backoff_max_steps and onto.depth(anc) >= cfg.backoff_min_depth:
                    ai = self.term_index.get(anc)
                    if ai is not None:
                        bcols.append(ai)
                        bw.append(cfg.backoff_beta ** k)
        if "_not_by_term" not in self.__dict__:
            nbt = {}
            for d, excl in self.not_terms.items():
                for x in excl:
                    nbt.setdefault(x, set()).add(d)
            self._not_by_term = nbt
        nots = set()
        for a in onto.ancestors(t):
            nots |= self._not_by_term.get(a, set())
        plan = (ti, np.array(bcols, int), np.array(bw, float), np.array(sorted(nots), int))
        cache[key] = plan
        return plan

    def __getstate__(self):  # don't pickle caches
        return {k: v for k, v in self.__dict__.items() if not k.startswith("_")}

    def breadth(self) -> np.ndarray:
        """Per disease: expected number of features (sum of its direct annotations' frequencies,
        at least 1) divided by the median over diseases. Used by Config.breadth_weight."""
        if self.__dict__.get("_breadth") is None:
            E = np.ones(len(self.diseases))
            for d, terms in enumerate(self.direct_terms):
                cols = [self.term_index[t] for t in terms if t in self.term_index]
                if cols:
                    E[d] = max(1.0, float(self.F[d, cols].sum()))
            self._breadth = E / np.median(E)
        return self._breadth

    def background(self, terms, cfg: Config) -> np.ndarray:
        """How often each symptom shows up across all rare diseases (the 'leak' rate).

        Matching a common symptom (developmental delay) is weak evidence; matching a rare,
        specific one (Lafora bodies) is strong. This is what stops diseases with hundreds of
        annotations from 'explaining' every patient.
        """
        if getattr(self, "_colmean", None) is None:
            self._colmean = np.asarray(self.F.mean(axis=0)).ravel()
        out = np.full(len(terms), cfg.leak)
        for j, t in enumerate(terms):
            ti = self.term_index.get(self.onto.canonical(t))
            if ti is not None:
                out[j] = max(cfg.leak, cfg.background_scale * self._colmean[ti])
        return np.minimum(out, 0.5)

    def gene_pool(self) -> list:
        """Known disease genes for decoys (the Mendelian set, even after with_gene_links)."""
        pool = self.__dict__.get("pool_genes")
        return list(pool) if pool is not None else sorted(self.gene_diseases)

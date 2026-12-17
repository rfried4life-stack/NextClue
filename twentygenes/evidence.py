"""Evidence about genes that is NOT a known disease: used to judge possible new diseases.

Optional inputs in data/ (each one is used if present):
  gnomad.v4.1.constraint_metrics.tsv  gene constraint (LOEUF): do healthy people tolerate broken copies?
  HMD_HumanPhenotype.rpt              MGI: what goes wrong in mice when the matching gene is knocked out
  rna_tissue_consensus.tsv(.zip)      Human Protein Atlas: which tissues the gene is active in

Mouse and tissue data are reduced to HPO organ systems (nervous system, heart, kidney...), because
for a gene with no known disease, "which organs it affects" is about as specific as evidence gets.
"""
from __future__ import annotations

import csv
import io
import os
import pickle
import zipfile

# MGI high-level Mammalian Phenotype terms -> HPO organ-system terms
MP_TO_HP = {
    "MP:0005367": ["HP:0000079"],                # renal/urinary system -> urinary system
    "MP:0005369": ["HP:0003011"],                # muscle -> musculature
    "MP:0005370": ["HP:0001392"],                # liver/biliary -> liver
    "MP:0005376": ["HP:0001939"],                # homeostasis/metabolism
    "MP:0005378": ["HP:0001507"],                # growth/size/body region -> growth
    "MP:0005385": ["HP:0001626"],                # cardiovascular
    "MP:0005386": ["HP:0000707"],                # behavior/neurological -> nervous system
    "MP:0003631": ["HP:0000707"],                # nervous system
    "MP:0005397": ["HP:0001871"],                # hematopoietic -> blood
    "MP:0005371": ["HP:0040064"],                # limbs/digits/tail -> limbs
    "MP:0005375": ["HP:0009124"],                # adipose tissue
    "MP:0005377": ["HP:0000598"],                # hearing/vestibular/ear -> ear
    "MP:0005379": ["HP:0000818"],                # endocrine/exocrine gland -> endocrine
    "MP:0005381": ["HP:0025031"],                # digestive/alimentary -> digestive
    "MP:0005382": ["HP:0000152"],                # craniofacial -> head or neck
    "MP:0005387": ["HP:0002715"],                # immune system
    "MP:0005388": ["HP:0002086"],                # respiratory
    "MP:0005389": ["HP:0000078"],                # reproductive -> genitourinary
    "MP:0005390": ["HP:0000924"],                # skeleton
    "MP:0005391": ["HP:0000478"],                # vision/eye
    "MP:0010771": ["HP:0001574"],                # integument
    "MP:0001186": ["HP:0001000"],                # pigmentation -> skin pigmentation
    "MP:0002006": ["HP:0002664"],                # neoplasm
    "MP:0005380": ["HP:0001197"],                # embryo -> prenatal development
}

# Human Protein Atlas tissue name keywords -> HPO organ-system terms
TISSUE_TO_HP = [
    (("cortex", "cerebell", "hippocamp", "hypothalam", "amygdala", "basal ganglia", "midbrain",
      "pons", "medulla", "spinal cord", "white matter", "choroid plexus", "brain", "thalamus"), ["HP:0000707"]),
    (("heart",), ["HP:0001626"]),
    (("kidney", "urinary bladder"), ["HP:0000079"]),
    (("liver", "gallbladder"), ["HP:0001392"]),
    (("skeletal muscle",), ["HP:0003011"]),
    (("skin",), ["HP:0001574"]),
    (("retina", "eye"), ["HP:0000478"]),
    (("bone marrow", "spleen", "lymph node", "thymus", "tonsil", "appendix"), ["HP:0001871", "HP:0002715"]),
    (("lung",), ["HP:0002086"]),
    (("testis", "ovary", "prostate", "endometrium", "epididymis", "seminal", "fallopian", "cervix", "vagina"),
     ["HP:0000078"]),
    (("adrenal", "thyroid", "pituitary", "parathyroid"), ["HP:0000818"]),
    (("colon", "duodenum", "esophagus", "stomach", "small intestine", "rectum", "pancreas", "salivary"),
     ["HP:0025031"]),
    (("adipose",), ["HP:0009124"]),
]


class GeneEvidence:
    def __init__(self):
        self.loeuf: dict = {}       # gene -> LOEUF (lower = less tolerant of broken copies)
        self.organs: dict = {}      # gene -> set of HPO organ-system terms
        self.sources: dict = {}     # gene -> set of {"mouse", "tissue"}
        self.notes: list = []

    def all_genes(self) -> set:
        return set(self.loeuf) | set(self.organs)

    def constraint_factor(self, gene: str, zygosity: str) -> float:
        """Prior multiplier for 'this gene causes a disease'."""
        if zygosity in ("hom", "comphet"):
            return 1.5      # two hits: recessive model, constraint matters less
        v = self.loeuf.get(gene)
        if v is None:
            return 1.0
        if v < 0.35:
            return 3.0
        if v < 0.6:
            return 2.0
        if v >= 1.0:
            return 0.6      # healthy people often carry broken copies: one hit is unlikely to cause disease
        return 1.0

    # ------------------------------------------------------------------ loading
    @classmethod
    def build(cls, data_dir: str) -> "GeneEvidence":
        ev = cls()
        gp = os.path.join(data_dir, "gnomad.v4.1.constraint_metrics.tsv")
        if os.path.exists(gp):
            ev._load_gnomad(gp)
        mp = os.path.join(data_dir, "HMD_HumanPhenotype.rpt")
        if os.path.exists(mp):
            ev._load_mouse(mp)
        for name in ("rna_tissue_consensus.tsv", "rna_tissue_consensus.tsv.zip"):
            tp = os.path.join(data_dir, name)
            if os.path.exists(tp):
                ev._load_tissue(tp)
                break
        return ev

    def _load_gnomad(self, path):
        with open(path, encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row.get("canonical") != "true" and row.get("mane_select") != "true":
                    continue
                try:
                    v = float(row["lof.oe_ci.upper"])
                except (ValueError, KeyError):
                    continue
                g = row["gene"]
                self.loeuf[g] = min(v, self.loeuf.get(g, 99.0))
        self.notes.append(f"gnomAD constraint: {len(self.loeuf)} genes")

    def _add(self, gene, organs, source):
        if organs:
            self.organs.setdefault(gene, set()).update(organs)
            self.sources.setdefault(gene, set()).add(source)

    def _load_mouse(self, path):
        n = 0
        with open(path, encoding="utf-8") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 5 or not parts[0]:
                    continue
                mps = [m.strip() for m in parts[4].replace(",", " ").split() if m.strip()]
                organs = {hp for m in mps for hp in MP_TO_HP.get(m, [])}
                if organs:
                    n += 1
                self._add(parts[0], organs, "mouse")
        self.notes.append(f"mouse phenotypes: {n} genes")

    def _load_tissue(self, path):
        if path.endswith(".zip"):
            with zipfile.ZipFile(path) as z:
                name = [n for n in z.namelist() if n.endswith(".tsv")][0]
                text = io.TextIOWrapper(z.open(name), encoding="utf-8")
                rows = list(csv.reader(text, delimiter="\t"))
        else:
            with open(path, encoding="utf-8") as fh:
                rows = list(csv.reader(fh, delimiter="\t"))
        header = [h.strip().lower() for h in rows[0]]
        gi = header.index("gene name")
        ti = header.index("tissue")
        vi = next(i for i, h in enumerate(header) if h in ("ntpm", "tpm", "nx"))
        per_gene: dict = {}
        for r in rows[1:]:
            try:
                per_gene.setdefault(r[gi], {})[r[ti].lower()] = float(r[vi])
            except (ValueError, IndexError):
                continue
        n = 0
        for g, tis in per_gene.items():
            vals = sorted(tis.values())
            median = vals[len(vals) // 2]
            organs = set()
            for t, v in tis.items():
                if v >= 10 and v >= 4 * max(median, 1.0):   # clearly enriched in this tissue
                    for keys, hps in TISSUE_TO_HP:
                        if any(k in t for k in keys):
                            organs.update(hps)
            if organs:
                n += 1
            self._add(g, organs, "tissue")
        self.notes.append(f"tissue enrichment: {n} genes")

    def save(self, path):
        with open(path, "wb") as fh:
            pickle.dump(self, fh, protocol=pickle.HIGHEST_PROTOCOL)

    @staticmethod
    def load(path):
        if not os.path.exists(path):
            return GeneEvidence()
        with open(path, "rb") as fh:
            return pickle.load(fh)

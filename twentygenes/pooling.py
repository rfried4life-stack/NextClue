"""Borrowing symptoms between related disease entries (subtype pooling).

Each OMIM / Orphanet / DECIPHER entry has its own profile. Many are thin (one case report), and a
gene's other entries, or the other numbered subtypes of the same clinical disease, describe much
of the same spectrum. Two ways to borrow:

  gene_pool  lambda: an entry's frequency for a symptom becomes
             max(own, lambda x the highest frequency among the OTHER entries of its gene(s))
             (allelic series: LMNA, FBN1, SCN1A...)
  group_pool lambda: the same, from the entries that share a small Mondo parent class with it
             (locus heterogeneity: Noonan 1-14, Joubert, primary ciliary dyskinesia...)

`*_max_terms` > 0 limits borrowing to thin entries (fewer directly annotated symptoms than that).
Borrowed symptoms get no onset of their own (the disease's typical onset is used). An entry's
explicit NOT annotations still win (prob_matrices zeroes them).

Leak-free use: pool AFTER the patient's paper has been removed from every entry, so nothing is
borrowed from the patient's own paper. `Pooler.apply(kb_raw, base, touched)` recomputes only the
entries whose own or borrowed rows changed.
"""
from __future__ import annotations

import re

import numpy as np
from scipy import sparse

_XREF = re.compile(r"^xref: (OMIM|Orphanet|DECIPHER):(\S+) \{[^}]*MONDO:equivalentTo")
_PREFIX = {"OMIM": "OMIM", "Orphanet": "ORPHA", "DECIPHER": "DECIPHER"}


def mondo_parents(path: str) -> tuple:
    """({disease id: set of Mondo parent ids}, {Mondo id: number of direct children})."""
    parents_of, xrefs, n_children = {}, {}, {}
    cur, ids, par, obsolete = None, [], set(), False

    def flush():
        if cur and not obsolete:
            parents_of[cur] = par
            for d in ids:
                xrefs.setdefault(d, set()).add(cur)
            for p in par:
                n_children[p] = n_children.get(p, 0) + 1
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("[Term]") or line.startswith("[Typedef]"):
                flush()
                cur, ids, par, obsolete = None, [], set(), False
            elif line.startswith("id: MONDO:"):
                cur = line[4:].strip()
            elif line.startswith("is_a: MONDO:"):
                par.add(line[6:19])
            elif line.startswith("is_obsolete: true"):
                obsolete = True
            elif line.startswith("xref: "):
                m = _XREF.match(line)
                if m:
                    ids.append(f"{_PREFIX[m.group(1)]}:{m.group(2)}")
        flush()
    out = {}
    for d, ms in xrefs.items():
        out[d] = set().union(*(parents_of.get(m, set()) for m in ms))
    return out, n_children


def group_siblings(kb, mondo_path: str, max_children: int = 60) -> list:
    """For each disease row: the rows sharing a Mondo parent class with at most max_children
    children (broad classes such as 'intellectual disability' are skipped)."""
    parents, n_children = mondo_parents(mondo_path)
    members = {}
    for i, d in enumerate(kb.diseases):
        for p in parents.get(d, ()):
            if n_children.get(p, 0) <= max_children:
                members.setdefault(p, []).append(i)
    sib = [set() for _ in kb.diseases]
    for rows in members.values():
        if len(rows) > 1:
            for r in rows:
                sib[r].update(rows)
    for r in range(len(sib)):
        sib[r].discard(r)
    return [sorted(s) for s in sib]


def gene_siblings(kb) -> list:
    """For each disease row: the other rows linked to any of its genes."""
    sib = [set() for _ in kb.diseases]
    for ds in kb.gene_diseases.values():
        if len(ds) > 1:
            for d in ds:
                sib[d].update(ds)
    for r in range(len(sib)):
        sib[r].discard(r)
    return [sorted(s) for s in sib]


class Pooler:
    def __init__(self, kb, cfg, mondo_path: str | None = None):
        self.cfg = cfg
        self.gene_lam = cfg.gene_pool
        self.group_lam = cfg.group_pool
        self.gene_sib = gene_siblings(kb) if self.gene_lam > 0 else [[] for _ in kb.diseases]
        self.group_sib = (group_siblings(kb, mondo_path, cfg.group_pool_max_children)
                          if self.group_lam > 0 and mondo_path else [[] for _ in kb.diseases])
        # rows whose pooled value depends on row r: r itself and everyone who borrows from it
        self.dependents = [set() for _ in kb.diseases]
        for r in range(len(kb.diseases)):
            for s in self.gene_sib[r]:
                self.dependents[s].add(r)
            for s in self.group_sib[r]:
                self.dependents[s].add(r)

    @property
    def active(self) -> bool:
        return self.gene_lam > 0 or self.group_lam > 0

    def _eligible(self, kb, r, max_terms):
        return max_terms <= 0 or len(kb.direct_terms[r]) < max_terms

    def pooled_rows(self, kb, rows):
        """Pooled F rows (csr, len(rows) x T) computed from kb's (unpooled) F."""
        F = kb.F
        out = []
        cfg = self.cfg
        for r in rows:
            row = F[r]
            if self.gene_lam > 0 and self.gene_sib[r] and self._eligible(kb, r, cfg.gene_pool_max_terms):
                row = row.maximum(F[self.gene_sib[r]].max(axis=0).tocsr() * self.gene_lam)
            if self.group_lam > 0 and self.group_sib[r] and self._eligible(kb, r, cfg.group_pool_max_terms):
                row = row.maximum(F[self.group_sib[r]].max(axis=0).tocsr() * self.group_lam)
            out.append(sparse.csr_matrix(row))
        return sparse.vstack(out).tocsr() if out else sparse.csr_matrix((0, F.shape[1]))

    def apply(self, kb_raw, base=None, touched_rows=None):
        """A copy of kb_raw with pooled F. With base (a pooled copy of the unmodified knowledge)
        and touched_rows (rows kb_raw changed), only the affected rows are recomputed."""
        if not self.active:
            return kb_raw
        from .knowledge import Knowledge
        if base is None or touched_rows is None:
            rows = [r for r in range(len(kb_raw.diseases)) if self.gene_sib[r] or self.group_sib[r]]
            ref = kb_raw
        else:
            rows = set(touched_rows)
            for r in touched_rows:
                rows |= self.dependents[r]
            rows = sorted(rows)
            ref = base
        # everything (onsets, NOT terms, O) from this patient's raw knowledge; only F is pooled.
        # Borrowed symptoms have no onset code in O, so the disease's typical onset is used.
        new = Knowledge.__new__(Knowledge)
        new.__dict__.update({k: v for k, v in kb_raw.__dict__.items() if not k.startswith("_")})
        new.__dict__.update({k: v for k, v in kb_raw.__dict__.items() if k in ("_not_by_term",)})
        if not rows:
            new.F = ref.F
            return new
        NF = self.pooled_rows(kb_raw, rows)
        R = len(kb_raw.diseases)
        sel = sparse.csr_matrix((np.ones(len(rows)), (rows, rows)), shape=(R, R))
        place = sparse.csr_matrix((np.ones(len(rows)), (rows, np.arange(len(rows)))), shape=(R, len(rows)))
        new.F = (ref.F - sel @ ref.F + place @ NF).tocsr().astype(np.float32)
        new.F.eliminate_zeros()
        return new

"""Minimal reader for the Human Phenotype Ontology (hp.obo)."""
from __future__ import annotations

from collections import deque

PHENOTYPIC_ABNORMALITY = "HP:0000118"


class Ontology:
    def __init__(self, names: dict, parents: dict, alt_ids: dict):
        self.names = names            # term -> label
        self.parents = parents        # term -> list of is_a parents
        self.alt_ids = alt_ids        # obsolete/alt id -> current id
        self._anc_cache: dict = {}
        self._dist_cache: dict = {}
        self._depth: dict = {}

    # ---------- loading ----------
    @classmethod
    def from_obo(cls, path: str) -> "Ontology":
        names, parents, alt_ids, replaced = {}, {}, {}, {}
        cur = None
        in_term = False
        with open(path, encoding="utf-8") as fh:
            for raw in fh:
                line = raw.strip()
                if line.startswith("["):
                    in_term = line == "[Term]"
                    cur = None
                    continue
                if not in_term or not line or ":" not in line:
                    continue
                key, _, val = line.partition(": ")
                val = val.split(" ! ")[0].strip()
                if key == "id":
                    cur = val
                    parents.setdefault(cur, [])
                elif cur is None:
                    continue
                elif key == "name":
                    names[cur] = val
                elif key == "is_a":
                    parents[cur].append(val.split()[0])
                elif key == "alt_id":
                    alt_ids[val] = cur
                elif key == "replaced_by":
                    replaced[cur] = val
        alt_ids.update(replaced)
        return cls(names, parents, alt_ids)

    # ---------- lookups ----------
    def canonical(self, term: str) -> str:
        seen = 0
        while term in self.alt_ids and seen < 5:
            term = self.alt_ids[term]
            seen += 1
        return term

    def __contains__(self, term: str) -> bool:
        return self.canonical(term) in self.parents

    def name(self, term: str) -> str:
        return self.names.get(self.canonical(term), term)

    def ancestor_distances(self, term: str) -> dict:
        """{ancestor: shortest is_a distance}, including the term itself at 0."""
        term = self.canonical(term)
        if term in self._dist_cache:
            return self._dist_cache[term]
        dist = {term: 0}
        queue = deque([term])
        while queue:
            t = queue.popleft()
            for p in self.parents.get(t, ()):
                if p not in dist:
                    dist[p] = dist[t] + 1
                    queue.append(p)
        self._dist_cache[term] = dist
        return dist

    def ancestors(self, term: str) -> frozenset:
        """All ancestors including the term itself."""
        term = self.canonical(term)
        if term not in self._anc_cache:
            self._anc_cache[term] = frozenset(self.ancestor_distances(term))
        return self._anc_cache[term]

    def is_phenotype(self, term: str) -> bool:
        return PHENOTYPIC_ABNORMALITY in self.ancestors(term)

    def depth(self, term: str) -> int:
        """Distance below 'Phenotypic abnormality' (0 = that term; -1 = outside it)."""
        term = self.canonical(term)
        if term not in self._depth:
            self._depth[term] = self.ancestor_distances(term).get(PHENOTYPIC_ABNORMALITY, -1)
        return self._depth[term]

    def implied(self, terms) -> set:
        """Everything a set of observed terms implies (each term plus all its ancestors)."""
        out = set()
        for t in terms:
            out |= self.ancestors(t)
        return out

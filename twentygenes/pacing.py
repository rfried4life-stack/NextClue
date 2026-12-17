"""How many more questions are likely needed before Twenty Genes is confident?

Confidence (Belief.confidence) means the leading genes are each >= stop_confidence (90%) likely
to be involved and no other specific gene is more than 10% likely.
The best predictor of how many questions remain is how far the top explanation is from that:
    gap = logit(0.9) - logit(top probability)
scripts/fit_pacing.py turns dev-split benchmark runs into data/pacing.json: for each gap band,
the chance of having become confident within k more questions (a Kaplan-Meier curve, which
also counts sessions that never got there). The recommendation is the median of that curve,
and the likely range its 25th-75th percentiles. When the curve never reaches 50%, Twenty Genes
says it may not get to 90% by questions alone.
"""
from __future__ import annotations

import json
import math
import os

import numpy as np

GAP_EDGES = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 99.0]
DEFAULT_TABLE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "pacing.json")
_TABLE = {}


def entropy(post) -> float:
    p = np.asarray(post, float)
    p = p[p > 0]
    return float(-(p * np.log(p)).sum())


def target_entropy(post, conf: float) -> float:
    """Entropy if the top explanation had probability `conf` and the rest kept their shape."""
    p = np.sort(np.asarray(post, float))[::-1]
    rest = p[1:]
    if rest.sum() <= 0:
        return 0.0
    rest = rest / rest.sum()
    return -(conf * math.log(conf)) + (1 - conf) * (entropy(rest) - math.log(1 - conf))


def gap_of(top_prob: float, conf: float) -> float:
    p = min(max(top_prob, 1e-6), conf - 1e-6)
    return math.log(conf / (1 - conf)) - math.log(p / (1 - p))


def quantile_times(table, gap):
    """(median, 25th, 75th percentile) questions to confidence for this gap; None = beyond the data."""
    edges = table["edges"]
    b = max(0, min(len(edges) - 2, int(np.searchsorted(edges, gap, side="right")) - 1))
    reach = 1 - np.asarray(table["curves"][b])           # P(confident within k = 1..H)

    def when(q):
        k = np.nonzero(reach >= q)[0]
        return int(k[0]) + 1 if len(k) else None

    return when(0.5), when(0.25), when(0.75)


def load_table(path=DEFAULT_TABLE):
    if path not in _TABLE:
        try:
            with open(path, encoding="utf-8") as fh:
                _TABLE[path] = json.load(fh)
        except (OSError, ValueError):
            _TABLE[path] = None
    return _TABLE[path]


def estimate_remaining(belief, next_gain: float, table=None):
    """Returns (estimate, low, high). estimate 0 = already confident; None = may not get there
    by questions alone within the fitted horizon (high None = the upper end is beyond it)."""
    cfg = belief.cfg
    top = belief.confidence()
    if top >= cfg.stop_confidence:
        return 0, 0, 0
    table = table or load_table()
    if table:
        return quantile_times(table, gap_of(top, cfg.stop_confidence))
    # no fitted table yet: rough information-based guess
    need = max(entropy(belief.post) - target_entropy(belief.post, cfg.stop_confidence), 0.0)
    est = max(1, min(30, math.ceil(need / max(next_gain, 0.02))))
    return est, max(1, est // 2), est * 2

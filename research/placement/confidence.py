"""Continuous decision scores for the frozen information and Gappa rules.

Each function returns {query_id: (species_id, score)}. At any cutoff t,
issue the proposed name only when species_id is nonempty and score >= t.
Use thresholds 0.60 and 0.95 respectively to reproduce the original rules.
The scores are evidence summaries on different scales. Neither estimates
the probability that a name is correct. Fit thresholds on development
data and evaluate the resulting decisions on independently held-out data.
"""

import csv
import hashlib
import math
from collections import defaultdict

import information
import numpy as np

UNRESOLVED = ("", 0.0)
GAPPA_THRESHOLD = 0.95


def _fraction(matched, possible):
    """Mirror the original multiplication test even at a rounding boundary."""
    t = information.THRESHOLD
    value = float(matched / possible)
    if matched < t * possible and value >= t:
        return math.nextafter(t, 0.0)
    if matched >= t * possible and value < t:
        return t
    return min(1.0, max(0.0, value))


def _information_score(words, seed, species, representatives, weights):
    """Repeat information._call without dropping low-scoring candidates."""
    if len(words) <= information.DRAW_SIZE:
        return UNRESOLVED
    weight = weights[words]
    possible = weight.sum()
    if possible <= 0:
        return UNRESOLVED
    selected = representatives[words]
    full = selected.T @ weight
    best = int(full.argmax())
    if full[best] <= 0 or np.count_nonzero(full >= full[best] - 1e-10) != 1:
        return UNRESOLVED
    rng = np.random.default_rng(seed)
    draws = rng.integers(len(words), size=(100, information.DRAW_SIZE))
    sampled = information._draw_matrix(draws, len(words))
    weighted = selected.multiply(weight[:, None]).tocsr()
    scores = (sampled @ weighted).toarray()
    denominator = weight[draws].sum()
    if denominator <= 0:
        return UNRESOLVED
    peak = scores.max(axis=1)
    wins = (scores[:, best] == peak) & (
        (scores >= peak[:, None] - 1e-10).sum(axis=1) == 1
    )
    # The full-query candidate remains fixed. No other species receives
    # credit if this candidate loses or ties a resampling trial.
    support = min(
        _fraction(full[best], possible),
        _fraction(peak[wins].sum(), denominator),
    )
    return (str(species[best]), support) if support > 0 else UNRESOLVED


def information_scores(ref, queries, labels):
    """Score each distinct observed word set using information.compare's seed."""
    model = information._model(ref, labels)
    cache, result = {}, {}
    for key, sequence in queries.items():
        words = information._words(sequence)
        signature = words.astype("<u4", copy=False).tobytes()
        if signature not in cache:
            digest = hashlib.blake2b(
                signature, digest_size=16, person=b"vec-info-v1"
            ).digest()
            seed = int.from_bytes(digest, "little")
            cache[signature] = _information_score(words, seed, *model)
        result[key] = cache[signature]
    return result


def gappa_scores(path):
    """Read Gappa per_query.tsv for this study's four-level taxon paths.

    Keep the original absolute species aLWR. Ancestor rows never contribute
    extra support. Match synthesis.gappa_calls' last-row handling of repeated
    species IDs. A query with no species rows remains in the result.
    """
    tax = defaultdict(dict)
    with open(path, newline="", encoding="utf-8-sig") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        if not {"name", "taxopath", "aLWR"}.issubset(rows.fieldnames or []):
            raise ValueError("Expected name, taxopath and aLWR in Gappa results")
        for row in rows:
            values = tax[row["name"]]
            route = row["taxopath"].split(";")
            if len(route) == 4:
                mass = float(row["aLWR"])
                if not math.isfinite(mass) or not -1e-5 <= mass <= 1.00001:
                    raise ValueError(f"Invalid Gappa species aLWR for {row['name']}")
                values[route[-1]] = min(1.0, max(0.0, mass))
    result = {}
    for query, values in tax.items():
        best = max(values.values(), default=0.0)
        winners = [name for name, mass in values.items() if mass == best]
        # Equal highest masses cannot break a tie. Preserve the frozen
        # rule's abstention even for conflicting multiple >=0.95 rows.
        if (
            best <= 0
            or len(winners) != 1
            or not winners[0]
            or sum(v >= GAPPA_THRESHOLD for v in values.values()) > 1
        ):
            result[query] = UNRESOLVED
        else:
            result[query] = winners[0], best
    return result

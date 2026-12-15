"""Information-weighted comparator for the 451 observed COX1 columns.

Inspired by Murali, Bhargava & Wright (2018), IDTAXA, Methods
https://doi.org/10.1186/s40168-018-0521-5
https://pmc.ncbi.nlm.nih.gov/articles/PMC6085705/

This independent Python baseline uses all training species and distinct
forward 8-mers. It omits DECIPHER's LearnTaxa and hierarchical tree descent.
For word w, f_w sums the fractions of records carrying w within each species.
We use log((S + 1)/(1 + f_w)) for S species. The extra numerator pseudocount
keeps weights nonnegative. Unseen query words carry the maximum weight but
can contribute only to the denominator. Each species gets one fixed training
representative with maximum total information weight, ties by reference ID.
This reduces the advantage of having many references but can miss diversity
or select an outlier. It does not estimate species occurrence frequencies.

We draw round(451**0.47) words with replacement from the distinct observed
words in each of 100 trials. Credit only a unique winning representative,
using the matched weight, divided across trials by total available weight.
Tied trials give no credit. Require the unique full-query winner to reach
0.60 both by this bootstrap measure and by its full-query weighted overlap.
These explicit safeguards and cutoff differ from the published algorithm.
The score measures stability and matched evidence, not calibrated correctness.
"""

import hashlib

import numpy as np

from comparators import _draw_matrix, _fit, _words

METHODS = ("information",)
DRAW_SIZE = round(451**0.47)
THRESHOLD = 0.60


def _model(ref, labels):
    species, classes, presence, _, _ = _fit(ref, labels)
    size = np.bincount(classes)
    frequency = presence @ (1.0 / size[classes])
    frequency = np.minimum(frequency, len(species))
    weights = np.log((len(species) + 1.0) / (1.0 + frequency))
    weights[weights < 1e-12] = 0.0
    totals = presence.T @ weights
    choice = np.full(len(species), -1, dtype=np.int32)
    # _fit constructs columns in sorted training-ID order.
    for i, c in enumerate(classes):
        if choice[c] < 0 or totals[i] > totals[choice[c]] + 1e-10:
            choice[c] = i
    return species, presence[:, choice].tocsr(), weights


def _call(words, seed, species, representatives, weights):
    if len(words) <= DRAW_SIZE:
        return ""
    weight = weights[words]
    possible = weight.sum()
    if possible <= 0:
        return ""
    selected = representatives[words]
    full = selected.T @ weight
    best = int(full.argmax())
    if (
        full[best] < THRESHOLD * possible
        or np.count_nonzero(full >= full[best] - 1e-10) != 1
    ):
        return ""
    rng = np.random.default_rng(seed)
    draws = rng.integers(len(words), size=(100, DRAW_SIZE))
    sampled = _draw_matrix(draws, len(words))
    weighted = selected.multiply(weight[:, None]).tocsr()
    scores = (sampled @ weighted).toarray()
    # Keep unmatched and tied trial weights in the denominator. A species
    # can win every trial while matching little of the available evidence.
    denominator = weight[draws].sum()
    peak = scores.max(axis=1)
    wins = (scores[:, best] == peak) & (
        (scores >= peak[:, None] - 1e-10).sum(axis=1) == 1
    )
    if denominator <= 0 or peak[wins].sum() < THRESHOLD * denominator:
        return ""
    return str(species[best])


def compare(
    ref: dict[str, str], queries: dict[str, str], labels: dict[str, str]
) -> dict[str, dict[str, str]]:
    """Return each query's selective prediction or a blank for abstention."""
    model = _model(ref, labels)
    cache, result = {}, {}
    for key, sequence in queries.items():
        words = _words(sequence)
        signature = words.astype("<u4", copy=False).tobytes()
        if signature not in cache:
            digest = hashlib.blake2b(
                signature, digest_size=16, person=b"vec-info-v1"
            ).digest()
            cache[signature] = _call(words, int.from_bytes(digest, "little"), *model)
        result[key] = {"information": cache[signature]}
    return result

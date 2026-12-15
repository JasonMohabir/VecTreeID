"""Independent literature-inspired baselines for the fixed COX1 benchmark.

compare(ref, queries, labels) takes 641-column aligned strings in reference
orientation and species IDs for the training records only. For BOTH sides,
use only the first 227 and last 224 columns. Unknowns, gaps and the hidden
middle interrupt words. Every query gets three species IDs or empty strings.
No query label, query name, taxonomic hierarchy or fitted cutoff is used.

nb8 adapts the RDP word-presence model in Wang et al. (2007), Methods,
https://pmc.ncbi.nlm.nih.gov/articles/PMC1950982/ . Here species replace
genera, with equal class priors, distinct forward 8-mers and no strand search.
nb8_boot80 retains its unique full-query winner only with at least 80 of 100
votes, each from floor(n/8) distinct-word indices drawn with replacement.
A tied trial or one containing no training vocabulary casts no vote.

word8_boot80 adapts the resampled nearest-reference principle of Edgar (2016),
https://doi.org/10.1101/074161 . For related implementation conventions see
https://torognes.github.io/vsearch/dev/commands/vsearch-sintax.1.html .
We draw 32 unique query words without replacement per trial, require >=2
shared words, and accept a trial only if all best references share a label.
We require 80 of ALL 100 votes, including failed trials in the denominator.
Both bootstrap methods are deterministic adaptations, not calls to RDP or
SINTAX software. Vote frequency measures resampling stability. Even 100
votes do not establish that the true species is represented in training.
"""

import hashlib

import numpy as np
from scipy.sparse import csr_matrix

METHODS = ("nb8", "nb8_boot80", "word8_boot80")
_VOCAB = 4**8
_DIGIT = np.full(256, -1, dtype=np.int32)
_DIGIT[list(b"ACGT")] = np.arange(4)
_SCALE = 4 ** np.arange(7, -1, -1, dtype=np.int32)


def _words(sequence):
    """Sorted set of forward words in the two observed windows."""
    if len(sequence) != 641:
        raise ValueError("Expected 641 aligned columns")
    ends = (sequence[:227] + "N" + sequence[-224:]).upper().encode("ascii")
    codes = _DIGIT[np.frombuffer(ends, dtype=np.uint8)]
    windows = np.lib.stride_tricks.sliding_window_view(codes, 8)
    return np.unique(windows[(windows >= 0).all(axis=1)] @ _SCALE)


def _fit(ref, labels):
    if not ref:
        raise ValueError("Empty reference set")
    ids = sorted(ref)
    if any(not isinstance(labels.get(k), str) or not labels[k].strip() for k in ids):
        raise ValueError("Every reference needs a nonempty species ID")
    species, classes = np.unique([labels[k] for k in ids], return_inverse=True)
    classes = classes.ravel()
    words = [_words(ref[k]) for k in ids]
    if any(not v.size for v in words):
        raise ValueError("A reference has no complete observable words")
    lengths = np.array([len(v) for v in words])
    entries = np.concatenate(words)
    # X[w,r] is binary. Multiplication sums document frequencies by species.
    x = csr_matrix(
        (np.ones(len(entries), np.int32), entries, np.r_[0, lengths.cumsum()]),
        shape=(len(ids), _VOCAB),
    ).T.tocsr()
    incidence = csr_matrix(
        (np.ones(len(ids)), (np.arange(len(ids)), classes)),
        shape=(len(ids), len(species)),
    )
    counts = (x @ incidence).tocsr()
    prior = (np.diff(x.indptr) + 0.5) / (len(ids) + 1)
    # log((n_cw + p_w)/(N_c + 1)) = log p_w + log1p(n_cw/p_w)
    #                                  - log1p(N_c)
    # Drop the class-independent log p_w term. Only nonzero class counts
    # need storage, avoiding a dense 65,536 by species lookup table.
    counts.data = np.log1p(counts.data / np.repeat(prior, np.diff(counts.indptr)))
    penalty = np.log1p(np.bincount(classes))
    return species, classes, x, counts, penalty


def _draw_matrix(draws, width):
    rows, size = draws.shape
    m = csr_matrix(
        (np.ones(draws.size, np.int32), draws.ravel(), np.arange(rows + 1) * size),
        shape=(rows, width),
    )
    m.sum_duplicates()
    return m


def _bayes(rng, gains, penalty, species):
    n = gains.shape[0]
    size = n // 8
    reps = 100 if size else 0
    # First row is the complete query. Following rows are bootstrap samples.
    drawn = rng.integers(0, n, size=(reps, size))
    columns = np.concatenate((np.arange(n), drawn.ravel()))
    samples = csr_matrix(
        (np.ones(columns.size), columns, np.r_[0, n + size * np.arange(reps + 1)]),
        shape=(reps + 1, n),
    )
    samples.sum_duplicates()
    gain = samples @ gains
    scores = gain.toarray()
    scores[0] -= n * penalty
    scores[1:] -= size * penalty
    winner = scores.argmax(axis=1)
    maximum = scores[np.arange(reps + 1), winner]
    # Suppress numerical ties rather than choosing by lexical species order.
    unique = (scores >= maximum[:, None] - 1e-9).sum(axis=1) == 1
    valid = unique & (np.diff(gain.indptr) > 0)
    if not valid[0]:
        return "", ""
    label = str(species[winner[0]])
    votes = np.count_nonzero(valid[1:] & (winner[1:] == winner[0]))
    return label, label if votes >= 80 else ""


def _word_vote(rng, presence, classes, species):
    n = presence.shape[0]
    if n < 32:
        return ""
    # Each row's 32 lowest random keys form a uniform subset.
    draws = np.argpartition(rng.random((100, n)), 31, axis=1)[:, :32]
    hits = (_draw_matrix(draws, n) @ presence).toarray()
    top = hits.argmax(axis=1)
    best = hits[np.arange(100), top]
    candidate = classes[top]
    mixed = ((hits == best[:, None]) & (classes[None, :] != candidate[:, None])).any(
        axis=1
    )
    votes = np.bincount(candidate[(best >= 2) & ~mixed], minlength=len(species))
    return str(species[votes.argmax()]) if votes.max() >= 80 else ""


def compare(
    ref: dict[str, str], queries: dict[str, str], labels: dict[str, str]
) -> dict[str, dict[str, str]]:
    """Fit on the supplied training fold. Blank strings denote abstention."""
    species, classes, x, counts, penalty = _fit(ref, labels)
    cache, output = {}, {}
    for key, seq in queries.items():
        words = _words(seq)
        signature = words.astype("<u4", copy=False).tobytes()
        if signature not in cache:
            if not len(words):
                calls = ("", "", "")
            else:
                # Same word set always receives the same draws, regardless
                # of record IDs, input order, fold size or duplicate queries.
                digest = hashlib.blake2b(
                    signature, digest_size=16, person=b"vec-words-v1"
                ).digest()
                seed = int.from_bytes(digest, "little")
                nb_rng, word_rng = [
                    np.random.default_rng(s)
                    for s in np.random.SeedSequence(seed).spawn(2)
                ]
                nb = _bayes(nb_rng, counts[words], penalty, species)
                calls = (*nb, _word_vote(word_rng, x[words], classes, species))
            cache[signature] = calls
        output[key] = dict(zip(METHODS, cache[signature]))
    return output

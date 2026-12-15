"""BayesANT-inspired two-level comparator for aligned COI observations.

This is an independent empirical-Bayes baseline, not the BayesANT package.
Each retained reference record is one observation. Within the catalogue
and again within each genus, Pitman-Yor predictive weights allocate mass to
seen groups and a previously unseen group (discount 1/2, concentration 1).
At each site the global categorical distribution has 1/2 count per base.
Genus and species counts each borrow one observation from their parent.
A new species uses its genus distribution. A new genus uses the global one.

Only the first 227 and last 224 columns enter the model. Missing observations
contribute no likelihood factor. The independent-site likelihood, reuse of
child records in parent estimates, and catalogue sampling assumptions mean
these model probabilities require external calibration before interpretation.
"""

import numpy as np
from scipy.special import logsumexp

_SITES = 451
_DISCOUNT = 0.5
_CONCENTRATION = 1.0
_CUTOFF = 0.95
_BASE = np.full(256, 255, dtype=np.uint8)
_BASE[list(b"ACGT")] = np.arange(4)
_BASE[list(b"N-?")] = 4


def _encode(seqs):
    fragments = []
    for key, seq in seqs.items():
        if len(seq) != 641:
            raise ValueError(f"{key!r} needs 641 aligned characters")
        fragments.append(str(seq[:227]) + str(seq[-224:]))
    data = "".join(fragments).upper().encode("ascii")
    codes = _BASE[np.frombuffer(data, dtype=np.uint8)].reshape(len(seqs), _SITES)
    if np.any(codes == 255):
        raise ValueError("Observed positions must be A, C, G, T, N, - or ?")
    return codes


def _priors(n_species, parent, n_genera):
    """Order of outcomes: species, unseen species in each genus, new genus."""
    d, theta = _DISCOUNT, _CONCENTRATION
    genus_n = np.bincount(parent, weights=n_species, minlength=n_genera)
    genus_k = np.bincount(parent, minlength=n_genera)
    denom = n_species.sum() + theta
    # Observed genus weight divided by the within-genus normalizer.
    factor = (genus_n - d) / (denom * (genus_n + theta))
    known = factor[parent] * (n_species - d)
    novel_s = factor * (theta + d * genus_k)
    novel_g = (theta + d * n_genera) / denom
    return np.r_[known, novel_s, novel_g]


def _fit(ref, labels):
    if not ref:
        raise ValueError("At least one labelled reference is required")
    ancestry = {}
    names = []
    for tip in ref:
        row = labels.get(tip)
        if not row or not row.get("species") or not row.get("genus"):
            raise ValueError(f"Missing species or genus for {tip!r}")
        species, genus = str(row["species"]), str(row["genus"])
        if ancestry.setdefault(species, genus) != genus:
            raise ValueError(f"Inconsistent genus for species {species!r}")
        names.append(species)
    taxa = sorted(ancestry)
    genera = sorted(set(ancestry.values()))
    k, g = len(taxa), len(genera)
    sid = {s: i for i, s in enumerate(taxa)}
    gid = {name: i for i, name in enumerate(genera)}
    parent = np.array([gid[ancestry[s]] for s in taxa])
    group = np.array([sid[s] for s in names])
    prior = _priors(np.bincount(group, minlength=k), parent, g)

    # Count each observed column once per reference. A missing base changes
    # the denominator of that column only, never the number of records.
    base = _encode(ref)
    probs = np.zeros((k + g + 1, _SITES, 4), dtype=np.float64)
    species_p, genus_p, global_p = probs[:k], probs[k : k + g], probs[-1]
    np.add.at(species_p, (group[:, None], np.arange(_SITES), base % 4), base < 4)
    np.add.at(genus_p, parent, species_p)
    global_p[:] = genus_p.sum(axis=0) + 0.5
    global_p /= global_p.sum(axis=-1, keepdims=True)
    genus_p += global_p
    genus_p /= genus_p.sum(axis=-1, keepdims=True)
    species_p += genus_p[parent]
    species_p /= species_p.sum(axis=-1, keepdims=True)
    np.log(probs, out=probs)
    return taxa, genera, parent, np.log(prior), probs.reshape(k + g + 1, -1)


def compare(ref, queries, labels):
    """Return model-based species/genus decisions and unseen mass per query.

    All inputs are dictionaries. Values in ref and queries are aligned 641-bp
    strings. labels maps reference IDs to species IDs and genus names. Extra
    metadata for held-out tips is ignored. Blank names denote abstention.
    """
    taxa, genera, parent, log_prior, log_p = _fit(ref, labels)
    k, g = len(taxa), len(genera)
    q = _encode(queries)
    keys = list(queries)
    output = {}
    # A dense matrix product sums log scores at observed bases for every
    # outcome simultaneously. Missing positions have four zero entries.
    for start in range(0, len(keys), 256):
        block = q[start : start + 256]
        seen = block[:, :, None] == np.arange(4)
        design = seen.reshape(len(block), -1).astype(np.float64)
        logits = design @ log_p.T
        logits += log_prior
        logits -= logsumexp(logits, axis=1, keepdims=True)
        np.exp(logits, out=logits)
        for i, p in enumerate(logits):
            # A known genus remains plausible even if its species is absent.
            pg = np.bincount(parent, weights=p[:k], minlength=g) + p[k : k + g]
            s, j = int(np.argmax(p[:k])), int(np.argmax(pg))
            has_data = bool(seen[i].any())
            output[keys[start + i]] = {
                "py_species": taxa[s] if has_data and p[s] >= _CUTOFF else "",
                "py_genus": genera[j] if has_data and pg[j] >= _CUTOFF else "",
                "py_missing": float(np.clip(p[k:].sum(), 0.0, 1.0)),
            }
    return output

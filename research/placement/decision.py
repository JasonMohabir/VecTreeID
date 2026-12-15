"""Five disjoint outcomes for the nearest candidate. Fits only on non-Culicidae.

The prior adjustment assumes stable evidence conditional on representation.
The fitted probabilities are research estimates, not field error guarantees.
"""

import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import softmax

from engine import load, vector

CLASSES = (
    "candidate",
    "other_known_same_genus",
    "other_known",
    "missing_same_genus",
    "missing_other",
)


def transform(row, use_tree):
    features = list(vector(row, use_tree))
    features.extend(
        [
            math.log1p(float(row["genus_gap"])),
            math.log1p(float(row["tied"])),
            float(bool(row["nearest"])),
            float(bool(row["genus"])),
        ]
    )
    if use_tree:
        features.append(float(row["genus_support"]))
    return np.array(features)


def outcome(r):
    same = r["genus"] and r["genus"] == r["truth_genus"]
    if not int(r["known"]):
        return 3 if same else 4
    if r["nearest"] == r["truth"] and same:
        return 0
    return 1 if same else 2


def logits(r, model):
    x = (transform(r, model["tree"]) - model["mean"]) / model["scale"]
    z = np.asarray(model["coef"]) @ x + model["intercept"]
    if not r["nearest"]:
        z[0] = -np.inf
    if not r["genus"]:
        z[[0, 1, 3]] = -np.inf
    return z


def probabilities(r, model, prior=0.5):
    if not 0 < prior < 1:
        raise ValueError("Missing-species prior must lie strictly between zero and one")
    z = logits(r, model) / model["temperature"]
    z[3:] += math.log(prior / (1 - prior))
    p = softmax(z)
    return dict(
        p_candidate=float(p[0]),
        p_genus=float(p[0] + p[1] + p[3]),
        p_missing=float(p[3] + p[4]),
        p_missing_in_genus=float(p[3]),
    )


def select(r, probs, threshold=0.95):
    import re

    if not 0.5 < threshold <= 1:
        raise ValueError("Expected threshold in (0.5, 1]")
    if r["observed"] != 451 or r["total"] < 0.9998:
        return "defer", "", "incomplete_evidence"
    named = re.fullmatch(r"[A-Z][a-z]+ [a-z][a-z-]+", r["candidate"])
    if named and r["nearest"] and probs["p_candidate"] >= threshold:
        return "species", r["candidate"], "candidate_supported"
    if r["genus"] and probs["p_genus"] >= threshold:
        return "genus", r["genus"], "only_genus_supported"
    return "defer", "", "insufficient_support"


def fit(data, tree):
    from sklearn.linear_model import LogisticRegression

    x = np.stack([transform(r, tree) for r in data])
    y = np.array([outcome(r) for r in data])
    if set(y) != set(range(len(CLASSES))):
        raise ValueError("Missing training class")
    mu, scale = x.mean(axis=0), x.std(axis=0)
    scale[scale < 1e-10] = 1
    w = weights(y)
    model = LogisticRegression(C=0.1, max_iter=3000, tol=1e-8)
    model.fit((x - mu) / scale, y, sample_weight=w)
    return dict(
        tree=tree,
        mean=mu.tolist(),
        scale=scale.tolist(),
        coef=model.coef_.tolist(),
        intercept=model.intercept_.tolist(),
    )


def weights(y):
    missing = y >= 3
    return np.where(missing, 0.5 / missing.mean(), 0.5 / (1 - missing.mean()))


def train():
    from scipy.optimize import minimize_scalar
    from scipy.special import log_softmax

    from learn import dataset

    d = dataset("development")
    lookup = {r["species"]: r["genus"] for r in load("../met.json").values()}
    for r in d:
        r["truth_genus"] = lookup[r["truth"]]
    groups = np.array(
        [int(hashlib.sha256(r["truth"].encode()).hexdigest(), 16) % 5 for r in d]
    )
    y = np.array([outcome(r) for r in d])
    w = weights(y)
    output = dict(
        classes=CLASSES, development_counts=np.bincount(y).tolist(), reference_prior=0.5
    )
    for key, tree in [("distance", False), ("placement", True)]:
        out = np.empty((len(d), len(CLASSES)))
        for i in range(5):
            model = fit([r for j, r in enumerate(d) if groups[j] != i], tree)
            for j in np.where(groups == i)[0]:
                out[j] = logits(d[j], model)

        def loss(t):
            return -float(
                np.average(
                    log_softmax(out / t, axis=1)[np.arange(len(y)), y], weights=w
                )
            )

        t = minimize_scalar(loss, bounds=(0.2, 5.0), method="bounded").x
        output[key] = dict(
            fit(d, tree), temperature=t, oof_before=loss(1), oof_after=loss(t)
        )
        print(key, output["development_counts"], t, loss(1), loss(t))
    Path("decision.json").write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    train()

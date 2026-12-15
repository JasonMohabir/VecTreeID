"""Fit only on the nonmosquito families. The evaluation loaders live separately."""

import json
from collections import Counter
from hashlib import sha256

import numpy as np
from sklearn.linear_model import LogisticRegression

from engine import P, load, modelscore, table, vector


def rows(p):
    rows = table(p / "features.tsv")
    for r in rows:
        for k in r:
            if k not in ["query", "nearest", "candidate", "genus"]:
                r[k] = float(r[k])
    return rows


def dataset(scope):
    out = []
    for p in sorted(P(scope).glob("*[0-4]")):
        truth = load(p / "truth.json")
        for r in rows(p):
            t = truth[r["query"]]
            if not t["named"]:
                continue
            if (scope == "development") == (t["family"] == "Culicidae"):
                raise ValueError("Family leakage")
            r.update(
                truth=t["species"],
                label=t["name"],
                known=int(t["train"] > 0),
                design=p.name[:-1],
                fold=p.name[-1],
            )
            if not r["known"] and r["design"] != "absent":
                continue
            out.append(r)
    return out


def fit(d, usetree):
    d = [r for r in d if r["nearest"]]
    x = np.stack([vector(r, usetree) for r in d])
    y = np.array([r["nearest"] == r["truth"] for r in d], dtype=int)
    key = Counter((r["known"], r["truth"]) for r in d)
    counts = Counter(r["known"] for r in d)
    tax = Counter(i for i, k in key)
    w = np.array(
        [
            0.25
            * len(d)
            * (
                1 / counts[r["known"]]
                + 1 / (tax[r["known"]] * key[r["known"], r["truth"]])
            )
            for r in d
        ]
    )
    mu = x.mean(axis=0)
    std = x.std(axis=0)
    std[std == 0] = 1
    model = LogisticRegression(C=0.1, max_iter=1500).fit(
        (x - mu) / std, y, sample_weight=w
    )
    return dict(
        tree=usetree,
        coef=model.coef_[0].tolist(),
        bias=float(model.intercept_[0]),
        mean=mu.tolist(),
        scale=std.tolist(),
    )


def train():
    d = [r for r in dataset("development") if r["design"] in ("record", "absent")]
    print("Development", Counter(r["design"] for r in d))
    groups = np.array([int(sha256(r["truth"].encode()).hexdigest(), 16) % 5 for r in d])
    models = {}
    for key, use in [("distance", False), ("combined", True)]:
        z = np.zeros(len(d))
        for i in range(5):
            m = fit([r for j, r in enumerate(d) if groups[j] != i], use)
            for j in np.where(groups == i)[0]:
                if d[j]["nearest"]:
                    z[j] = modelscore(d[j], m)
        known = np.array([bool(r["known"]) for r in d])
        good = np.array([r["nearest"] == r["truth"] for r in d])
        feasible = []
        for th in np.linspace(0.001, 1, 1000):
            issued = z >= th
            correct = (issued & good).sum()
            error = (issued & known & ~good).sum() / max(1, (issued & known).sum())
            missing = (issued & ~known).sum() / (~known).sum()
            if error <= 0.05 and missing <= 0.05:
                feasible.append(
                    (int(correct), -float(missing), -float(error), float(th))
                )
        result = max(feasible)
        print(key, result)
        models[key] = dict(fit(d, use), threshold=result[3])
    P("models.json").write_text(json.dumps(models, indent=2))


if __name__ == "__main__":
    train()

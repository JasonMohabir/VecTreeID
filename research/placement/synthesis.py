"""Species-level stacking with taxon-blocked selection on nonmosquito development data."""

import hashlib
import json
import math
import re
import subprocess
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.special import expit

from engine import fa, table, vector

VOTES = ["gappa95", "nb8", "nb8_boot80", "word8_boot80", "information", "py_species"]


def gappa_calls(path):
    tax = defaultdict(dict)
    for r in table(path):
        route = r["taxopath"].split(";")
        row = tax[r["name"]]
        if len(route) == 4:
            row[route[-1]] = float(r["aLWR"])
    out = {}
    for q, values in tax.items():
        passed = [k for k, v in values.items() if v >= 0.95]
        out[q] = {"gappa95": passed[0] if len(passed) == 1 else ""}
    return out


def evidence(ref, qpath, jp, meta, out, policy="synthesis"):
    import comparators
    import information
    import novelty

    inputs = fa(ref)
    queries = fa(qpath)
    labels = {k: meta[k]["species"] for k in inputs}
    if policy == "information":
        return information.compare(inputs, queries, labels)
    out.mkdir()
    with (out / "taxa.tsv").open("w") as f:
        for k in inputs:
            r = meta[k]
            print(
                k,
                ";".join(
                    [
                        "Diptera",
                        r["family"] or "unassigned_family",
                        r["genus"] or "unassigned_genus",
                        r["species"],
                    ]
                ),
                sep="\t",
                file=f,
            )
    with (out / "assign.log").open("w") as f:
        subprocess.run(
            [
                "gappa",
                "examine",
                "assign",
                "--taxon-file",
                str(out / "taxa.tsv"),
                "--jplace-path",
                str(jp),
                "--per-query-results",
                "--out-dir",
                str(out),
            ],
            check=True,
            stdout=f,
            stderr=subprocess.STDOUT,
        )
    calls = gappa_calls(out / "per_query.tsv")
    if set(calls) != set(queries):
        raise ValueError("Gappa and query sets differ")
    if policy == "gappa95":
        return calls
    for method in [comparators, information, novelty]:
        results = method.compare(inputs, queries, meta if method is novelty else labels)
        for q in queries:
            calls[q].update(results[q])
    return calls


def features(r):
    x = list(vector(r, True))
    k = r["nearest"]
    for field in VOTES:
        x.extend([float(r[field] == k), float(bool(r[field]))])
    x.extend([float(r["py_missing"]), math.log1p(r["genus_gap"]), r["genus_support"]])
    return np.array(x)


def score(r, model):
    if not r["nearest"] or r["total"] < 0.9998 or r["observed"] != 451:
        return 0.0
    x = (features(r) - model["mean"]) / model["scale"]
    return float(expit(x @ model["coef"] + model["bias"]))


def accepted(r, model):
    return bool(
        re.fullmatch("[A-Z][a-z]+ [a-z][a-z-]+", r["candidate"])
        and score(r, model) >= model["threshold"]
    )


def fit(d):
    from sklearn.linear_model import LogisticRegression

    x = np.stack([features(r) for r in d])
    mu, scale = x.mean(axis=0), x.std(axis=0)
    scale[scale < 1e-8] = 1.0
    y = np.array([int(r["nearest"] == r["truth"]) for r in d])
    present = np.array([int(r["known"]) for r in d])
    weight = np.where(present, 0.5 / present.mean(), 0.5 / (1 - present.mean()))
    m = LogisticRegression(C=0.05, max_iter=2000, tol=1e-8).fit(
        (x - mu) / scale, y, sample_weight=weight
    )
    return dict(
        mean=mu.tolist(),
        scale=scale.tolist(),
        coef=m.coef_[0].tolist(),
        bias=float(m.intercept_[0]),
    )


def train():
    from benchmark import extra
    from learn import dataset

    d = dataset("development")
    by_fold = {p.name: extra(p) for p in sorted(Path("development").glob("*[0-4]"))}
    for r in d:
        r.update(by_fold[r["design"] + r["fold"]][r["query"]])
    present = np.array([bool(r["known"]) for r in d])
    correct = np.array([r["truth"] == r["nearest"] for r in d])
    eligible = np.array(
        [bool(re.fullmatch("[A-Z][a-z]+ [a-z][a-z-]+", r["candidate"])) for r in d]
    )
    group = np.array(
        [int(hashlib.sha256(r["truth"].encode()).hexdigest(), 16) % 5 for r in d]
    )
    scores = np.zeros(len(d))
    for i in range(5):
        model = fit([r for j, r in enumerate(d) if group[j] != i and r["nearest"]])
        for j in np.where(group == i)[0]:
            scores[j] = score(d[j], model)
    # Select the largest represented correct count with both error rates <=5%
    # in the development predictions only. Keep ties intact.
    feasible = []
    for th in np.arange(1, 1001) / 1000:
        issued = (scores >= th) & eligible
        n = int(sum(issued & correct))
        risk = sum(issued & present & ~correct) / max(1, sum(issued & present))
        missing = sum(issued & ~present) / sum(~present)
        if risk <= 0.05 and missing <= 0.05:
            feasible.append((n, -float(missing), -float(risk), float(th)))
    n, neg_f, neg_r, threshold = max(feasible)
    m = fit([r for r in d if r["nearest"]])
    m.update(
        threshold=threshold,
        development=dict(
            n=len(d), correct=n, missing_call_rate=-neg_f, known_risk=-neg_r
        ),
    )
    print(m["development"], threshold)
    Path("synthesis.json").write_text(json.dumps(m, indent=2) + "\n")


if __name__ == "__main__":
    train()

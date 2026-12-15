"""Score the fixed models and freeze thresholds on previously used mosquito folds."""

import argparse
import json
import re
from collections import Counter
from pathlib import Path

import information
import numpy as np
from acquire import BINOMIAL, read, save
from confidence import gappa_scores, information_scores
from engine import encode, fa, load
from scipy.spatial.distance import cdist
from synthesis import gappa_calls

ARMS = ["release", "refit", "backed", "extended", "traceable"]
RANKS = ["gappa", "information", "agreement", "separation"]
DEFAULTS = {"gappa": 0.95, "information": 0.60, "agreement": 1.0, "separation": 2.0}
TARGET = 0.99


def score(ref, q, labels, path):
    ids = {k: labels[k]["species"] for k in ref}
    named = {ids[k] for k in ref if re.fullmatch(BINOMIAL, labels[k]["name"])}
    g = gappa_scores(path)
    w = information_scores(ref, q, ids)
    oldg = gappa_calls(path)
    oldw = information.compare(ref, q, ids)
    assert set(g) == set(w) == set(q)
    mat = encode(list(ref.values()))
    species = np.array(list(ids.values()))
    data = {}
    for start in range(0, len(q), 150):
        keys = list(q)[start : start + 150]
        query = encode([q[k] for k in keys])
        dist = np.rint(cdist(query, mat, "hamming") * 451).astype(int)
        for k, d in zip(keys, dist, strict=True):
            g_id, gs = g[k]
            i_id, iscore = w[k]
            assert (g_id if gs >= 0.95 else "") == oldg[k]["gappa95"], k
            assert (i_id if iscore >= 0.60 else "") == oldw[k]["information"], k
            if g_id not in named:
                g_id = ""
            if i_id not in named:
                i_id = ""
            first = int(d.min())
            tied = set(species[d == first])
            nearest = str(next(iter(tied))) if len(tied) == 1 else ""
            other = int(d[species != nearest].min()) if nearest else first
            ga = g_id if gs >= 0.95 else ""
            wa = i_id if iscore >= 0.60 else ""
            # The two classifiers have different native cutoffs. At ratio one both must pass.
            agree = g_id if g_id and g_id == i_id else ""
            gap = nearest if nearest and nearest in (ga, wa) and first <= 13 else ""
            data[k] = dict(
                gappa_id=g_id,
                gappa_score=gs,
                information_id=i_id,
                information_score=iscore,
                agreement_id=agree,
                agreement_score=min(gs / 0.95, iscore / 0.60),
                separation_id=gap,
                separation_score=(other - first) / max(first, 1),
                nearest=nearest,
                d1=first,
                d2=other,
                tied=len(tied),
            )
    return data


def issue(r, method, threshold):
    return r[method + "_id"] if float(r[method + "_score"]) >= threshold else ""


def frontier(data, method):
    groups = Counter()
    correct = Counter()
    absent = Counter()
    for r in data:
        if not r[method + "_id"]:
            continue
        s = float(r[method + "_score"])
        groups[s] += 1
        correct[s] += int(r[method + "_id"] == r["truth"] and bool(r["known"]))
        absent[s] += int(not r["known"])
    n = c = f = 0
    for s in sorted(groups, reverse=True):
        n += groups[s]
        c += correct[s]
        f += absent[s]
        yield dict(
            cutoff=s,
            calls=n,
            correct=c,
            missing_calls=f,
            precision=c / n,
            coverage=n / len(data),
        )


def calibrate(study, repo):
    labels = load(repo / "research/placement/labels.json")
    test = {
        r["arm"] + r["query"]: r
        for r in read(repo / "research/evidence/placement/report/predictions.tsv")
        if r["arm"] in ("novel", "absent")
    }
    result = []
    for arm in ("novel", "absent"):
        for i in range(5):
            folder = Path("test") / (arm + str(i))
            p = study / folder
            evidence = score(
                fa(p / "ref.fa"),
                fa(p / "queries.fa"),
                labels,
                study / "gappa" / folder / "per_query.tsv",
            )
            for k, z in evidence.items():
                if arm + k not in test:
                    continue
                t = test[arm + k]
                assert (
                    issue(z, "gappa", 0.95) == t["gappa95"]
                    and issue(z, "information", 0.60) == t["information"]
                )
                result.append(
                    dict(
                        query=k,
                        arm=arm,
                        fold=i,
                        truth=t["truth"],
                        known=int(t["known"]),
                        **z,
                    )
                )
    assert len(result) == 1235
    save("report/calibration.tsv", result)
    params = {}
    for m in RANKS:
        feasible = [x for x in frontier(result, m) if x["precision"] >= TARGET]
        params[m] = max(feasible, key=lambda x: x["calls"]) if feasible else None
    Path("report/frozen.json").write_text(json.dumps(params, indent=2) + "\n")
    print(params)


def evaluate(arm):
    folder = Path(arm)
    taxa = {r["taxon"]: r for r in read("report/labels.tsv")}
    ref = fa(folder / "ref.fa")
    ids = {
        r.split("\t")[0]: r.strip().split(";")[-1]
        for r in (folder / "taxa.tsv").read_text().splitlines()
    }
    labels = {k: taxa[ids[k]] for k in ref}
    available = set(ids.values())
    q = fa("queries.fa")
    evidence = score(ref, q, labels, folder / "per_query.tsv")
    th = load("report/frozen.json")
    data = []
    for r in read("report/panel.tsv"):
        if r["status"] != "ok":
            continue
        z = evidence[r["query"]]
        row = dict(
            arm=arm,
            query=r["query"],
            truth=r["truth"],
            known=int(r["truth"] in available),
            **z,
        )
        for m in RANKS:
            row[m] = issue(z, m, DEFAULTS[m])
            row[m + "_cal"] = issue(z, m, th[m]["cutoff"]) if th[m] else ""
        data.append(row)
    assert len(data) == len(q)
    save(folder / "predictions.tsv", data)
    print(arm, len(data))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", type=Path)
    parser.add_argument("--repo", type=Path)
    parser.add_argument("--arm", choices=ARMS)
    opt = parser.parse_args()
    if opt.arm:
        evaluate(opt.arm)
    else:
        calibrate(opt.study, opt.repo)

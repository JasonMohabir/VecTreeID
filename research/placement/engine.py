"""COX1 prototype. Unrooted tree-neighborhood evidence and selective reporting."""

import csv
import json
import math
import re
import subprocess
from collections import Counter
from pathlib import Path as P

import numpy as np
from Bio import SeqIO
from ete3 import Tree
from scipy.spatial.distance import cdist
from scipy.special import expit


def load(p):
    return json.loads(P(p).read_text())


def table(p):
    with open(p) as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def save(p, d):
    if not d:
        raise ValueError("No rows to save")
    with open(p, "w") as f:
        w = csv.DictWriter(
            f, fieldnames=list(d[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(d)


def fa(path):
    out = {}
    with open(path) as stream:
        for r in SeqIO.parse(stream, "fasta"):
            if r.id in out:
                raise ValueError("Duplicate sequence identifier")
            out[r.id] = str(r.seq).upper()
    if not out:
        raise ValueError("Empty FASTA")
    return out


def runepa(ref, tree, q, output, threads=2):
    P(output).mkdir(exist_ok=False, parents=True)
    with open(P(output) / "placement.log", "w") as f:
        subprocess.run(
            [
                "epa-ng",
                "--no-pre-mask",
                "--filter-acc-lwr",
                ".9999",
                "--filter-max",
                "6000",
                "--model",
                "GTR+G",
                "-s",
                str(ref),
                "-t",
                str(tree),
                "-q",
                str(q),
                "-T",
                str(threads),
                "-w",
                str(output),
            ],
            check=True,
            stdout=f,
            stderr=subprocess.STDOUT,
        )
    return P(output) / "epa_result.jplace"


def merged(*items):
    # At most two nearest distinct species suffice for a top-two query.
    best = {}
    for group, shift in items:
        for d, k in group:
            best[k] = min(best.get(k, math.inf), d + shift)
    return sorted((d, k) for k, d in best.items())[:2]


def tree_messages(newick, species):
    tr = Tree(re.sub(r"\{(\d+)\}", r"[&&NHX:edge=\1]", newick), format=1)
    if Counter(tr.get_leaf_names()) != Counter(species.keys()):
        raise ValueError("Reference tree and alignment differ")
    below = {}
    above = {tr: []}
    edge = {}
    for n in tr.traverse("postorder"):
        below[n] = (
            [(0.0, species[n.name])]
            if n.is_leaf()
            else merged(*[(below[c], c.dist) for c in n.children])
        )
    for n in tr.traverse("preorder"):
        for c in n.children:
            above[c] = merged(
                (above[n], n.dist), *[(below[a], a.dist) for a in n.children if a != c]
            )
            if hasattr(c, "edge"):
                if int(c.edge) in edge:
                    raise ValueError("Repeated edge")
                edge[int(c.edge)] = (below[c], above[c], c.dist)
    return edge


def unique(pair):
    if len(pair) > 1 and pair[1][0] - pair[0][0] <= 1e-7:
        return ""
    return pair[0][1] if pair else ""


def annotate(edge, item):
    a, b, length = edge
    x = item["distal_length"]
    if not -1e-6 <= x <= length + 1e-6 or not 0 <= item["pendant_length"] < math.inf:
        raise ValueError(("Bad insertion", x, length))
    near = merged((a, x), (b, length - x))
    return (
        unique(near),
        unique(a),
        unique(b),
        near[0][0],
        near[1][0] - near[0][0],
        item["like_weight_ratio"],
        item["pendant_length"],
    )


def placement(path, labels):
    j = load(path)
    edges = tree_messages(j["tree"], labels)
    answers = {}
    for p in j["placements"]:
        block = []
        for r in p["p"]:
            item = dict(zip(j["fields"], r, strict=True))
            w = item["like_weight_ratio"]
            if not 0 <= w <= 1:
                raise ValueError("Invalid LWR")
            block.append(annotate(edges[item["edge_num"]], item))
        if not block or not 0 < sum(e[5] for e in block) <= 1.00001:
            raise ValueError("Invalid mass")
        for q in p.get("n", []) or [n[0] for n in p["nm"]]:
            if q in answers:
                raise ValueError("Duplicate placement")
            answers[q] = block
    return answers


def encode(items):
    return np.frombuffer(
        "".join(s[:227] + s[-224:] for s in items).encode("ascii"), dtype="uint8"
    ).reshape(len(items), 451)


def features(refpath, qpath, jpath, met):
    refs = fa(refpath)
    query = fa(qpath)
    if any(len(s) != 641 or set(s) - set("ACGT") for s in refs.values()):
        raise ValueError("Reference must be complete 641 bases")
    if any(
        len(s) != 641
        or set(s[:227] + s[-224:]) - set("ACGTN")
        or (s[:227] + s[-224:]).count("N") > 11
        or s[227:417] != "N" * 190
        for s in query.values()
    ):
        raise ValueError("Expected fixed 451-base observations with 190 central Ns")
    species = {n: met[n]["species"] for n in refs}
    if len(set(species.values())) < 2:
        raise ValueError("At least two reference species required")
    if not all(species.values()):
        raise ValueError("Missing reference species")
    names = {met[n]["species"]: met[n]["name"] for n in refs}
    gen = {met[n]["species"]: met[n]["genus"] for n in refs}
    gen[""] = ""
    placements = placement(jpath, species)
    if set(placements) != set(query):
        raise ValueError("Mismatched query IDs")
    refm = encode(list(refs.values()))
    taxa = np.array(list(species.values()))
    genera = np.array([gen[k] for k in taxa])
    count = Counter(taxa)
    data = []
    keys = list(query)
    for start in range(0, len(keys), 200):
        ids = keys[start : start + 200]
        qmat = encode([query[k] for k in ids])
        dist = np.rint(451 * cdist(qmat, refm, "hamming")).astype(int)
        missing = (qmat == ord("N")).sum(axis=1)
        dist = dist - missing[:, None]
        for qi, (q, dd) in enumerate(zip(ids, dist)):
            d = int(dd.min())
            tied = set(taxa[dd == d])
            k = next(iter(tied)) if len(tied) == 1 else ""
            multi = {gen[s] for s in tied}
            g = next(iter(multi)) if len(multi) == 1 else ""
            d2 = int(dd[taxa != k].min()) if k else d
            dg = int(dd[genera != g].min()) if g and any(genera != g) else d
            e = placements[q]
            w = np.array([i[5] for i in e])
            total = sum(w)

            def avg(j):
                return float(np.average([i[j] for i in e], weights=w))

            support = sum(i[5] for i in e if k and i[0] == k)
            inside = sum(i[5] for i in e if k and i[1] == i[2] == k)
            gs = sum(i[5] for i in e if g and gen[i[0]] == g)
            conflict = sum(i[5] for i in e if i[0] and i[0] != k)
            obs = dict(
                query=q,
                nearest=k,
                candidate=names.get(k, ""),
                genus=g,
                observed=int(451 - missing[qi]),
                d1=d,
                d2=d2,
                gap=d2 - d,
                genus_gap=dg - d,
                tied=len(tied),
                density=count[k],
                peak=float(max(w)),
                total=float(total),
                edges=len(e),
                support=support,
                interior=inside,
                conflict=conflict,
                genus_support=gs,
                pendant=avg(6),
                local=avg(3),
                tree_gap=avg(4),
                entropy=float(-sum(a * math.log(a) for a in w if a > 0)),
            )
            data.append(obs)
    return data


def vector(r, tree):
    x = [
        math.log1p(r["d1"]),
        math.log1p(r["gap"]),
        math.log1p(r["density"]),
        math.log((1 + r["d2"]) / (1 + r["d1"])),
    ]
    if tree:
        x.extend(
            [
                r["support"],
                r["interior"],
                r["conflict"],
                math.log1p(451 * max(r["pendant"], 0)),
                math.log1p(451 * max(r["local"], 0)),
                math.log1p(451 * max(r["tree_gap"], 0)),
                r["entropy"],
                r["peak"],
            ]
        )
    return np.array(x)


def modelscore(r, m):
    v = vector(r, m["tree"])
    return float(expit(((v - m["mean"]) / m["scale"]) @ m["coef"] + m["bias"]))


def predict(r, models):
    k = r["nearest"]
    gapok = bool(
        k and r["d1"] <= 0.03 * r["observed"] and r["gap"] >= 2 * max(r["d1"], 1)
    )
    quality = r["total"] >= 0.9998
    # All decisions use local, per-query evidence only.
    r["gap_only"] = k if gapok else ""
    r["guard"] = k if gapok and quality and r["support"] >= 0.95 else ""
    for kind, m in models.items():
        score = modelscore(r, m) if k else 0.0
        r[kind + "_score"] = score
        r[kind] = (
            k if k and score >= m["threshold"] and (not m["tree"] or quality) else ""
        )
    r["genus_fallback"] = (
        r["genus"]
        if quality
        and r["d1"] <= 0.10 * r["observed"]
        and r["genus_gap"] >= 2
        and r["genus_support"] >= 0.95
        else ""
    )
    r["decision"] = (
        "species" if r["guard"] else ("genus" if r["genus_fallback"] else "defer")
    )
    r["reported"] = r["candidate"] if r["guard"] else r["genus_fallback"]
    r["reason"] = (
        "cross_species_tie"
        if not k
        else "incomplete_placement_mass"
        if not quality
        else "distant_reference"
        if r["d1"] > 13
        else "small_distance_gap"
        if not gapok
        else "placement_disagreement"
        if not r["guard"]
        else "passes_guard"
    )
    return r

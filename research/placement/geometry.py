"""Summarize unrooted jplace attachment geometry, one row per query and tau.

python geometry.py --jplace run.jplace --labels labels.json --out geometry.tsv

Distances and tau are in branch-length units. The soft support scores are
conditional on exported placement weight, not calibrated probabilities of
correct identification. Genus scores sum the scores for its species.
"""

import argparse
import csv
import json
import math
import re
from pathlib import Path

import numpy as np
from ete3 import Tree

DEFAULT_TAUS = (0.001, 0.003, 0.01)
FIELDS = (
    "query",
    "tau",
    "edpl",
    "normalized_edpl",
    "retained_mass",
    "edges",
    "tree_length",
    "pendant",
    "local",
    "taxon_id",
    "support",
    "margin",
    "genus",
    "genus_support",
    "genus_margin",
)


def _winner(scores, names):
    i = int(np.argmax(scores))
    best = float(scores[i])
    second = float(np.partition(scores, -2)[-2]) if len(scores) > 1 else 0.0
    margin = best - second
    # A tie has a maximum score but no unique winner.
    return (names[i] if margin > 1e-12 else "", best, margin)


class Geometry:
    def __init__(self, newick, labels):
        text = re.sub(r"\{(\d+)\}", r"[&&NHX:edge=\1]", newick)
        tree = Tree(text, format=1)
        nodes = list(tree.traverse("postorder"))
        index = {n: i for i, n in enumerate(nodes)}
        # The arbitrary top node has no incoming edge, even when encoded
        # with a stub length. All paths are on the original unrooted tree.
        self.length = np.array([n.dist if n.up is not None else 0.0 for n in nodes])
        self.total = float(self.length.sum())
        if not np.isfinite(self.total) or self.total <= 0 or np.any(self.length < 0):
            raise ValueError(
                "Tree needs nonnegative branch lengths and positive total length"
            )
        self.parent = np.array([index[n.up] if n.up is not None else -1 for n in nodes])
        self.edge = {}
        self.first = np.arange(len(nodes))
        genus_of = {}
        tips = {}
        for i, n in enumerate(nodes):
            if n.up is not None:
                if not hasattr(n, "edge") or int(n.edge) in self.edge:
                    raise ValueError("Missing or duplicate jplace edge identifier")
                self.edge[int(n.edge)] = i
            if not n.is_leaf():
                self.first[i] = self.first[index[n.children[0]]]
                continue
            if n.name in tips:
                raise ValueError(f"Repeated tip {n.name!r}")
            record = labels.get(n.name)
            if not record or not record.get("species") or not record.get("genus"):
                raise ValueError(f"Missing species or genus for {n.name!r}")
            s, g = str(record["species"]), str(record["genus"])
            if genus_of.setdefault(s, g) != g:
                raise ValueError(f"Species {s!r} has conflicting genera")
            tips[n.name] = s

        self.species = sorted(genus_of)
        self.genera = sorted(set(genus_of.values()))
        genus_index = {g: i for i, g in enumerate(self.genera)}
        self.group = np.array([genus_index[genus_of[s]] for s in self.species])
        # Postorder obtains minimum distances to descendant tips. Preorder
        # propagates alternatives through the parent. Nonnegative lengths
        # ensure that doubling back through a child can never improve a path.
        codes = {s: j for j, s in enumerate(self.species)}
        dist = np.full((len(nodes), len(codes)), np.inf)
        for i, n in enumerate(nodes):
            if n.is_leaf():
                dist[i, codes[tips[n.name]]] = 0.0
            p = self.parent[i]
            if p >= 0:
                np.minimum(dist[p], dist[i] + self.length[i], out=dist[p])
        for i in range(len(nodes) - 2, -1, -1):
            np.minimum(dist[i], dist[self.parent[i]] + self.length[i], out=dist[i])
        self.dist = dist

    def edpl(self, edge, offset, weight):
        """Exact mean pair distance by integrating cut probabilities.

        For a uniformly oriented cut t on an edge, let F(t) be total mass on
        its distal side. Two iid placements cross the cut with probability
        2 F(t)(1-F(t)). Postorder subtrees form contiguous index intervals.
        """
        mass = np.bincount(edge, weights=weight, minlength=len(self.length))
        prefix = np.r_[0.0, np.cumsum(mass)]
        # At the child endpoint, all proper descendant edges are included.
        base = np.clip(prefix[:-1] - prefix[self.first], 0.0, 1.0)
        # Edges without placements have constant cut probability. Integrate
        # edges with placements by splitting at each sorted insertion point.
        empty = mass == 0
        b = base[empty]
        result = float(np.sum(self.length[empty] * b * (1.0 - b)))
        previous_edge = None
        if len(edge) == 0:
            raise ValueError("Empty placement list")
        f = last = 0.0
        for j in np.lexsort((offset, edge)):
            i = edge[j]
            if i != previous_edge:
                if previous_edge is not None:
                    result += (self.length[previous_edge] - last) * f * (1.0 - f)
                previous_edge, last, f = i, 0.0, base[i]
            result += (offset[j] - last) * f * (1.0 - f)
            f = min(1.0, f + weight[j])
            last = offset[j]
        result += (self.length[previous_edge] - last) * f * (1.0 - f)
        return float(2.0 * result)

    def summarize(self, records, fields, taus):
        values = []
        for record in records:
            p = dict(zip(fields, record, strict=True))
            number = p["edge_num"]
            if number not in self.edge:
                raise ValueError(f"Unknown placement edge {number}")
            i = self.edge[number]
            x, w, branch = map(
                float, (p["distal_length"], p["like_weight_ratio"], p["pendant_length"])
            )
            if not (-1e-6 <= x <= self.length[i] + 1e-6):
                raise ValueError("Placement outside the reference edge")
            if not (0 <= w <= 1 and 0 <= branch < math.inf):
                raise ValueError("Invalid placement weight or pendant length")
            values.append((i, min(self.length[i], max(x, 0.0)), w, branch))
        if not values:
            raise ValueError("Empty placement list")
        edge, x, w, pendant = np.asarray(values).T
        edge = edge.astype(int)
        mass = float(w.sum())
        if not 0 < mass <= 1 + max(1e-5, len(w) * 5e-7):
            raise ValueError("Invalid total placement weight")
        w = w / mass
        # Remove zero-weight entries so they cannot affect any integral.
        keep = w > 0
        edge, x, w, pendant = (a[keep] for a in (edge, x, w, pendant))
        edpl = self.edpl(edge, x, w)
        soft = np.zeros((len(taus), len(self.species)))
        local = 0.0
        for start in range(0, len(w), 128):
            chunk = slice(start, start + 128)
            i, delta, weights = edge[chunk], x[chunk, None], w[chunk, None]
            d = np.minimum(
                self.dist[i] + delta,
                self.dist[self.parent[i]] + (self.length[i, None] - delta),
            )
            nearest = d.min(axis=1, keepdims=True)
            local += float(np.sum(nearest * weights))
            d -= nearest
            for j, tau in enumerate(taus):
                kernel = np.exp(-d / tau)
                soft[j] += (kernel * (weights / kernel.sum(axis=1, keepdims=True))).sum(
                    axis=0
                )
        for tau, scores in zip(taus, soft):
            genus_scores = np.bincount(
                self.group, weights=scores, minlength=len(self.genera)
            )
            s, support, margin = _winner(scores, self.species)
            g, gs, gm = _winner(genus_scores, self.genera)
            yield dict(
                tau=tau,
                edpl=edpl,
                normalized_edpl=edpl / self.total,
                retained_mass=mass,
                edges=len(values),
                tree_length=self.total,
                pendant=float(np.sum(w * pendant)),
                local=local,
                taxon_id=s,
                support=support,
                margin=margin,
                genus=g,
                genus_support=gs,
                genus_margin=gm,
            )


def rows(document, labels, taus=DEFAULT_TAUS):
    """Accept decoded JSON. Labels for tips excluded from this fold are ignored."""
    taus = tuple(float(t) for t in taus)
    if (
        not taus
        or len(set(taus)) != len(taus)
        or any(not 0 < t < math.inf for t in taus)
    ):
        raise ValueError("Specify distinct finite, positive tau values")
    fields = document["fields"]
    if len(set(fields)) != len(fields) or not {
        "edge_num",
        "distal_length",
        "like_weight_ratio",
        "pendant_length",
    }.issubset(fields):
        raise ValueError("Invalid jplace fields")
    geometry = Geometry(document["tree"], labels)
    seen = set()
    for placement in document["placements"]:
        names = placement.get("n") or [pair[0] for pair in placement.get("nm", [])]
        if not names:
            raise ValueError("Missing query name")
        results = list(geometry.summarize(placement["p"], fields, taus))
        for name in names:
            if not isinstance(name, str) or not name or name in seen:
                raise ValueError(f"Invalid or duplicate query name {name!r}")
            seen.add(name)
            for result in results:
                yield dict(query=name, **result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jplace", type=Path, required=True)
    parser.add_argument("--labels", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--tau", type=float, nargs="+", default=DEFAULT_TAUS)
    args = parser.parse_args()
    data = rows(
        json.loads(args.jplace.read_text()),
        json.loads(args.labels.read_text()),
        args.tau,
    )
    with args.out.open("w", encoding="utf-8", newline="") as output:
        writer = csv.DictWriter(
            output, fieldnames=FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(data)


if __name__ == "__main__":
    main()

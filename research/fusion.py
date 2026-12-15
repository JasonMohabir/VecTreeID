"""Conservative agreement across markers observed on the same specimen.

The taxonomy is a rooted tree. In each marker's evidence distribution, mass at
node t commits only to the subtree of t. A genus-level row therefore supports
the genus and its ancestors, never an arbitrary split among its species. Mass
pieces must be disjoint alternatives, not cumulative scores from several ranks.
Include exactly one __UNKNOWN__ row per observed sample and marker, even for
zero residual mass. All pieces must sum to one. No discarded mass is silently
renormalized. Use common taxon IDs across all markers.

For marker m and clade c, s_m(c) = sum of the pieces inside c. This is the
least mass committed to c under any refinement of the broad alternatives.
The decision statistic min_m s_m(c) is the worst such score across markers,
equivalently the minimum across all convex mixtures of the marker scores.
It does not multiply likelihoods, assume independence or reward duplicated
scores. Choose the deepest requested non-root node meeting the threshold
in every marker. Above 1/2 these nodes must lie on a single path, because
disjoint subtrees cannot both have a majority. Disagreeing majority clades
can yield a shared ancestor, with an explicit conflict flag.

This is an agreement rule. Its score is neither a posterior given all markers
nor a bound on the error rate. Shared reference mistakes may fool all markers.
Raw likelihoods, edge weights, aligner scores and hard labels do not by
themselves provide calibrated taxonomic probabilities or unknown mass.
Validate coverage and errors on independently identified paired specimens
including missing taxa. Do not pair marker rows from mixtures or different
individuals. Neither missing evidence nor disagreement proves a mixed sample.

Input TSV columns
  taxonomy  taxon_id, parent_id (empty for the sole root), rank, name
  evidence  sample_id, marker, taxon_id, mass (exact decimals, <=18 places)

Use --markers to fix a panel across files. Otherwise all markers seen in a
file form its panel. Missing panels are reported, never silently shortened.
The example cutoff is a policy choice, not an empirically calibrated value.
"""

import argparse
import csv
import json
from collections import defaultdict
from decimal import Decimal, InvalidOperation
from pathlib import Path

UNKNOWN = "__UNKNOWN__"
TAXONOMY = ("taxon_id", "parent_id", "rank", "name")
EVIDENCE = ("sample_id", "marker", "taxon_id", "mass")
RESULT = (
    "sample_id",
    "status",
    "taxon_id",
    "taxon_name",
    "taxon_rank",
    "min_support",
    "threshold",
    "discordant",
    "marker_audit",
)


def probability(text):
    try:
        value = Decimal(text)
    except InvalidOperation as exc:
        raise ValueError(f"Invalid mass {text!r}") from exc
    if (
        not value.is_finite()
        or not 0 <= value <= 1
        or value.as_tuple().exponent < -18
        or "_" in text
    ):
        raise ValueError(
            f"Expected mass in [0,1] with <=18 decimal places, got {text!r}"
        )
    return value if value else Decimal(0)


def rows(path, fields):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", strict=True)
        header = reader.fieldnames or []
        if len(set(header)) != len(header) or not set(fields).issubset(header):
            raise ValueError(
                f"{path} must have unique columns including {', '.join(fields)}"
            )
        for row in reader:
            if None in row or any(
                row[k] is None
                or row[k] != row[k].strip()
                or (k != "parent_id" and not row[k])
                for k in fields
            ):
                raise ValueError(
                    f"{path} line {reader.line_num} has missing or invalid fields"
                )
            yield tuple(row[k] for k in fields)


class Taxonomy:
    def __init__(self, records):
        self.parent, self.rank, self.name = {}, {}, {}
        for t, parent, rank, name in records:
            if t == UNKNOWN or t in self.parent:
                raise ValueError(f"Reserved or duplicate taxon ID {t!r}")
            self.parent[t], self.rank[t], self.name[t] = parent, rank, name
        roots = [t for t, p in self.parent.items() if not p]
        if len(roots) != 1:
            raise ValueError("Expected one root with an empty parent_id")
        self.root = roots[0]
        self.depth = {self.root: 0}
        for t in self.parent:
            trail = {}
            while t not in self.depth:
                if t in trail or t not in self.parent:
                    raise ValueError(f"Cycle or unknown parent at {t!r}")
                trail[t] = None
                t = self.parent[t]
            for node in reversed(trail):
                self.depth[node] = self.depth[self.parent[node]] + 1

    def lineage(self, t):
        while t:
            yield t
            t = self.parent[t]


def read_evidence(path, tree):
    data = defaultdict(lambda: defaultdict(dict))
    for sample, marker, t, mass in rows(path, EVIDENCE):
        if t != UNKNOWN and t not in tree.parent:
            raise ValueError(f"Unknown taxon ID {t!r}")
        pieces = data[sample][marker]
        if t in pieces:
            raise ValueError(f"Duplicate evidence for {sample}, {marker}, {t}")
        pieces[t] = probability(mass)
    if not data:
        raise ValueError("Empty evidence table")
    for sample, markers in data.items():
        for marker, pieces in markers.items():
            if UNKNOWN not in pieces or sum(pieces.values()) != 1:
                raise ValueError(
                    f"{sample}, {marker} needs {UNKNOWN} and mass summing to 1"
                )
    return data


def decide(tree, sample, markers, panel, ranks, threshold):
    """Summarize validated distributions. Support is blank on abstention."""
    scores, audit = {}, {}
    majority = set()
    for marker in sorted(panel):
        if marker not in markers:
            audit[marker] = {"missing": True}
            continue
        pieces = markers[marker]
        totals = defaultdict(Decimal)
        for t, mass in pieces.items():
            if t != UNKNOWN and mass:
                for ancestor in tree.lineage(t):
                    totals[ancestor] += mass
        scores[marker] = totals
        best = max(
            (t for t in totals if t != tree.root and totals[t] > Decimal("0.5")),
            key=tree.depth.get,
            default="",
        )
        if best:
            majority.add(best)
        audit[marker] = {"majority_taxon": best, "unknown": str(pieces[UNKNOWN])}
    deepest = max(majority, key=tree.depth.get, default="")
    discordant = not majority.issubset(tree.lineage(deepest))
    chosen = ""
    if len(scores) < len(panel):
        status = "missing_marker"
    elif len(panel) < 2:
        status = "single_marker"
    elif any(p[UNKNOWN] == 1 for p in markers.values()):
        status = "uninformative_marker"
    else:
        # A passing node must contain every majority. Searching only this
        # path is sufficient even when individual markers disagree.
        for t in tree.lineage(deepest):
            if (
                t != tree.root
                and tree.rank[t] in ranks
                and all(s.get(t, 0) >= threshold for s in scores.values())
            ):
                chosen = t
                break
        status = "assigned" if chosen else "no_shared_support"
    support = ""
    if chosen:
        support = str(min(s[chosen] for s in scores.values()))
        for marker, totals in scores.items():
            audit[marker]["support"] = str(totals[chosen])
    return (
        sample,
        status,
        chosen,
        tree.name.get(chosen, ""),
        tree.rank.get(chosen, ""),
        support,
        str(threshold),
        int(discordant),
        json.dumps(audit, sort_keys=True),
    )


def write_table(path, header, records):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(records)


def demo(directory):
    """Write fictional categories and invented masses for behavioral tests."""
    directory.mkdir(parents=True, exist_ok=True)
    taxonomy, evidence = directory / "taxonomy.tsv", directory / "evidence.tsv"
    if taxonomy.exists() or evidence.exists():
        raise ValueError("The demo needs unused taxonomy.tsv and evidence.tsv paths")
    write_table(
        taxonomy,
        TAXONOMY,
        [
            ("R", "", "root", "All"),
            ("F", "R", "family", "Shapes"),
            ("G", "F", "genus", "Circles"),
            ("H", "F", "genus", "Squares"),
            ("A", "G", "species", "Red circle"),
            ("B", "G", "species", "Blue circle"),
            ("C", "H", "species", "Red square"),
        ],
    )
    examples = {
        "agree": ({"A": ".98"}, {"A": ".96", "B": ".03"}),
        "ambiguous": ({"A": ".5", "B": ".5"}, {"B": ".98"}),
        "broad": ({"G": "1"}, {"A": "1"}),
        "conflict": ({"A": "1"}, {"B": "1"}),
        "distant": ({"A": "1"}, {"C": "1"}),
        "missing": ({"A": "1"}, None),
        "unknown": ({"A": ".90"}, {"A": "1"}),
        "unresolved": ({"A": "1"}, {}),
    }
    records = []
    for sample, pair in examples.items():
        for marker, pieces in zip(("X", "Y"), pair):
            if pieces is not None:
                records.extend((sample, marker, t, mass) for t, mass in pieces.items())
                records.append(
                    (sample, marker, UNKNOWN, 1 - sum(map(Decimal, pieces.values())))
                )
    write_table(evidence, EVIDENCE, records)


def items(value):
    labels = [v.strip() for v in value.split(",")]
    if not all(labels) or len(labels) != len(set(labels)):
        raise ValueError("Expected distinct, nonempty comma-separated names")
    return set(labels)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Conservative agreement of taxonomic evidence"
    )
    parser.add_argument("--taxonomy", type=Path)
    parser.add_argument("--evidence", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--markers", help="Fixed marker panel, for example COX1,ITS2")
    parser.add_argument(
        "--ranks", default="species,genus,family", help="Allowed ranks, deepest wins"
    )
    parser.add_argument(
        "--support-threshold", default="0.95", help="Agreement cutoff in (0.5,1]"
    )
    parser.add_argument(
        "--demo-dir", type=Path, help="Write fictional inputs, then exit"
    )
    args = parser.parse_args(argv)
    try:
        paths = (args.taxonomy, args.evidence, args.out)
        if args.demo_dir:
            if any(paths):
                raise ValueError(
                    "Use --demo-dir separately from input and output options"
                )
            return demo(args.demo_dir)
        if not all(paths):
            raise ValueError("Provide --taxonomy, --evidence and --out")
        if args.out.resolve() in (args.taxonomy.resolve(), args.evidence.resolve()):
            raise ValueError("Output must differ from inputs")
        threshold = probability(args.support_threshold)
        if threshold <= Decimal("0.5"):
            raise ValueError("Support threshold must exceed 0.5")
        tree = Taxonomy(rows(args.taxonomy, TAXONOMY))
        ranks = items(args.ranks)
        if ranks.isdisjoint(tree.rank.values()):
            raise ValueError("No requested ranks occur in the taxonomy")
        data = read_evidence(args.evidence, tree)
        observed = {m for markers in data.values() for m in markers}
        panel = items(args.markers) if args.markers is not None else observed
        if observed - panel:
            raise ValueError(
                f"Unexpected markers outside panel {sorted(observed - panel)}"
            )
        results = (
            decide(tree, s, data[s], panel, ranks, threshold) for s in sorted(data)
        )
        write_table(args.out, RESULT, results)
    except (ValueError, OSError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()

"""Compare the archived decisions to a complete refit without requiring byte-identical floats."""

import argparse
import csv
from pathlib import Path

from check_evidence import P, read

FILES = [
    "report/species.tsv",
    "report/genus.tsv",
    "report/perturbations.tsv",
    "report/sensitivity.tsv",
    "report/matched.tsv",
    "report/predictions.tsv",
    "transfer/species.tsv",
    "transfer/genus.tsv",
    "transfer/predictions.tsv",
    "addition_scores.tsv",
]


def compare(root):
    for name in FILES:
        original = read(P / name)
        rebuilt = read(root / name)
        if len(original) != len(rebuilt) or set(original[0]) != set(rebuilt[0]):
            raise ValueError(f"Row count or columns changed in {name}")
        numeric = {
            k
            for k in original[0]
            if k in ["cutoff", "median_support_change", "support", "edpl", "py_missing"]
            or k.endswith("_score")
            or "_p_" in k
        }
        changed_rows = 0
        float_differences = 0
        maximum = 0.0
        for a, b in zip(original, rebuilt, strict=True):
            different = {k for k in a if a[k] != b[k]}
            changed_rows += int(bool(different - numeric))
            for k in numeric & different:
                diff = abs(float(a[k]) - float(b[k]))
                if diff > 0:
                    float_differences += 1
                    maximum = max(maximum, diff)
        yield dict(
            file=name,
            rows=len(original),
            decision_or_count_changes=changed_rows,
            numeric_differences=float_differences,
            max_absolute_difference=maximum,
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "directory", type=Path, help="New study directory containing placement/"
    )
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    data = list(compare(args.directory / "placement"))
    with args.out.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, list(data[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)
    if any(r["decision_or_count_changes"] for r in data):
        raise SystemExit(
            "At least one classification, count, or categorical field changed"
        )
    print("All compared decisions and counts matched")


if __name__ == "__main__":
    main()

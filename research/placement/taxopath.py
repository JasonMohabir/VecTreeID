"""Create one fixed-depth Gappa mapping per reference alignment."""

import sys

from engine import fa, load

meta = load("../met.json")
for tip in fa(sys.argv[1]):
    row = meta[tip]
    labels = [
        "Diptera",
        row["family"] or "unassigned_family",
        row["genus"] or "unassigned_genus",
        row["species"],
    ]
    print(tip, ";".join(labels), sep="\t")

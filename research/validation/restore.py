"""Rebuild the historical input panels using accession versions and SHA-256."""

import argparse
from pathlib import Path

from acquire import batches, digest, read, save
from Bio.Seq import Seq
from design import write
from panel import extract


def restore(repo, out):
    sequences = {}
    wanted = {r["accession"] for r in read("selected.tsv") if int(r["previous"])}
    for ids, f in batches():
        if not set(ids) & wanted:
            continue
        for b in f.read_text().split("\n//"):
            if not b.strip():
                continue
            k, v, s, _, _ = extract(b)
            if k in wanted:
                sequences[k] = (v, s)
    if set(sequences) != wanted:
        raise ValueError("Incomplete prior archive")
    for panel in ("external", "transfer"):
        audit = read(repo / "research/evidence/placement" / panel / "panel_audit.tsv")
        seqs = {}
        for r in audit:
            k = r["accession"]
            v, s = sequences[k]
            if v != r["version"]:
                raise ValueError("Public record version changed: " + k)
            if r["status"] != "ok":
                continue
            a, b = int(r["start"]), int(r["end"])
            sequence = s[min(a, b) - 1 : max(a, b)]
            if b < a:
                sequence = str(Seq(sequence).reverse_complement())
            if digest(sequence) != r["signature"]:
                raise ValueError("Interval changed: " + k)
            seqs[k] = sequence
        dest = out / panel
        dest.mkdir(parents=True)
        write(dest / "complete.fa", seqs.items())
        save(dest / "panel_audit.tsv", audit)
        print(panel, len(seqs), "intervals verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    restore(args.repo, args.out)

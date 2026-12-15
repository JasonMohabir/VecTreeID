"""Compare fixed species calls on pre-aligned mosquito COX1 queries."""

import argparse
import hashlib
import re
import subprocess
from pathlib import Path

from acquire import read, save
from design import mask, write
from engine import fa, load, runepa
from scores import ARMS, DEFAULTS, issue, score

FILES = ["ref.fa", "tree.nwk", "taxa.tsv"]


def checksums(root):
    return [
        dict(file=name, sha256=hashlib.sha256((root / name).read_bytes()).hexdigest())
        for name in ["report/labels.tsv", "report/frozen.json"]
        + [f"{arm}/{f}" for arm in ARMS for f in FILES]
    ]


def prepare(sequences, layout):
    n = {"aligned": 641, "ends": 451}[layout]
    out = {}
    for key, s in sequences.items():
        if not re.fullmatch("[A-Za-z0-9_.-]+", key):
            raise ValueError(f"Unsafe FASTA ID {key!r}")
        if (
            len(s) != n
            or set(s[:227] + s[-224:]) - set("ACGT")
            or set(s) - set("ACGTN-")
        ):
            raise ValueError(
                f"{key}: expected {n} columns and 451 complete end positions"
            )
        out[key] = mask(s)
    return out


def classify(bundle, arm, queries, out, threads):
    lib = bundle / arm
    ref = fa(lib / "ref.fa")
    ids = {
        r.split("\t")[0]: r.split(";")[-1]
        for r in (lib / "taxa.tsv").read_text().splitlines()
    }
    taxa = {r["taxon"]: r for r in read(bundle / "report/labels.tsv")}
    labels = {k: taxa[ids[k]] for k in ref}
    limits = load(bundle / "report/frozen.json")
    out.mkdir(parents=True, exist_ok=False)
    write(out / "queries.fa", queries.items())
    jp = runepa(
        lib / "ref.fa", lib / "tree.nwk", out / "queries.fa", out / "epa", threads
    )
    with (out / "gappa.log").open("w") as stream:
        subprocess.run(
            [
                "gappa",
                "examine",
                "assign",
                "--jplace-path",
                str(jp),
                "--taxon-file",
                str(lib / "taxa.tsv"),
                "--per-query-results",
                "--out-dir",
                str(out),
                "--threads",
                str(threads),
            ],
            stdout=stream,
            stderr=subprocess.STDOUT,
            check=True,
        )
    raw = score(ref, queries, labels, out / "per_query.tsv")
    calls = []
    for k in queries:
        z = raw[k]
        r = dict(query=k, arm=arm)
        for m, cutoff in DEFAULTS.items():
            call = issue(z, m, cutoff)
            r[m] = call
            r[m + "_name"] = taxa[call]["name"] if call else ""
            if limits[m]:
                r[m + "_cal"] = issue(z, m, limits[m]["cutoff"])
        calls.append(r | z)
    save(out / "calls.tsv", calls)
    return calls


def fallback(extended, release):
    """Produce both candidate IDs and provenance for each fallback decision."""
    for first, other in zip(extended, release, strict=True):
        if first["query"] != other["query"]:
            raise ValueError("Mismatched query order")
        source = first if first["gappa"] else other
        yield dict(
            query=first["query"],
            gappa=source["gappa"],
            gappa_name=source["gappa_name"],
            used_library=source["arm"] if source["gappa"] else "",
            extended_gappa=first["gappa"],
            release_gappa=other["gappa"],
            extended_information=first["information"],
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bundle", type=Path, required=True)
    parser.add_argument("--arm", choices=ARMS + ["fallback"], default="extended")
    parser.add_argument("--layout", choices=["aligned", "ends"], required=True)
    parser.add_argument("--query", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=2)
    opts = parser.parse_args()
    if opts.threads < 1:
        parser.error("threads must be positive")
    b = opts.bundle.resolve()
    if checksums(b) != read(b / "report/library.tsv"):
        raise ValueError("Reference package digest mismatch")
    queries = prepare(fa(opts.query), opts.layout)
    out = opts.out.resolve()
    if opts.arm == "fallback":
        out.mkdir(parents=True, exist_ok=False)
        results = [
            classify(b, arm, queries, out / arm, opts.threads)
            for arm in ("extended", "release")
        ]
        save(out / "calls.tsv", list(fallback(*results)))
    else:
        classify(b, opts.arm, queries, out, opts.threads)


if __name__ == "__main__":
    main()

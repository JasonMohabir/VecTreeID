"""Run external tools and parse their outputs using standard ETE3."""

import json
from pathlib import Path
import pickle
import re
import subprocess
import tempfile

import numpy as np
import pandas as pd
from Bio.SeqIO.FastaIO import SimpleFastaParser

from . import REFERENCES

BLAST_COLUMNS = ("query id, subject id, identical, alignment length, mismatches, gap opens, "
                 "q. start, q. end, s. start, s. end, evalue, bit score, subject strand, query seq").split(", ")
TREE_COLUMNS = ["EPA_Cumulative_LikelihoodWeightRatio", "EPA_PlacementLeaves",
                "EPA_Monophyly_Check", "EPA_Monophyly_Clade_Type", "EPA_LCR"]
NO_CALL = "No assignment possible"


def fasta_text(sequences):
    return "".join(f">{key}\n{seq}\n" for key, seq in sequences.items())


def check_cache(path, flag):
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f"Missing or empty {path}. Use {flag} to generate it.")


def validate_hits(path, sequences):
    """Detect truncated format-7 results, including missing queries with no hits."""
    declared, complete, zero, rows = [], False, False, 0
    with path.open() as stream:
        for number, line in enumerate(stream, 1):
            if line.startswith("# Query:"):
                declared.append(line.partition(":")[2].strip().split(" ")[0])
            elif line.startswith("# BLAST processed"):
                complete = line.split()[3:4] == [str(len(sequences))]
            elif line.startswith("# 0 hits found"):
                zero = True
            elif line.strip() and not line.startswith("#"):
                if line.count("\t") != len(BLAST_COLUMNS) - 1:
                    raise ValueError(f"Malformed BLAST result at {path.name} line {number}. Use --run_blast.")
                rows += 1
    if declared and (not complete or len(declared) != len(sequences) or set(declared) != set(sequences)):
        raise ValueError("Incomplete BLAST output or mismatched query list. Use --run_blast.")
    if not rows and not zero:
        raise ValueError("Unrecognized empty BLAST output. Use --run_blast.")


def execute_blast(args, prefix, sequences):
    if not args.run_blast:
        prefix = args.working_directory / prefix.name
    query = Path(f"{prefix}_AllASVs.fas")
    output = Path(f"{prefix}.blastn")
    content = fasta_text(sequences)
    if not sequences:
        return pd.DataFrame(columns=BLAST_COLUMNS)
    if args.run_blast:
        # Keep a failed rerun from replacing a good cache with a partial file.
        with tempfile.TemporaryDirectory(dir=prefix.parent) as folder, tempfile.TemporaryDirectory() as db_dir:
            result = Path(folder) / "hits.tsv"
            query_file = Path(folder) / "query.fas"
            query_file.write_text(content)
            database = args.reference_database
            if args.bundled:
                source = "COX1.reference.msa" if args.amplicon == "COX1" else "ITS2.reference.fasta"
                (Path(db_dir) / "source.fa").symlink_to(REFERENCES / source)
                # Relative names keep BLAST's own database-list parser away from spaces.
                subprocess.run(["makeblastdb", "-in", "source.fa", "-dbtype", "nucl",
                                "-out", "db"], cwd=db_dir, check=True, capture_output=True)
            fields = "7 qseqid sseqid nident length mismatch gapopen qstart qend sstart send evalue bitscore sstrand qseq"
            threads = ["-num_threads", str(args.threads)] if args.threads else []
            subprocess.run(["blastn", *threads, "-query", str(query_file.resolve()), "-max_hsps", "10",
                            "-max_target_seqs", str(args.max_target_seq), "-outfmt", fields,
                            "-db", "db" if args.bundled else str(database), "-out", str(result.resolve())],
                           cwd=db_dir if args.bundled else None, check=True)
            check_cache(result, "--run_blast")
            result.replace(output)
            query_file.replace(query)
    else:
        check_cache(output, "--run_blast")
        if query.exists() and query.read_text() != content:
            raise ValueError("Cached query sequences differ. Use --run_blast.")
    validate_hits(output, sequences)
    hits = pd.read_csv(output, comment="#", sep="\t", names=BLAST_COLUMNS, keep_default_na=False,
                       dtype={"query id": str, "subject id": str})
    if not set(hits["query id"]).issubset(sequences):
        raise ValueError("Unexpected query in BLAST cache. Use --run_blast.")
    for key in BLAST_COLUMNS[2:12]:
        values = pd.to_numeric(hits[key], errors="coerce")
        if not np.isfinite(values).all():
            raise ValueError(f"Invalid BLAST field {key}. Use --run_blast.")
        if key not in ("evalue", "bit score"):
            if (values % 1 != 0).any() or (values < 0).any():
                raise ValueError(f"Invalid BLAST field {key}. Use --run_blast.")
            values = values.astype("int64")
        hits[key] = values
    return hits


def parse_blast(hits, sequences):
    """Combine HSPs using the original coverage and identity definitions."""
    aggregations = {"identical": "sum", "mismatches": "sum", "q. start": list, "q. end": list,
                    "s. start": list, "s. end": list, "evalue": "sum", "subject strand": list,
                    "query seq": list, "covered": "sum"}
    keys = ["query id", "subject id"]
    if hits.empty:
        return pd.DataFrame(columns=[*keys, *aggregations, "query length", "repeat",
                                     "percent coverage", "percent identity"])
    hits["covered"] = hits["query seq"].str.replace(r"[N-]", "", regex=True).str.len()
    best = hits.loc[hits.groupby(keys + ["s. start"])["evalue"].idxmin()]
    stats = best.groupby(keys).agg(aggregations).reset_index()
    stats["query length"] = stats["query id"].map(lambda k: len(sequences[k].replace("N", "")))
    overlaps = []
    for starts, ends in zip(stats["q. start"], stats["q. end"]):
        seen, repeated = set(), set()
        for start, end in zip(starts, ends):
            positions = range(start, end + 1)
            repeated.update(seen.intersection(positions))
            seen.update(positions)
        overlaps.append(len(repeated))
    stats["repeat"] = overlaps
    stats["covered"] -= stats["repeat"]
    stats["identical"] -= stats["repeat"]
    stats["percent coverage"] = stats["covered"] / stats["query length"].where(stats["query length"] > 0)
    stats["percent identity"] = stats["identical"] / stats["covered"].where(stats["covered"] > 0)
    return stats


def taxid(header):
    # BLAST may truncate the original tuple at its first space.
    match = re.match(r"""^[^|]+\|(?:\(\s*['"])?(\d+)(?:\||['"],|$)""", header)
    if not match:
        raise ValueError(f"Cannot read taxonomy ID in reference header {header!r}")
    return match.group(1)


class LineageReader(pickle.Unpickler):
    def find_class(self, module, name):
        raise pickle.UnpicklingError("Expected a plain dictionary of lineage records")


def lcr(ids, taxonomy):
    if not ids:
        return NO_CALL
    if any(i not in taxonomy for i in ids):
        return "No taxonomy dictionary match"
    lineages = [taxonomy[i] for i in ids]
    for lineage in lineages:
        if not isinstance(lineage, (tuple, list)) or any(
                not isinstance(row, tuple) or len(row) != 4 or not isinstance(row[-1], int)
                for row in lineage):
            raise ValueError("Invalid lineage. Expected tuples of ID, name, rank and integer depth.")
    shared = set.intersection(*(set(lineage) for lineage in lineages))
    return max(shared, key=lambda item: item[-1], default=NO_CALL)


def make_tree(args, prefix, queries):
    previous = args.working_directory / prefix.name
    result = Path(f"{prefix if args.run_tree else previous}.epa_result.jplace")
    fasta = Path(f"{prefix if args.run_msa else previous}_TreeASVs.fas")
    if not args.run_tree:
        if not result.exists():
            result = previous.parent / "epa_result.jplace"  # Legacy single-run directory
        check_cache(result, "--run_tree")
        if fasta.exists() and fasta.read_text() != fasta_text(queries):
            raise ValueError("Cached placement query sequences differ. Use --run_msa --run_tree.")
        return result
    msa = Path(f"{prefix if args.run_msa else previous}_TreeASVs.reference.msa")
    with tempfile.TemporaryDirectory(dir=prefix.parent) as folder:
        tmp = Path(folder)
        if args.run_msa:
            print("Aligning retained queries with MAFFT…", flush=True)
            (tmp / "input.fa").write_text(fasta_text(queries))
            with (tmp / "aligned").open("w") as stream:
                subprocess.run(["mafft", "--addfragments", str(tmp / "input.fa"), "--thread", str(args.threads or -1),
                                "--6merpair", str(args.reference_msa)], stdout=stream, stderr=subprocess.PIPE, check=True)
        alignment = tmp / "aligned" if args.run_msa else msa
        check_cache(alignment, "--run_msa")
        if not args.run_msa and fasta.exists() and fasta.read_text() != fasta_text(queries):
            raise ValueError("Cached alignment query sequences differ. Use --run_msa.")
        # Split by exact record IDs, independent of output order and OS csplit flags.
        found = set()
        with alignment.open() as stream, (tmp / "refs").open("w") as refs, (tmp / "queries").open("w") as fragments:
            for header, sequence in SimpleFastaParser(stream):
                if not header.strip() or not sequence:
                    raise ValueError("Invalid alignment. Check --reference_msa and --run_msa.")
                key = header.split()[0]
                out = refs
                if key in queries:
                    if key in found:
                        raise ValueError(f"Duplicate alignment query {key}")
                    found.add(key)
                    out = fragments
                out.write(f">{key}\n{sequence}\n")
        if found != set(queries):
            raise ValueError("Missing query in alignment. Check --reference_msa and --run_msa.")
        print("Placing queries with EPA-ng…", flush=True)
        subprocess.run(["epa-ng", "--filter-acc-lwr", str(args.lwr_cutoff), "--filter-max", "50",
                        "--ref-msa", str(tmp / "refs"), "--tree", str(args.reference_tree),
                        "--query", str(tmp / "queries"), "--outdir", str(tmp), "--model", "GTR+G",
                        "--threads", str(args.threads or 0)], check=True, capture_output=True)
        check_cache(tmp / "epa_result.jplace", "--run_tree")
        if args.run_msa:
            alignment.replace(msa)
            (tmp / "input.fa").replace(fasta)
        (tmp / "epa_result.jplace").replace(result)
    return result


def parse_epa(path, prefix, queries, taxonomy):
    from ete3 import Tree
    from ete3.parser.newick import NewickError

    with path.open() as stream:
        data = json.load(stream)
    # Translate jplace edge tags into standard ETE features without patching site-packages.
    annotated = re.sub(r"\{(\d+)\}", r"[&&NHX:jplace_node_id=\1]", data["tree"])
    try:
        tree = Tree(annotated, format=1)
    except NewickError as error:
        raise ValueError(f"Invalid tree in {path}: {error}") from error
    nodes = {}
    for node in tree.traverse():
        if "jplace_node_id" in node.features:
            key = int(node.jplace_node_id)
            if key in nodes:
                raise ValueError(f"Duplicate placement edge {key} in {path}")
            nodes[key] = node
    rows, details = {}, []
    for placement in data["placements"]:
        names = placement.get("n") or [pair[0] for pair in placement.get("nm", [])]
        for name in names:
            if name not in queries or name in rows:
                raise ValueError(f"Unexpected or duplicate query {name} in {path}. Check --run_tree.")
            leaves, weight = set(), 0.0
            for values in placement["p"]:
                item = dict(zip(data["fields"], values, strict=True))
                if not isinstance(item["like_weight_ratio"], (float, int)) or not 0 <= item["like_weight_ratio"] <= 1:
                    raise ValueError(f"Invalid placement weight in {path}")
                node = nodes.get(item["edge_num"])
                if node is None:
                    raise ValueError(f"Unknown placement edge {item['edge_num']} in {path}")
                descendants = sorted(node.get_leaf_names())
                leaves.update(descendants)
                weight += item["like_weight_ratio"]
                details.append({"query id": name, **item, "descendant_leaves": descendants})
            if not leaves:
                raise ValueError(f"Empty placement for query {name}")
            mono, kind = tree.check_monophyly(leaves, "name")[:2] if len(leaves) > 1 else (True, "singleton")
            rows[name] = [weight, sorted(leaves), mono, kind, lcr({taxid(x) for x in leaves}, taxonomy)]
    if set(rows) != set(queries):
        raise ValueError("Missing query in placement file. Check --run_tree.")
    pd.DataFrame(details).to_csv(f"{prefix}.epa-ng.results.tsv", sep="\t", index=False)
    return pd.DataFrame.from_dict(rows, orient="index", columns=TREE_COLUMNS)

#!/usr/bin/env python3

##################################################
# VecTreeID Pipeline
# Created: September 14th 2022
# Authors: Jason Travis Mohabir, Aina Zurita Martinez
# Neafsey Laboratory
# Broad Institute (c) 2024
##################################################

import argparse
import csv
import json
import os
from pathlib import Path
import pickle
import re
import subprocess
import sys
import tempfile
import zipfile

import pandas as pd
from Bio.SeqIO.FastaIO import SimpleFastaParser


REFERENCES = Path(__file__).resolve().parent / "reference_databases"
LENGTHS = {"COX1": (400, 500), "ITS2": (100, 500), "CytB": (200, 500),
           "CytB_vector": (200, 500), "CytB_tetrapod": (200, 500),
           "16S": (50, 130), "rbcL": (200, 500)}
BLAST_COLUMNS = ("query id, subject id, identical, alignment length, mismatches, gap opens, "
                 "q. start, q. end, s. start, s. end, evalue, bit score, subject strand, query seq").split(", ")
TREE_COLUMNS = ["EPA_Cumulative_LikelihoodWeightRatio", "EPA_PlacementLeaves",
                "EPA_Monophyly_Check", "EPA_Monophyly_Clade_Type", "EPA_LCR"]
NO_CALL = "No assignment possible"


def arguments():
    parser = argparse.ArgumentParser(description="VecTreeID barcode assignment",
                                     formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--name", default="Country_Batch0", help="Batch identifier")
    parser.add_argument("--amplicon", required=True, choices=LENGTHS)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--dada2_directory", type=Path, default=Path("."), help="Input directory")
    source.add_argument("--input_fasta", type=Path, help="One query per record, without sample counts")
    parser.add_argument("--working_directory", type=Path, default=Path("."), help="Output directory")
    parser.add_argument("--temp_dir", type=Path, help="Override system temporary directory")
    parser.add_argument("--bundled", action="store_true", help="Run with included COX1 or ITS2 references")
    parser.add_argument("--taxonomy_dictionary_path", type=Path, help="Trusted lineage dictionary")
    parser.add_argument("--reference_database", type=Path, help="BLAST database prefix")
    parser.add_argument("--reference_msa", type=Path, help="Reference alignment")
    parser.add_argument("--reference_tree", type=Path, help="Reference Newick tree")
    parser.add_argument("--blast_only", action="store_true", help="Skip tree placement")
    parser.add_argument("--run_blast", action="store_true", help="Run blastn instead of reading cached hits")
    parser.add_argument("--run_msa", action="store_true", help="Generate a new MAFFT alignment")
    parser.add_argument("--run_tree", action="store_true", help="Run EPA-ng instead of reading cached placements")
    parser.add_argument("--min_length", type=int, help="Minimum DADA2 length, inclusive")
    parser.add_argument("--max_length", type=int, help="Upper DADA2 length bound, exclusive")
    parser.add_argument("--min_asv_readcount", type=int, default=100, help="ASV count must exceed this")
    parser.add_argument("--min_sample_readcount", type=int, default=100, help="Sample count must exceed this")
    parser.add_argument("--max_target_seq", type=int, default=150, help="BLAST target limit")
    parser.add_argument("--max_haplotypes_per_sample", type=int, default=1, help="Maximum rows per sample")
    for key, value in [("artefact_cutoff", 0.80), ("min_coverage", 0.95), ("min_identity", 0.97),
                       ("lwr_cutoff", 0.99), ("min_abundance_assignment", 0.1)]:
        parser.add_argument("--" + key, type=float, default=value, help="Fraction from 0 to 1")
    args = parser.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", args.name):
        parser.error("--name must contain only letters, digits, dot, dash or underscore")
    low, high = LENGTHS[args.amplicon]
    if args.min_length is None:
        args.min_length = low
    if args.max_length is None:
        args.max_length = high
    if not 0 < args.min_length < args.max_length:
        parser.error("require 0 < --min_length < --max_length")
    for key, value in vars(args).items():
        if isinstance(value, float) and not 0 <= value <= 1:
            parser.error(f"--{key} must be between 0 and 1")
        if type(value) is int and value < (0 if key.endswith("readcount") else 1):
            parser.error(f"invalid value for --{key}")
    args.blast_only = args.blast_only or args.amplicon in {"ITS2", "CytB"}
    if args.bundled:
        if args.amplicon not in ("COX1", "ITS2"):
            parser.error("--bundled supports COX1 and ITS2")
        if any((args.reference_database, args.reference_tree, args.reference_msa, args.taxonomy_dictionary_path)):
            parser.error("Use either --bundled or explicit reference paths")
        args.run_blast = True
        args.run_tree = args.run_msa = not args.blast_only
        if args.run_tree:
            args.reference_msa = REFERENCES / "COX1.reference.msa"
            args.reference_tree = REFERENCES / "COX1.reference.resolved.nwk"
    elif not args.taxonomy_dictionary_path:
        parser.error("Supply --taxonomy_dictionary_path or --bundled")
    if args.blast_only and (args.run_tree or args.run_msa):
        parser.error("tree options conflict with BLAST-only mode")
    if args.run_msa and not args.run_tree:
        parser.error("--run_msa requires --run_tree to avoid reusing stale placements")
    for run, key in [(args.run_blast and not args.bundled, "reference_database"), (args.run_msa, "reference_msa"),
                     (args.run_tree, "reference_tree")]:
        if run and not getattr(args, key):
            parser.error(f"--{key} is required for this run")
    return args


def read_counts(args):
    """Return query sequences and sparse (sample, query, count) records."""
    if args.input_fasta:
        sequences = {}
        with args.input_fasta.open() as stream:
            for header, sequence in SimpleFastaParser(stream):
                key = header.split()[0] if header else ""
                if not key or not sequence or key in sequences:
                    raise ValueError(f"empty or duplicate FASTA record {key!r}")
                sequences[key] = sequence.upper()
        if not sequences:
            raise ValueError("No FASTA records found")
        return sequences, [(k, k, 1) for k in sequences], ["FASTA mode uses one synthetic count per record."]

    seq_path = args.dada2_directory / f"{args.amplicon}_seqtab.tsv"
    with seq_path.open(encoding="utf-8-sig") as stream:
        rows = csv.reader(stream, delimiter="\t")
        header = next(rows, [])
        first = next(rows, [])
    if not header or (first and len(first) not in (len(header), len(header) + 1)):
        raise ValueError(f"Expected sample IDs and sequence columns in {seq_path}")
    # R write.table may omit the heading over the row names.
    cols = header if len(first) == len(header) + 1 else header[1:]
    cols = [col.strip().upper() for col in cols]
    if len(set(cols)) != len(cols):
        raise ValueError("Duplicate sequence columns")
    counts = pd.read_csv(seq_path, sep="\t", names=["_sample", *cols], header=0,
                         dtype={"_sample": str}, keep_default_na=False).set_index("_sample")
    if counts.index.has_duplicates or any(not s.strip() for s in counts.index):
        raise ValueError("Blank or duplicate sample IDs in seqtab")
    counts = counts.apply(pd.to_numeric, errors="raise")
    if counts.isna().any().any() or (counts < 0).any().any() or (counts % 1 != 0).any().any():
        raise ValueError("Expected nonnegative integer read counts")
    flags = pd.read_csv(args.dada2_directory / "ASVBimeras.txt", sep="\t", dtype=str,
                        keep_default_na=False)
    if not {"sequence", "bimera"}.issubset(flags.columns):
        raise ValueError("ASVBimeras.txt needs sequence and bimera columns")
    seqs = flags.sequence.str.strip().str.upper()
    excluded = flags.bimera.str.strip().str.upper().map(
        {"TRUE": True, "T": True, "1": True, "FALSE": False, "F": False, "0": False})
    if excluded.isna().any() or seqs.duplicated().any() or (seqs == "").any():
        raise ValueError("Invalid bimera flags or duplicate/empty sequences in ASVBimeras.txt")
    eligible = seqs[~excluded & seqs.isin(cols) & (seqs.str.len() >= args.min_length)
                    & (seqs.str.len() < args.max_length)]
    table = counts[eligible.tolist()]
    kept = table.loc[table.sum(axis=1) > args.min_sample_readcount,
                     table.sum(axis=0) > args.min_asv_readcount]
    kept = kept.loc[kept.sum(axis=1) > 0, kept.sum(axis=0) > 0]
    sequences = {f"ASV_{args.amplicon}_{args.name}_{i}": seq for i, seq in enumerate(kept, 1)}
    kept.columns = list(sequences)
    records = [(sample, key, int(value)) for sample, row in kept.iterrows()
               for key, value in row[row > 0].items()]
    summary = [f"{len(cols)} input ASVs, {len(eligible)} non-bimeras in length range "
               f"[{args.min_length}, {args.max_length}), {len(sequences)} retained ASVs",
               f"{len(kept)} of {len(counts)} samples retained",
               f"Excluded samples: {', '.join(counts.index.difference(kept.index, sort=False))}"]
    return sequences, records, summary


def fasta_text(sequences):
    return "".join(f">{key}\n{seq}\n" for key, seq in sequences.items())


def check_cache(path, flag):
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f"Missing or empty {path}. Use {flag} to generate it.")


def execute_blast(args, prefix, sequences):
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
                                "-out", "db"], cwd=db_dir, check=True)
            fields = "7 qseqid sseqid nident length mismatch gapopen qstart qend sstart send evalue bitscore sstrand qseq"
            subprocess.run(["blastn", "-query", str(query_file.resolve()), "-max_hsps", "10",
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
    hits = pd.read_csv(output, comment="#", sep="\t", names=BLAST_COLUMNS, keep_default_na=False,
                       dtype={"query id": str, "subject id": str})
    if not set(hits["query id"]).issubset(sequences):
        raise ValueError("Unexpected query in BLAST cache. Use --run_blast.")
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
    shared = set.intersection(*(set(taxonomy[i]) for i in ids))
    return max(shared, key=lambda item: item[-1], default=NO_CALL)


def make_tree(args, prefix, queries):
    result = Path(f"{prefix}.epa_result.jplace")
    fasta = Path(f"{prefix}_TreeASVs.fas")
    if not args.run_tree:
        if not result.exists():
            result = prefix.parent / "epa_result.jplace"  # Legacy single-run directory
        check_cache(result, "--run_tree")
        if fasta.exists() and fasta.read_text() != fasta_text(queries):
            raise ValueError("Cached placement query sequences differ. Use --run_msa --run_tree.")
        return result
    msa = Path(f"{prefix}_TreeASVs.reference.msa")
    with tempfile.TemporaryDirectory(dir=prefix.parent) as folder:
        tmp = Path(folder)
        if args.run_msa:
            (tmp / "input.fa").write_text(fasta_text(queries))
            with (tmp / "aligned").open("w") as stream:
                subprocess.run(["mafft", "--addfragments", str(tmp / "input.fa"), "--thread", "-1",
                                "--6merpair", str(args.reference_msa)], stdout=stream, check=True)
        alignment = tmp / "aligned" if args.run_msa else msa
        check_cache(alignment, "--run_msa")
        if not args.run_msa and fasta.exists() and fasta.read_text() != fasta_text(queries):
            raise ValueError("Cached alignment query sequences differ. Use --run_msa.")
        # Split by exact record IDs, independent of output order and OS csplit flags.
        found = set()
        with alignment.open() as stream, (tmp / "refs").open("w") as refs, (tmp / "queries").open("w") as fragments:
            for header, sequence in SimpleFastaParser(stream):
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
        subprocess.run(["epa-ng", "--filter-acc-lwr", str(args.lwr_cutoff), "--filter-max", "50",
                        "--ref-msa", str(tmp / "refs"), "--tree", str(args.reference_tree),
                        "--query", str(tmp / "queries"), "--outdir", str(tmp), "--model", "GTR+G",
                        "--threads", "0"], check=True)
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
    nodes = {int(n.jplace_node_id): n for n in tree.traverse() if "jplace_node_id" in n.features}
    rows, details = {}, []
    for placement in data["placements"]:
        names = placement.get("n") or [pair[0] for pair in placement.get("nm", [])]
        for name in names:
            if name not in queries or name in rows:
                raise ValueError(f"Unexpected or duplicate query {name} in {path}. Check --run_tree.")
            leaves, weight = set(), 0.0
            for values in placement["p"]:
                item = dict(zip(data["fields"], values, strict=True))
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


def asv_assignment(sequences, passed, species, taxonomy, tree):
    summary = pd.DataFrame({"ASVSeq": pd.Series(sequences, dtype=object)})
    summary["PassedArtefactFilter"] = summary.index.isin(passed["query id"])
    summary["PassedSpeciesAssignmentThreshold"] = summary.index.isin(species["query id"])
    scores = ["percent coverage", "percent identity", "evalue"]
    # Retain diagnostic scores for low-confidence queries, but never let a failing
    # hit outrank one that passed both species thresholds for the same query.
    eligible = passed[~passed["query id"].isin(species["query id"])]
    candidates = pd.concat([species, eligible])
    grouped = candidates.groupby(["query id", *scores])["subject id"].agg(list).reset_index()
    best = grouped.sort_values(scores, ascending=[False, False, True]).drop_duplicates("query id").set_index("query id")
    ids = best["subject id"].map(lambda hits: sorted({taxid(hit) for hit in hits}))
    summary["BLAST_TopHit"] = ids
    for col, score in zip(["PercentCoverage", "PercentIdentity", "Evalue"], scores):
        summary["BLAST_Top" + col] = best[score]
    summary["BLAST_TopHit_LCR"] = ids.map(lambda keys: lcr(keys, taxonomy))
    if tree is not None:
        summary = summary.join(tree.add_prefix("Tree_"))
    return summary.fillna(NO_CALL)


def batch_assignment(records, summary, args, prefix):
    counts = pd.DataFrame(records, columns=["batch_name", "asv_ix", "ASV_ReadCount"])
    counts["ASV_ReadCount"] = counts.ASV_ReadCount.astype("int64")
    by_sample = counts.groupby("batch_name", sort=False)
    seqtab = by_sample[["asv_ix", "ASV_ReadCount"]].agg(list)
    seqtab.columns = ["ASV_ID", "Read_Count"]
    seqtab.rename_axis("Batch_Name").to_csv(f"{prefix}.seqtab.summary.tsv", sep="\t")
    counts["percent_reads"] = (counts.ASV_ReadCount / by_sample.ASV_ReadCount.transform("sum")).round(3)
    counts = counts[counts.percent_reads > args.min_abundance_assignment]
    ranks = counts.groupby("batch_name").percent_reads.rank(method="first", ascending=False)
    batch = counts[ranks <= args.max_haplotypes_per_sample].copy()
    batch = batch.assign(rank_in_sample=ranks, order=pd.factorize(batch.batch_name)[0])
    batch = batch.sort_values(["order", "rank_in_sample"]).drop(columns=["order", "rank_in_sample"])
    for col in ["PassedArtefactFilter", "PassedSpeciesAssignmentThreshold"]:
        batch[col] = batch.asv_ix.map(summary[col])
    batch["BLASTAssignment_TopHit"] = batch.asv_ix.map(summary.BLAST_TopHit_LCR)
    if args.blast_only:
        batch["TaxonomyAssignment"] = batch.BLASTAssignment_TopHit.where(
            batch.PassedSpeciesAssignmentThreshold, "Failed Species Threshold")
    else:
        batch["TreeAssignment_Placements"] = batch.asv_ix.map(summary.Tree_EPA_LCR)
        batch["TaxonomyAssignment"] = batch.TreeAssignment_Placements
    batch["TaxonomyAssignment"] = batch.TaxonomyAssignment.where(
        batch.PassedArtefactFilter, "Failed Artefact Filter")
    return batch.reset_index(drop=True)


def main(args):
    if args.temp_dir:
        args.temp_dir.mkdir(parents=True, exist_ok=True)
        os.environ["TMPDIR"] = str(args.temp_dir.resolve())
    args.working_directory.mkdir(parents=True, exist_ok=True)
    prefix = args.working_directory / f"{args.name}_{args.amplicon}"
    sequences, records, notes = read_counts(args)
    stats = parse_blast(execute_blast(args, prefix, sequences), sequences)
    passed = stats[(stats["percent coverage"] > args.artefact_cutoff)
                   & (stats["percent identity"] > args.artefact_cutoff)]
    species = passed[(passed["percent coverage"] > args.min_coverage)
                     & (passed["percent identity"] > args.min_identity)]
    queries = {key: sequences[key] for key in passed["query id"].unique()}
    taxonomy = {}
    if queries:
        if args.bundled:
            with zipfile.ZipFile(REFERENCES / "taxonomy.zip") as archive:
                with archive.open("taxonomy/ncbi_taxon_lineage.diptera.dict.pkl") as stream:
                    taxonomy = LineageReader(stream).load()
        else:
            with args.taxonomy_dictionary_path.open("rb") as stream:
                taxonomy = LineageReader(stream).load()
        if not isinstance(taxonomy, dict):
            raise ValueError("Expected a taxonomy dictionary")
    tree = None
    if not args.blast_only:
        if queries:
            path = make_tree(args, prefix, queries)
            tree = parse_epa(path, prefix, queries, taxonomy)
        else:
            tree = pd.DataFrame(columns=TREE_COLUMNS)
            pd.DataFrame(columns=["query id", "edge_num", "like_weight_ratio", "descendant_leaves"]).to_csv(
                f"{prefix}.epa-ng.results.tsv", sep="\t", index=False)
        tree.to_csv(f"{prefix}.tree.results.tsv", sep="\t")
    summary = asv_assignment(sequences, passed, species, taxonomy, tree)
    batch = batch_assignment(records, summary, args, prefix)
    stats.to_csv(f"{prefix}.blast.results.tsv", sep="\t")
    summary.to_csv(f"{prefix}.asv_assignment.results.tsv", sep="\t")
    batch.to_csv(f"{prefix}.batch_assignment.results.tsv", sep="\t")
    if not sequences:
        notes.append("No ASVs passed quality filters. No external tools were run.")
    elif stats.empty:
        notes.append("No BLAST hits. No ASVs available for assignment.")
    elif not queries:
        notes.append("No ASVs passed the artefact filter.")
    elif batch.empty:
        notes.append("No records passed the sample abundance filter.")
    notes += [f"{len(queries)} ASVs passed the artefact filter",
              f"{species['query id'].nunique()} ASVs passed the species thresholds",
              f"{len(batch)} batch rows written"]
    message = "\n".join(notes) + "\n"
    Path(f"{prefix}.asv.summary.txt").write_text(message)
    print(message + f"Results: {prefix}.batch_assignment.results.tsv")


if __name__ == "__main__":
    try:
        main(arguments())
    except subprocess.CalledProcessError as error:
        print(f"VecTreeID: {error.cmd[0]} failed with exit code {error.returncode}", file=sys.stderr)
        sys.exit(1)
    except (OSError, ValueError, KeyError, EOFError, pickle.UnpicklingError, zipfile.BadZipFile) as error:
        print(f"VecTreeID: {error}", file=sys.stderr)
        sys.exit(1)

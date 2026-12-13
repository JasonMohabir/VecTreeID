"""Coordinate a single run. Publish staged outputs only after all stages succeed."""

from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import time

import pandas as pd

from . import REFERENCES, __version__
from .reference_cache import bundled_lineages
from .results import SAMPLE_FIELDS, asv_assignment, batch_assignment, sample_results
from .stages import (LineageReader, TREE_COLUMNS, execute_blast, make_tree,
                     parse_blast, parse_epa)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def query_digest(queries):
    """Bind saved results to both the IDs and the exact sequence strings."""
    checksum = hashlib.sha256()
    for key in sorted(queries):
        checksum.update(f">{key}\n{queries[key]}\n".encode())
    return checksum.hexdigest()


def read_record(path, flag):
    problem = f"Invalid run record {path.name}. Use a fresh --out directory and regenerate with {flag}."
    try:
        record = json.loads(path.read_text())
    except ValueError as error:
        raise ValueError(problem) from error
    required = ("parameters", "output_sha256")
    optional = ("reused_sha256", "query_sha256", "input_sha256")
    if (not isinstance(record, dict)
            or any(not isinstance(record.get(key), dict) for key in required)
            or any(not isinstance(record.get(key, {}), dict) for key in optional)):
        raise ValueError(problem)
    return record


def check_previous(args, stem, query_hash, *, placement=False):
    """Verify a requested intermediate and record its checksum, including legacy inputs."""
    out = args.working_directory
    if not placement and not args.run_blast:
        filename, flag, option = f"{stem}.blastn", "--run_blast", "max_target_seq"
    elif placement and not args.run_tree:
        filename, flag, option = f"{stem}.epa_result.jplace", "--run_tree", "lwr_cutoff"
        if not (out / filename).exists():
            filename = "epa_result.jplace"
    elif placement and not args.run_msa:
        filename, flag, option = f"{stem}_TreeASVs.reference.msa", "--run_msa", None
    else:
        return {}
    path = out / filename
    if not path.is_file():
        raise ValueError(f"Missing {path}. Use {flag} to generate it.")
    checksum = digest(path)
    previous = out / f"{stem}.run.json"
    if previous.exists():
        record = read_record(previous, flag)
        if "query_sha256" in record:
            key = "placement" if placement else "blast"
            if record["query_sha256"].get(key) != query_hash:
                raise ValueError(f"Queries changed since {filename} was saved. Regenerate with {flag}.")
        else:
            # Older records lack per-stage hashes. Require unchanged original inputs.
            hashes = record.get("input_sha256", {})
            if any(hashes.get(p.name) != digest(p) for p in input_paths(args)):
                raise ValueError(f"Cannot verify saved queries for {filename}. Regenerate with {flag}.")
        known = {**record.get("reused_sha256", {}), **record["output_sha256"]}
        if option and record["parameters"].get(option) != getattr(args, option):
            raise ValueError(f"--{option} changed. Regenerate {filename} with {flag}.")
        if known.get(filename) != checksum:
            raise ValueError(f"{filename} differs from the last completed run. Regenerate it with {flag}.")
    return {filename: checksum}


def load_taxonomy(args):
    if args.bundled:
        return bundled_lineages(REFERENCES, args.cache_dir)
    with args.taxonomy_dictionary_path.open("rb") as stream:
        taxonomy = LineageReader(stream).load()
    if not isinstance(taxonomy, dict):
        raise ValueError("Expected a taxonomy dictionary")
    return taxonomy


def placement_table(args, prefix, queries, taxonomy):
    if args.blast_only:
        return None
    if queries:
        path = make_tree(args, prefix, queries)
        tree = parse_epa(path, prefix, queries, taxonomy)
    else:
        tree = pd.DataFrame(columns=TREE_COLUMNS)
        columns = ["query id", "edge_num", "like_weight_ratio", "descendant_leaves"]
        pd.DataFrame(columns=columns).to_csv(f"{prefix}.epa-ng.results.tsv", sep="\t", index=False)
    tree.to_csv(f"{prefix}.tree.results.tsv", sep="\t")
    return tree


def assignments(args, data, prefix):
    hashes = {"blast": query_digest(data.sequences)}
    reused = check_previous(args, prefix.name, hashes["blast"]) if data.sequences else {}
    if data.sequences:
        print("Searching the reference database…" if args.run_blast else "Reading saved matches…", flush=True)
    stats = parse_blast(execute_blast(args, prefix, data.sequences), data.sequences)
    passed = stats[(stats["percent coverage"] > args.artefact_cutoff)
                   & (stats["percent identity"] > args.artefact_cutoff)]
    species = passed[(passed["percent coverage"] > args.min_coverage)
                     & (passed["percent identity"] > args.min_identity)]
    queries = {key: data.sequences[key] for key in passed["query id"].unique()}
    if queries and not args.blast_only:
        hashes["placement"] = query_digest(queries)
        reused.update(check_previous(args, prefix.name, hashes["placement"], placement=True))
    if queries:
        print("Reading reference lineages…", flush=True)
    taxonomy = load_taxonomy(args) if queries else {}
    tree = placement_table(args, prefix, queries, taxonomy)
    summary = asv_assignment(data.sequences, passed, species, taxonomy, tree)
    batch = batch_assignment(data.records, summary, args, prefix, set(stats["query id"]))
    rows = list(sample_results(data.samples, batch))
    stats.to_csv(f"{prefix}.blast.results.tsv", sep="\t")
    summary.to_csv(f"{prefix}.asv_assignment.results.tsv", sep="\t")
    batch.to_csv(f"{prefix}.batch_assignment.results.tsv", sep="\t")
    pd.DataFrame(rows, columns=SAMPLE_FIELDS).to_csv(f"{prefix}.samples.tsv", sep="\t", index=False)
    notes = data.notes.copy()
    if not data.sequences:
        notes.append("No ASVs passed quality filters. No external tools were run.")
    elif stats.empty:
        notes.append("No BLAST hits. No ASVs available for assignment.")
    elif not queries:
        notes.append("No ASVs passed the artefact filter.")
    elif batch.empty:
        notes.append("No records passed the sample abundance filter.")
    n_assigned = sum(r["assigned_asvs"] > 0 for r in rows)
    notes += [f"{len(queries)} ASVs passed the artefact filter",
              f"{species['query id'].nunique()} ASVs passed the species thresholds",
              f"{len(batch)} batch rows written",
              f"{n_assigned} of {len(rows)} samples received at least one assignment"]
    Path(f"{prefix}.asv.summary.txt").write_text("\n".join(notes) + "\n")
    return rows, notes, reused, hashes


def input_paths(args):
    if args.input_fasta:
        return [args.input_fasta]
    return [args.dada2_directory / f"{args.amplicon}_seqtab.tsv", args.dada2_directory / "ASVBimeras.txt"]


def source_files(args):
    sources = input_paths(args)
    if args.bundled:
        sources.extend([REFERENCES / "taxonomy.zip", REFERENCES / (
            "COX1.reference.msa" if args.amplicon == "COX1" else "ITS2.reference.fasta")])
    else:
        sources.append(args.taxonomy_dictionary_path)
    sources.extend(p for p in (args.reference_msa, args.reference_tree) if p)
    return list(dict.fromkeys(sources))


def input_hashes(paths):
    # Different directories can contain identically named files. Do not disclose absolute paths.
    counts = Counter(p.name for p in paths)
    return {p.name if counts[p.name] == 1 else f"{i}/{p.name}": digest(p)
            for i, p in enumerate(paths, 1) if p.is_file()}


def protect_sources(sources, stage, destination):
    existing = {p.resolve() for p in sources if p.is_file()}
    for item in stage.iterdir():
        target = destination / item.name
        if target.exists() and any(target.samefile(p) for p in existing):
            raise ValueError(f"Results would overwrite an input or reference at {target}. Choose another --out.")


def manifest(args, rows, prefix, start):
    return {
        "extension_version": __version__, "python": sys.version.split()[0], "pandas": pd.__version__,
        "completed_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "elapsed_seconds": round(time.monotonic() - start, 3),
        "parameters": {key: value.name if isinstance(value, Path) else value for key, value in vars(args).items()
                       if key not in {"input", "working_directory", "temp_dir", "cache_dir", "dada2_directory"}},
        "sample_status_counts": Counter(r["status"] for r in rows),
        "input_sha256": input_hashes(source_files(args)),
        "output_sha256": {p.name: digest(p) for p in sorted(prefix.parent.iterdir()) if p.is_file()},
    }


def publish(prefix, destination):
    """Commit regular output files first and the completion record last."""
    files = sorted(prefix.parent.iterdir(), key=lambda p: (p.name.endswith(".run.json"), p.name))
    saved = prefix.parent / "backup"
    saved.mkdir()
    written = []
    try:
        for source in files:
            target = destination / source.name
            if target.is_symlink() or (target.exists() and not target.is_file()):
                raise ValueError(f"Output path is not a regular file: {target}")
            if target.exists():
                target.replace(saved / target.name)
            source.replace(target)
            written.append(target)
    except BaseException:
        for path in written:
            path.unlink(missing_ok=True)
        for old in saved.iterdir():
            old.replace(destination / old.name)
        raise


def run(args, data):
    from .report import write_report

    start = time.monotonic()
    out = args.working_directory
    out.mkdir(parents=True, exist_ok=True)
    stem = f"{args.name}_{args.amplicon}"
    mode = "BLAST" if args.blast_only else "BLAST + placement"
    print(f"VecTreeID {__version__}  |  {args.amplicon}  |  {mode}  |  {len(data.samples)} samples", flush=True)
    with tempfile.TemporaryDirectory(dir=out) as stage:
        prefix = Path(stage) / stem
        rows, notes, reused, hashes = assignments(args, data, prefix)
        write_report(prefix, rows, args)
        record = manifest(args, rows, prefix, start)
        record["reused_sha256"] = reused
        record["query_sha256"] = hashes
        Path(f"{prefix}.run.json").write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
        protect_sources(source_files(args), prefix.parent, out)
        publish(prefix, out)
    print("\n".join(notes))
    print(f"Sample table  {out / stem}.samples.tsv\nReport        {out / stem}.report.html")

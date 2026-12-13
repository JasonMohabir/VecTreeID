"""Command-line options shared by both entry points."""

import argparse
import os
from pathlib import Path
import pickle
import re
import subprocess
import sys
import zipfile

from . import REFERENCES, ROOT, __version__


LENGTHS = {"COX1": (400, 500), "ITS2": (100, 500), "CytB": (200, 500),
           "CytB_vector": (200, 500), "CytB_tetrapod": (200, 500),
           "16S": (50, 130), "rbcL": (200, 500)}


def arguments(argv=None):
    parser = argparse.ArgumentParser(prog="python -m vectreeid", usage="%(prog)s [FOLDER | FASTA] [--amplicon MARKER] [--out DIR] [options]",
                                     description="VecTreeID | Barcode assignment from DADA2 counts or FASTA records",
                                     epilog="Run python -m vectreeid --demo to try the included ITS2 dataset.",
                                     allow_abbrev=False)
    parser.add_argument("--version", action="version", version=f"VecTreeID extension {__version__}")
    parser.add_argument("--check", action="store_true", help="Check inputs and dependencies without running tools")
    parser.add_argument("--name", help="Batch identifier (defaults to the input name for positional paths)")
    inputs = parser.add_argument_group("Input and output")
    inputs.add_argument("input", nargs="?", type=Path, help="DADA2 folder or FASTA file")
    inputs.add_argument("--amplicon", choices=LENGTHS, help="Required for FASTA or ambiguous folders")
    source = inputs.add_mutually_exclusive_group()
    source.add_argument("--demo", action="store_true", help="Run the included ITS2 sample sheet")
    source.add_argument("--dada2_directory", type=Path, help="DADA2 directory (default current directory)")
    source.add_argument("--input_fasta", type=Path, help="One query per record, without sample counts")
    inputs.add_argument("--working_directory", "--out", type=Path, help="Output directory")
    inputs.add_argument("--threads", type=int, help="Maximum worker threads per external stage")
    inputs.add_argument("--temp_dir", type=Path, help="Override system temporary directory")
    refs = parser.add_argument_group("References and stages")
    reuse = refs.add_mutually_exclusive_group()
    reuse.add_argument("--cache-dir", type=Path, help="Share reference cache across output folders")
    reuse.add_argument("--no-cache", action="store_true", help="Skip bundled reference caching")
    refs.add_argument("--bundled", action="store_true", help="Run with included COX1 or ITS2 references")
    refs.add_argument("--taxonomy_dictionary_path", type=Path, help="Trusted lineage dictionary")
    refs.add_argument("--reference_database", type=Path, help="BLAST database prefix")
    refs.add_argument("--reference_msa", type=Path, help="Reference alignment")
    refs.add_argument("--reference_tree", type=Path, help="Reference Newick tree")
    refs.add_argument("--blast_only", action="store_true", help="Skip tree placement")
    refs.add_argument("--run_blast", action="store_true", help="Run blastn instead of reading cached hits")
    refs.add_argument("--run_msa", action="store_true", help="Generate a new MAFFT alignment")
    refs.add_argument("--run_tree", action="store_true", help="Run EPA-ng instead of reading cached placements")
    thresholds = parser.add_argument_group("Filtering and reporting")
    thresholds.add_argument("--min_length", type=int, help="Minimum DADA2 length, inclusive")
    thresholds.add_argument("--max_length", type=int, help="Upper DADA2 length bound, exclusive")
    thresholds.add_argument("--min_asv_readcount", type=int, help="DADA2 ASV count must exceed this (default 100)")
    thresholds.add_argument("--min_sample_readcount", type=int, help="DADA2 sample count must exceed this (default 100)")
    thresholds.add_argument("--max_target_seq", type=int, default=150, help="BLAST target limit")
    thresholds.add_argument("--max_haplotypes_per_sample", type=int, default=1, help="Maximum rows per sample")
    for key, value in [("artefact_cutoff", 0.80), ("min_coverage", 0.95), ("min_identity", 0.97),
                       ("lwr_cutoff", 0.99), ("min_abundance_assignment", 0.1)]:
        thresholds.add_argument("--" + key, type=float, default=value, help="Fraction from 0 to 1")
    args = parser.parse_args(argv)
    resolve_input(parser, args)
    resolve_options(parser, args)
    count_flags = ("min_asv_readcount", "min_sample_readcount")
    supplied = [f"--{key}" for key in count_flags if getattr(args, key) is not None]
    if args.input_fasta and supplied:
        print(f"VecTreeID warning: FASTA has no read counts. Ignoring {', '.join(supplied)}.", file=sys.stderr)
    for key in count_flags:
        if getattr(args, key) is None:
            setattr(args, key, 100)
    return args


def resolve_input(parser, args):
    if args.input is not None:
        if args.demo or args.dada2_directory or args.input_fasta:
            parser.error("supply one input path or one named input option")
        if args.input.is_dir():
            args.dada2_directory = args.input
        elif args.input.is_file():
            args.input_fasta = args.input
        else:
            parser.error(f"input path does not exist: {args.input}")
    if args.demo:
        if args.amplicon and args.amplicon != "ITS2":
            parser.error("--demo uses the included ITS2 data")
        args.amplicon = "ITS2"
        args.bundled = True
        args.dada2_directory = ROOT / "examples" / "ITS2"
    if not args.amplicon and args.dada2_directory:
        available = [m for m in LENGTHS if (args.dada2_directory / f"{m}_seqtab.tsv").is_file()]
        if len(available) != 1:
            parser.error("expected one supported *_seqtab.tsv file. Specify --amplicon if multiple markers are present.")
        args.amplicon = available[0]
    if not args.amplicon:
        parser.error("specify --amplicon for FASTA, pass a DADA2 directory or use --demo")
    if not any((args.taxonomy_dictionary_path, args.reference_database, args.reference_tree,
                args.reference_msa, args.run_blast, args.run_tree, args.run_msa)):
        args.bundled = True
    if args.name is None:
        args.name = "demo" if args.demo else "Country_Batch0"
        if args.input:
            raw = args.input.resolve().name if args.input.is_dir() else args.input.stem
            args.name = re.sub(r"[^A-Za-z0-9_.-]+", "_", raw) or "batch"
    if not args.working_directory:
        if args.demo:
            args.working_directory = Path("results/demo")
        elif args.input:
            args.working_directory = Path("results") / args.name
        else:
            args.working_directory = Path(".")
    args.dada2_directory = args.dada2_directory or Path(".")
    if args.cache_dir and not args.bundled:
        parser.error("--cache-dir is for the included references")
    if args.bundled and not args.no_cache and not args.cache_dir:
        args.cache_dir = args.working_directory / ".vectreeid-cache"


def resolve_options(parser, args):
    if args.input_fasta and (args.min_length is not None or args.max_length is not None):
        parser.error("length filters apply only to DADA2 tables")
    if args.name in {".", ".."} or not re.fullmatch(r"[A-Za-z0-9_.-]+", args.name):
        parser.error("--name must contain only letters, digits, dot, dash or underscore")
    low, high = LENGTHS[args.amplicon]
    if args.min_length is None:
        args.min_length = low
    if args.max_length is None:
        args.max_length = high
    if args.lwr_cutoff == 0:
        parser.error("--lwr_cutoff must be greater than zero")
    if not 0 < args.min_length < args.max_length:
        parser.error("require 0 < --min_length < --max_length")
    for key, value in vars(args).items():
        if isinstance(value, float) and not 0 <= value <= 1:
            parser.error(f"--{key} must be between 0 and 1")
        if type(value) is int and value < (0 if key.endswith("readcount") else 1):
            parser.error(f"invalid value for --{key}")
    args.blast_only = args.blast_only or args.amplicon in {"ITS2", "CytB"}
    if args.blast_only and (args.run_tree or args.run_msa):
        parser.error("tree options conflict with BLAST-only mode")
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
    if args.run_msa and not args.run_tree:
        parser.error("--run_msa requires --run_tree to avoid reusing stale placements")
    for run, key in [(args.run_blast and not args.bundled, "reference_database"), (args.run_msa, "reference_msa"),
                     (args.run_tree, "reference_tree")]:
        if run and not getattr(args, key):
            parser.error(f"--{key} is required for this run")


def main(argv=None):
    args = arguments(argv)
    try:
        from .inputs import read_counts
        batch = read_counts(args)
        if args.check or args.bundled:
            from .preflight import check
            plan = check(args, batch, REFERENCES)
        if args.check:
            if batch.sequences and not args.run_blast:
                from .pipeline import check_previous, query_digest
                check_previous(args, f"{args.name}_{args.amplicon}", query_digest(batch.sequences))
            for line in plan:
                print(line)
            print("Check complete. No analysis was run.")
            return
        if args.temp_dir:
            args.temp_dir.mkdir(parents=True, exist_ok=True)
            os.environ["TMPDIR"] = str(args.temp_dir.resolve())
        from .pipeline import run
        run(args, batch)
    except ModuleNotFoundError as error:
        sys.exit(f"VecTreeID requires {error.name}. Activate the environment from TaxonomyAssignmentPipeline.yml.")
    except subprocess.CalledProcessError as error:
        print(f"VecTreeID: {error.cmd[0]} failed with exit code {error.returncode}", file=sys.stderr)
        if error.stderr:
            print(error.stderr.decode(errors="replace")[-1600:], file=sys.stderr)
        sys.exit(1)
    except (OSError, ValueError, KeyError, EOFError, pickle.UnpicklingError, zipfile.BadZipFile) as error:
        print(f"VecTreeID: {error}", file=sys.stderr)
        sys.exit(1)

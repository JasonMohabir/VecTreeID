"""Check a planned run without creating files or launching external commands."""

from importlib.util import find_spec
import os
from pathlib import Path
import shutil
import zipfile


LINEAGE = "taxonomy/ncbi_taxon_lineage.diptera.dict.pkl"


def _readable(path):
    try:
        if path and path.is_file():
            with path.open("rb") as stream:
                return bool(stream.read(1))
    except OSError:
        pass
    return False


def _writable(path):
    # Avoid tempfile.gettempdir(), which can probe directories by creating files.
    while not path.exists() and not path.is_symlink() and path != path.parent:
        path = path.parent
    return path.is_dir() and os.access(path, os.W_OK | os.X_OK)


def _database(prefix):
    """Accept a nucleotide index, a split-volume index or an alias."""
    roots = [prefix]
    if not prefix.is_absolute():
        roots.extend(Path(p) / prefix for p in os.environ.get("BLASTDB", "").split(os.pathsep) if p)
    for root in roots:
        if _readable(Path(f"{root}.nal")):
            return True
        for base in (root, f"{root}.00"):
            if all(_readable(Path(f"{base}.{ext}")) for ext in ("nhr", "nin", "nsq")):
                return True
    return False


def check(args, batch, references):
    """Return a plan for the validated inputs, or report all missing resources together."""
    prefix = args.working_directory / f"{args.name}_{args.amplicon}"
    report = [f"{args.amplicon} • Retained sequences  {len(batch.sequences)}", *batch.notes,
              f"Output prefix  {prefix}"]
    issues = []

    def require(path, description):
        if _readable(path):
            report.append(f"{description}  {path}")
            return True
        issues.append(f"{description} is missing, empty or unreadable at {path}")
        return False

    temp = args.temp_dir or Path(next((os.environ[k] for k in ("TMPDIR", "TEMP", "TMP")
                                       if os.environ.get(k)), "/tmp"))
    for path, flag in ((args.working_directory, "--working_directory"), (temp, "--temp_dir")):
        if not _writable(path):
            issues.append(f"Choose a writable directory for {flag}. Cannot use {path}")

    if getattr(args, "cache_dir", None) and not _writable(args.cache_dir):
        issues.append(f"Choose a writable --cache-dir or use --no-cache. Cannot use {args.cache_dir}")
    tools = []
    packages = ["numpy", "pandas", "Bio"]
    active = bool(batch.sequences)
    if not active:
        report.append("No retained sequences. The run will write empty tables and skip external tools.")
    elif args.run_blast:
        tools.append("blastn")
        if args.bundled:
            tools.append("makeblastdb")
            name = "COX1.reference.msa" if args.amplicon == "COX1" else "ITS2.reference.fasta"
            require(references / name, "Bundled reference")
        elif not _database(args.reference_database):
            issues.append(f"Check --reference_database {args.reference_database}. "
                          "Supply a readable indexed nucleotide database prefix.")
        else:
            report.append(f"Database prefix  {args.reference_database}")
    else:
        hits = Path(f"{prefix}.blastn")
        if require(hits, "Cached hits (regenerate with --run_blast)"):
            with hits.open("rb") as stream:
                active = any(row.strip() and not row.startswith(b"#") for row in stream)
            if not active:
                report.append("No cached hits. Taxonomy lookup and tree placement will be skipped.")

    if active and args.bundled:
        archive = references / "taxonomy.zip"
        if require(archive, "Bundled taxonomy"):
            try:
                with zipfile.ZipFile(archive) as source, source.open(LINEAGE) as entry:
                    if not entry.read(1):
                        issues.append(f"Empty {LINEAGE} in {archive}")
            except (OSError, KeyError, RuntimeError, zipfile.BadZipFile) as error:
                issues.append(f"Restore {archive} with a readable {LINEAGE}. {error}")
    elif active:
        require(args.taxonomy_dictionary_path, "Taxonomy dictionary (--taxonomy_dictionary_path)")

    if active and not args.blast_only:
        packages.extend(["ete3", "six", "scipy"])
        if args.run_tree:
            tools.append("epa-ng")
            require(args.reference_tree, "Reference tree")
            if args.run_msa:
                tools.append("mafft")
                if not args.bundled:
                    require(args.reference_msa, "Reference alignment (--reference_msa)")
            else:
                require(Path(f"{prefix}_TreeASVs.reference.msa"), "Cached alignment (regenerate with --run_msa --run_tree)")
        else:
            placement = Path(f"{prefix}.epa_result.jplace")
            if not placement.exists():
                placement = prefix.parent / "epa_result.jplace"
            require(placement, "Cached placements (regenerate with --run_tree)")

    missing = [name for name in dict.fromkeys(packages) if find_spec(name) is None]
    if missing:
        issues.append(f"Missing Python modules {', '.join(missing)}. Activate the VecTreeID environment.")
    for tool in tools:
        executable = shutil.which(tool)
        if executable:
            report.append(f"{tool}  {executable}")
        else:
            issues.append(f"Cannot find {tool} on PATH. Activate the VecTreeID environment.")
    if issues:
        raise ValueError("Preflight found problems\n- " + "\n- ".join(issues))
    return report

"""Validated DADA2 and FASTA inputs with an audit row for each sample."""

from collections import Counter
import csv
from dataclasses import dataclass
from itertools import chain
import re


_SEQUENCE = re.compile("[ACGTURYSWKMBDHVNX]+")


@dataclass
class InputBatch:
    sequences: dict[str, str]
    records: list[tuple[str, str, int]]
    notes: list[str]
    samples: list[dict]


def _read_fasta(path):
    sequences = {}
    key, lines = None, []

    def finish():
        if key is not None:
            if not lines:
                raise ValueError(f"{path.name} has an empty FASTA record {key!r}")
            sequences[key] = "".join(lines)

    with path.open(encoding="utf-8-sig") as stream:
        for number, raw in enumerate(stream, 1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                finish()
                key = line[1:].split()[0] if line[1:].strip() else ""
                if not key or key in sequences:
                    raise ValueError(f"{path.name} line {number} has a blank or duplicate FASTA ID {key!r}")
                lines = []
            elif key is None or not _SEQUENCE.fullmatch(line.upper()):
                raise ValueError(f"{path.name} line {number} is not a valid FASTA sequence line")
            else:
                lines.append(line.upper())
    finish()
    if not sequences:
        raise ValueError(f"No FASTA records found in {path.name}")

    # Keep compatibility with the batch table without reporting invented totals.
    samples = [dict(sample_id=k, input_reads=None, retained_reads=None, status="retained")
               for k in sequences]
    return InputBatch(sequences, [(k, k, 1) for k in sequences],
                      ["FASTA mode uses one synthetic count per record."], samples)


def _rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", strict=True)
        try:
            for row in reader:
                if row:
                    yield reader.line_num, row
        except csv.Error as exc:
            raise ValueError(f"{path.name} line {reader.line_num} has invalid TSV quoting") from exc


def _read_flags(path):
    rows = _rows(path)
    _, header = next(rows, (0, []))
    if header.count("sequence") != 1 or header.count("bimera") != 1:
        raise ValueError(f"{path.name} needs one sequence and one bimera column")
    first = next(rows, None)
    if first and len(first[1]) == len(header) + 1 and first[1][0].isdigit():
        header.insert(0, "")  # R row numbers without a heading
    seq_idx, flag_idx = header.index("sequence"), header.index("bimera")
    values = {"TRUE": True, "T": True, "1": True, "FALSE": False, "F": False, "0": False}
    flags = {}
    for number, row in chain([first] if first else [], rows):
        if len(row) != len(header):
            raise ValueError(f"{path.name} line {number} has the wrong number of fields")
        seq, flag = row[seq_idx].strip().upper(), row[flag_idx].strip().upper()
        if not seq or seq in flags or flag not in values:
            raise ValueError(f"{path.name} line {number} has a blank or duplicate sequence or invalid bimera flag")
        flags[seq] = values[flag]
    return flags


def _read_table(path, flags, args):
    rows = _rows(path)
    _, header = next(rows, (0, []))
    if not header:
        raise ValueError(f"{path.name} needs a header row")
    header = [field.strip().upper() for field in header]
    first = next(rows, None)
    # R can omit the row-name heading. Check both the width and the sequence
    # labels so an extra count cannot silently shift all values by one column.
    implicit = len(first[1]) == len(header) + 1 if first else header[0] in flags
    if not implicit and header[0] in flags:
        raise ValueError(f"{path.name} has an ambiguous sample heading or a missing count")
    columns = header if implicit else header[1:]
    if not columns:
        # A genuine zero-ASV table may contain only the sample ID column.
        # A comma or space before a sequence instead suggests a misread file.
        parts = re.split(r"[,;|\s]+", header[0])
        if len(parts) > 1 and (parts[-1] in flags or re.search(r"[,;|]", header[0])):
            raise ValueError(f"{path.name} appears to use the wrong delimiter. Separate columns with tabs.")
    if "" in columns or len(set(columns)) != len(columns):
        raise ValueError(f"{path.name} has blank or duplicate sequence columns")
    missing = set(columns).difference(flags)
    if missing:
        raise ValueError(f"{path.name} has {len(missing)} columns missing from ASVBimeras.txt. "
                         "Check the sample heading and input files.")
    for column, seq in enumerate(columns, start=1 if implicit else 2):
        if not _SEQUENCE.fullmatch(seq):
            raise ValueError(f"{path.name} header column {column} contains invalid sequence characters")

    eligible = {seq for seq in columns if not flags[seq] and args.min_length <= len(seq) < args.max_length}
    totals, samples = Counter(), {}
    for number, row in chain([first] if first else [], rows):
        sample = row[0].strip()
        if not sample or sample in samples:
            raise ValueError(f"{path.name} line {number} has a blank or duplicate sample ID {sample!r}")
        if len(row) != len(columns) + 1:
            raise ValueError(f"{path.name} line {number} has the wrong number of counts")
        reads, counts = 0, {}
        for col, field in zip(columns, row[1:]):
            if not field.isascii() or not field.isdecimal():
                raise ValueError(f"{path.name} line {number} needs nonnegative integer read counts")
            value = int(field)
            reads += value
            if value and col in eligible:
                counts[col] = value
        if reads > 2**63 - 1:
            raise ValueError(f"{path.name} line {number} exceeds the supported read count range")
        totals.update(counts)
        samples[sample] = (reads, counts)
    return samples, totals, len(columns), len(eligible)


def read_counts(args):
    """Apply the original independent, strict sample and ASV count cutoffs."""
    if args.input_fasta:
        return _read_fasta(args.input_fasta)

    flags = _read_flags(args.dada2_directory / "ASVBimeras.txt")
    path = args.dada2_directory / f"{args.amplicon}_seqtab.tsv"
    samples, totals, n_input, n_eligible = _read_table(path, flags, args)
    surviving = {seq for seq, n in totals.items() if n > args.min_asv_readcount}
    audit, retained = [], {}
    for sample, (reads, counts) in samples.items():
        kept = {}
        if not reads:
            status = "no_reads"
        elif not counts:
            status = "no_eligible_asvs"
        elif sum(counts.values()) <= args.min_sample_readcount:
            status = "sample_read_filter"
        else:
            kept = {seq: n for seq, n in counts.items() if seq in surviving}
            status = "retained" if kept else "asv_read_filter"
            if kept:
                retained[sample] = kept
        audit.append(dict(sample_id=sample, input_reads=reads, retained_reads=sum(kept.values()), status=status))

    # The original ASV numbering follows the bimera file, including for ties.
    present = {seq for counts in retained.values() for seq in counts}
    ordered = [seq for seq in flags if seq in present]
    order = {seq: i for i, seq in enumerate(ordered, 1)}
    ids = {seq: f"ASV_{args.amplicon}_{args.name}_{i}" for seq, i in order.items()}
    records = [(sample, ids[seq], counts[seq]) for sample, counts in retained.items()
               for seq in sorted(counts, key=order.get)]
    excluded = [sample for sample in samples if sample not in retained]
    notes = [f"{n_input} input ASVs, {n_eligible} non-bimeras in length range "
             f"[{args.min_length}, {args.max_length}), {len(ids)} retained ASVs",
             f"{len(retained)} of {len(samples)} samples retained",
             f"Excluded samples: {', '.join(excluded)}"]
    return InputBatch({key: seq for seq, key in ids.items()}, records, notes, audit)

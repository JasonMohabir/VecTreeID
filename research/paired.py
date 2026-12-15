"""Aggregate paired hard labels in the VecTreeID S1 archive without publishing sample IDs."""

import argparse
import ast
import csv
import json
import re
from collections import Counter
from hashlib import sha256
from pathlib import Path
from typing import NamedTuple
from xml.etree import ElementTree as ET
from zipfile import ZipFile

SOURCE = "assignment_results/S1_Field_Sample_Assessment_Table.xlsx"
STATUS = {
    "failed artefact filter",
    "locus never sequenced",
    "insufficient reads",
    "no quality passing asvs",
    "no species typing assignments",
    "no assignment possible",
    "no taxonomy dictionary match",
    "no assignment",
    "no assignments",
    "no reads",
    "no blast hits",
    "no quality passing asv",
    "no species typing assignment",
    "no asvs",
    "not assigned",
    "unassigned",
    "n/a",
}
RANKS = {
    "species",
    "subspecies",
    "genus",
    "subgenus",
    "species group",
    "species subgroup",
    "species complex",
    "family",
    "subfamily",
    "tribe",
    "subtribe",
    "order",
    "class",
    "suborder",
    "no rank",
    "clade",
    "superfamily",
    "varietas",
    "forma",
    "strain",
}


class Cell(NamedTuple):
    kind: str
    taxon: str = ""
    rank: str = ""
    form: str = "scalar"

    @property
    def single(self):
        return self.kind in {"species", "other_rank"}


def classify(text):
    text = text.strip()
    if not text:
        return Cell("blank")
    if text.casefold() in STATUS:
        return Cell("no_call")
    try:
        value = ast.literal_eval(text)
    except (SyntaxError, ValueError):
        return Cell("unparsed")
    labels, statuses, unknown = set(), [], []

    def scan(v, depth=0):
        if depth > 8:
            unknown.append(True)
        elif (
            isinstance(v, tuple)
            and len(v) == 4
            and str(v[0]).isdigit()
            and isinstance(v[1], str)
            and v[1].strip()
            and isinstance(v[2], str)
            and isinstance(v[3], int)
        ):
            labels.add((str(v[0]), v[1].strip(), v[2].strip().casefold()))
        elif isinstance(v, (list, set, tuple)) and v:
            for item in v:
                scan(item, depth + 1)
        elif isinstance(v, str) and v.strip().casefold() in STATUS:
            statuses.append(True)
        elif isinstance(v, str) and v.strip().startswith("("):
            try:
                obj = ast.literal_eval(v.strip())
            except (ValueError, SyntaxError):
                unknown.append(True)
            else:
                scan(obj, depth + 1)
        else:
            unknown.append(True)

    scan(value)
    form = type(value).__name__
    if unknown:
        return Cell("unparsed", form=form)
    if len(labels) > 1:
        return Cell("multiple_labels", form=form)
    if labels and statuses:
        return Cell("label_and_status", form=form)
    if not labels:
        return Cell("no_call", form=form)
    tid, _, rank = labels.pop()
    return Cell(
        "species" if rank == "species" else "other_rank",
        tid,
        rank if rank in RANKS else "other",
        form,
    )


def pairing(c, d):
    kinds = {c.kind, d.kind}
    if kinds - {"species", "other_rank", "no_call"}:
        return "unresolved"
    if c.kind == d.kind == "species":
        return "species_agree" if c.taxon == d.taxon else "species_disagree"
    if "species" in kinds:
        return (
            "one_species_other_rank"
            if "other_rank" in kinds
            else "one_species_other_no_call"
        )
    if c.single and d.single:
        return (
            "other_ranks_same_id" if c.taxon == d.taxon else "other_ranks_different_ids"
        )
    return "one_other_rank" if "other_rank" in kinds else "neither_called"


def sheet_rows(path):
    """Read only A:D of the two-header-row S1_Table worksheet."""
    with ZipFile(path) as z:
        first = ET.fromstring(z.read("xl/workbook.xml")).find(".//{*}sheet")
        if first is None or first.get("name") != "S1_Table":
            raise ValueError("Expected S1_Table as the first worksheet")
        needed, raw = set(), []
        with z.open("xl/worksheets/sheet1.xml") as f:
            for _, row in ET.iterparse(f, events=("end",)):
                if not row.tag.endswith("}row"):
                    continue
                cells = {}
                for c in row.findall("{*}c"):
                    ref = c.get("r", "")
                    if not re.fullmatch(r"[ABCD]\d+", ref):
                        continue
                    v = c.findtext("{*}v", "")
                    if c.get("t") == "s":
                        v = int(v)
                        needed.add(v)
                    elif c.get("t") == "inlineStr":
                        v = "".join(t.text or "" for t in c.findall(".//{*}t"))
                    cells[ref[0]] = v
                raw.append([cells.get(k, "") for k in "ABCD"])
                row.clear()
        strings = {}
        if needed:
            with z.open("xl/sharedStrings.xml") as f:
                k = 0
                for _, item in ET.iterparse(f, events=("end",)):
                    if not item.tag.endswith("}si"):
                        continue
                    if k in needed:
                        strings[k] = "".join(
                            t.text or "" for t in item.findall(".//{*}t")
                        )
                    item.clear()
                    k += 1
        rows = [
            [(strings[v] if isinstance(v, int) else v).strip() for v in row]
            for row in raw
        ]
        if (
            len(rows) < 2
            or rows[1][1:] != ["COX1-ITS2", "COX1", "ITS2"]
            or not all(
                word in raw_title
                for word, raw_title in zip(
                    ["Concordance", "Tree", "BLAST"], rows[0][1:]
                )
            )
        ):
            raise ValueError("Unexpected headers in S1_Table")
        return rows[2:]


def summarize(rows):
    ids, counts, cells, cross, groups = (
        set(),
        Counter(),
        Counter(),
        Counter(),
        Counter(),
    )
    for sample, joint, tree, blast in rows:
        if not sample:
            counts["excluded_without_id"] += int(bool(joint or tree or blast))
            continue
        ids.add(sample)
        counts["rows"] += 1
        b, c, d = map(classify, (joint, tree, blast))
        for key, call in (("archive", b), ("COX1", c), ("ITS2", d)):
            cells[key, call.kind, call.rank, call.form] += 1
            counts[key + "_single_taxon"] += int(call.single)
            counts[key + "_species"] += int(call.kind == "species")
        label = pairing(c, d)
        groups[label] += 1
        strict = label == "species_agree"
        counts["both_single_taxon"] += int(c.single and d.single)
        counts["either_species"] += int(c.kind == "species" or d.kind == "species")
        counts["both_species"] += int(c.kind == d.kind == "species")
        counts["strict_species"] += int(strict)
        counts["archive_species_outside_strict"] += int(
            b.kind == "species" and not strict
        )
        counts["strict_same_archive_species"] += int(
            strict and b.kind == "species" and b.taxon == c.taxon
        )
        counts["strict_not_same_archive_species"] += int(
            strict and (b.kind != "species" or b.taxon != c.taxon)
        )
        if b.single:
            relation = (
                "both"
                if b.taxon == c.taxon == d.taxon
                else "COX1"
                if b.taxon == c.taxon
                else "ITS2"
                if b.taxon == d.taxon
                else "neither"
            )
        else:
            relation = ""
        cross[label, c.kind, d.kind, b.kind, b.rank, relation] += 1
    n = counts["rows"]
    if not n:
        raise ValueError("No nonempty sample IDs")
    counts["distinct_sample_ids"] = len(ids)
    counts["repeated_id_rows"] = n - len(ids)
    counts["excluded_without_id"] += 0
    rates = [
        (k, counts[k], n, f"{counts[k] / n:.8f}")
        for k in sorted(counts)
        if k
        not in {
            "distinct_sample_ids",
            "excluded_without_id",
            "repeated_id_rows",
            "rows",
        }
    ]
    m = counts["both_species"]
    rates.append(
        (
            "agreement_given_both_species",
            counts["strict_species"],
            m,
            f"{counts['strict_species'] / m:.8f}" if m else "",
        )
    )
    return dict(
        counts=dict(counts), rates=rates, groups=groups, cells=cells, cross=cross
    )


def main(repo, out):
    path = repo / SOURCE
    stats = summarize(sheet_rows(path))
    out.mkdir(parents=True, exist_ok=True)

    def write(name, header, rows):
        with (out / (name + ".tsv")).open("w", encoding="utf-8", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(header.split())
            w.writerows(rows)

    write("rates", "metric count denominator fraction", stats["rates"])
    write("pairs", "pair rows", sorted(stats["groups"].items()))
    write(
        "cells",
        "source status rank form rows",
        [(*k, v) for k, v in sorted(stats["cells"].items())],
    )
    write(
        "cross",
        "pair COX1 ITS2 archive archive_rank archive_id_matches rows",
        [(*k, v) for k, v in sorted(stats["cross"].items())],
    )
    info = dict(
        source=SOURCE,
        sha256=sha256(path.read_bytes()).hexdigest(),
        sheet="S1_Table",
        columns="A:D",
        counts=stats["counts"],
        pairs=dict(stats["groups"]),
        notes=[
            "Unit is an archived row with a nonempty sample ID. Repeated IDs remain separate.",
            "Archive is column B, COX1 tree is C and ITS2 BLAST is D. The joint rule is not reconstructed.",
            "One unique taxon tuple, including a singleton wrapper, counts as one call at its recorded rank.",
            "Species requires rank species. Subspecies, complexes and groups remain separate from species.",
            "Strict requires two single species calls with the same taxon ID. Empty cells, multiple labels, mixed statuses and unparsed values are unresolved.",
            "A set of recognized failure messages alone is a no-call. Unknown strings remain unparsed.",
            "ID matches compare exact IDs of single calls. Different IDs need not imply incompatible lineages.",
            "Rates use all included rows except agreement_given_both_species, which conditions on two species calls.",
            "There is no independent truth or per-marker weight distribution. These are reporting and agreement rates only.",
        ],
    )
    (out / "summary.json").write_text(
        json.dumps(info, sort_keys=True, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(info, sort_keys=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    main(args.repo, args.out)

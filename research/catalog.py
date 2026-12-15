"""Audit the fixed VecTreeID v0.2.2 catalogs. Python 3.9+, standard library only.

python3 catalog.py --repo /path/to/export --out /path/to/catalog

Only metadata, counts and digests are published. The two markers are joined by
species lineage ID. A shared name does not establish a matched specimen.
"""

import argparse
import ast
import csv
import hashlib
import json
import pickle
import re
import statistics
from collections import Counter, defaultdict
from pathlib import Path
from zipfile import ZipFile

RELEASE = "v0.2.2"
COMMIT = "a6d8584ab75c35086f652487d02d04082b57708e"
PINS = {
    "COX1.reference.msa": "6ab5465bd5aaa33498d941577b2db4b11b35881a",
    "COX1.reference.resolved.nwk": "a97fbeead972cd9e259cc5bbef6b545d220e5a79",
    "ITS2.reference.fasta": "72b25565535eda62d1631ac30804e36f3d5bfb7e",
    "taxonomy.zip": "b7787d3ae7f29bc3bb013038dccba7db56d419c8",
}
MEMBER = "taxonomy/ncbi_taxon_lineage.diptera.dict.pkl"
SOURCES = {"COX1": "COX1.reference.msa", "ITS2": "ITS2.reference.fasta"}
MASKS = {
    "COX1": {
        "full": None,
        "ends451": (227, 224),
        "ends453": (227, 226),
        "ends300": (150, 150),
        "ends500": (250, 250),
    },
    "ITS2": {"full": None},
}
BINOMIAL = r"[A-Z][a-z]+ [a-z][a-z-]+"
UNKNOWN = (
    "source_accession",
    "voucher",
    "country",
    "region",
    "collection_date",
    "source_release",
    "identification_method",
)
BLANK = ("", "", "", -1)


def file_info(path):
    n = path.stat().st_size
    blob = hashlib.sha1(f"blob {n}\0".encode())
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1048576), b""):
            blob.update(chunk)
            sha.update(chunk)
    return dict(
        file=path.name, bytes=n, git_blob=blob.hexdigest(), sha256=sha.hexdigest()
    )


def digest(s):
    return hashlib.sha256(s.encode("utf-8")).hexdigest()


def join(values):
    return "|".join(sorted(set(values) - {""}))


def tsv(out, name, rows, fields=None):
    with (out / (name + ".tsv")).open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(
            f, fields or list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


class Plain(pickle.Unpickler):
    def find_class(self, module, name):
        raise pickle.UnpicklingError("Only plain data permitted")

    def persistent_load(self, pid):
        raise pickle.UnpicklingError("Persistent references not permitted")


def lineages(path, ids):
    # Called only after checking the archive's pinned blob ID.
    with ZipFile(path) as z, z.open(MEMBER) as f:
        raw = Plain(f).load()
    if type(raw) is not dict:
        raise ValueError("Expected a lineage dictionary")
    result = {}
    for tid in sorted(ids):
        rows = raw.get(tid, [])
        if not isinstance(rows, (list, tuple)) or any(
            not isinstance(x, (tuple, list)) or len(x) != 4 or not isinstance(x[3], int)
            for x in rows
        ):
            raise ValueError(f"Malformed lineage for {tid}")
        result[tid] = sorted(
            ((str(a), str(b), str(c), d) for a, b, c, d in rows), key=lambda x: x[3]
        )
    return result


def fasta(path):
    header = None
    chunks = []
    with path.open(encoding="utf-8-sig") as f:
        for line in f:
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks).upper()
                header = line[1:].strip()
                chunks = []
            elif line.strip():
                if header is None:
                    raise ValueError(f"Unexpected content before header in {path.name}")
                chunks.append("".join(line.split()))
    if header is not None:
        yield header, "".join(chunks).upper()


def parse(header):
    ref, sep, tail = header.partition("|")
    if not sep or not ref:
        raise ValueError(f"Missing reference ID in {header}")
    if tail.startswith("("):
        taxon, name, rank, _depth = ast.literal_eval(tail)
    else:
        taxon, _, name = tail.partition("|")
        rank = ""
    if not str(taxon).isdigit():
        raise ValueError(f"Missing numeric taxon ID in {header}")
    return ref, str(taxon), name, rank


def tree_counts(path):
    # Only the fixed unquoted, branch-length Newick in PINS is supported.
    s = path.read_text(encoding="utf-8").strip()
    tips = re.findall(r"(?<=[(,])([^(),:;]+):", s)
    if (
        not s.endswith(";")
        or s.count("(") != s.count(")")
        or len(tips) != s.count(",") + 1
        or not all(t.startswith("Reference_") for t in tips)
    ):
        raise ValueError("Unexpected Newick layout in tagged tree")
    return Counter(tips)


def taxonomy_fields(tid, hname, hrank, lineage):
    by_rank = {x[2]: x for x in lineage}
    deepest = lineage[-1] if lineage else BLANK
    terminal = next((x for x in reversed(lineage) if x[0] == tid), BLANK)
    species = by_rank.get("species", BLANK)
    flags = []
    if not lineage:
        flags.append("missing_lineage")
    elif deepest[0] != tid:
        flags.append("lineage_end_mismatch")

    def norm(name):
        return " ".join(name.replace("-", " ").replace("_", " ").split())

    if hname and terminal[1] and norm(hname) != norm(terminal[1]):
        flags.append("name_mismatch")
    if hrank and terminal[2] and hrank != terminal[2]:
        flags.append("rank_mismatch")
    if not species[0]:
        flags.append("no_species_rank")
    elif not re.fullmatch(BINOMIAL, species[1]):
        flags.append("nonbinomial_species")
    if len({x[0] for x in lineage if x[2] == "species"}) > 1:
        flags.append("multiple_species_ancestors")
    fields = dict(taxon_id=tid, taxon_name=terminal[1], taxon_rank=terminal[2])
    for rank in ("family", "genus", "species"):
        node = by_rank.get(rank, BLANK)
        fields[rank + "_id"] = node[0]
        fields[rank] = node[1]
    fields["binomial"] = int(bool(re.fullmatch(BINOMIAL, species[1])))
    return fields, flags


def records(marker, raw, tax, tips):
    headers = Counter(h for h, _ in raw)
    refs = Counter(h.partition("|")[0] for h, _ in raw)
    labels = Counter(parse(h)[1] for h, _ in raw)
    low = 400 if marker == "COX1" else 100
    result = []
    for i, (header, seq) in enumerate(raw, 1):
        ref, tid, name, rank = parse(header)
        meta, flags = taxonomy_fields(tid, name, rank, tax[tid])
        dna = seq.replace("-", "").replace(".", "")
        a = sum(dna.count(c) for c in "ACGT")
        invalid = len(set(dna) - set("ACGTRYSWKMBDHVN")) > 0
        gap_n = len(seq) - len(dna)
        if not dna:
            flags.append("empty")
        if invalid:
            flags.append("non_iupac")
        if len(dna) > a:
            flags.append("non_acgt")
        if gap_n:
            flags.append("alignment_gap")
        if headers[header] > 1:
            flags.append("duplicate_header")
        if refs[ref] > 1:
            flags.append("reused_reference_id")
        if marker == "COX1" and tips[header] != headers[header]:
            flags.append("tree_tip_count_mismatch")
        result.append(
            dict(
                marker=marker,
                row_id=f"{marker}_{i:06d}",
                reference_id=ref,
                reference_id_count=refs[ref],
                header=header,
                header_count=headers[header],
                header_name=name,
                header_rank=rank,
                **meta,
                taxon_records=labels[tid],
                tree_tip_count=tips[header] if marker == "COX1" else "",
                columns=len(seq),
                bases=len(dna),
                non_acgt=len(dna) - a,
                gaps=gap_n,
                in_dada2_query_length_range=int(low <= len(dna) < 500),
                full_sha256=digest(dna),
                flags=flags,
                **{k: "unknown" for k in UNKNOWN},
                _seq=seq,
            )
        )
    return result


def bins(rows, key):
    result = defaultdict(list)
    for row in rows:
        if row[key]:
            result[row[key]].append(row)
    return result


def unique(rows, key):
    return {r[key] for r in rows if r[key]}


def signature(seq, ends):
    if ends:
        left, right = ends
        if left + right > len(seq):
            raise ValueError("Mask spans more columns than available")
        return seq[:left] + seq[-right:]
    return seq.replace("-", "").replace(".", "")


def common_lineage(ids, tax):
    if not ids or any(not tax[k] for k in ids):
        return BLANK
    nodes = set.intersection(*(set(tax[k]) for k in ids))
    return max(nodes, key=lambda x: (x[3], x[0]), default=BLANK)


DUP_FIELDS = (
    "marker mask sha256 records rows reference_ids taxon_ids species_ids "
    "unresolved_rows repeated_taxon cross_taxon cross_species shared_id "
    "shared_name shared_rank clean_acgt"
).split()


def masks(marker, data, tax):
    summary, duplicates = [], []
    for mask, ends in MASKS[marker].items():
        signatures = {r["row_id"]: signature(r["_seq"], ends) for r in data}
        for scope in ("all", "Culicidae"):
            for subset in ("all", "binomial"):
                rows = [
                    r
                    for r in data
                    if (scope == "all" or r["family"] == scope)
                    and (subset == "all" or r["binomial"])
                ]
                groups = defaultdict(list)
                for r in rows:
                    s = signatures[r["row_id"]]
                    if s:
                        groups[s].append(r)
                mixed = [v for v in groups.values() if len(unique(v, "taxon_id")) > 1]
                cross = [v for v in groups.values() if len(unique(v, "species_id")) > 1]
                repeats = [v for v in groups.values() if len(v) > 1]
                summary.append(
                    dict(
                        marker=marker,
                        mask=mask,
                        scope=scope,
                        subset=subset,
                        first_columns=ends[0] if ends else "",
                        last_columns=ends[1] if ends else "",
                        records=len(rows),
                        observed=sum(map(len, groups.values())),
                        patterns=len(groups),
                        repeated_patterns=len(repeats),
                        repeated_records=sum(map(len, repeats)),
                        taxon_ids=len(unique(rows, "taxon_id")),
                        species_ids=len(unique(rows, "species_id")),
                        no_species_records=sum(not r["species_id"] for r in rows),
                        cross_taxon_patterns=len(mixed),
                        cross_taxon_records=sum(map(len, mixed)),
                        cross_species_patterns=len(cross),
                        cross_species_records=sum(map(len, cross)),
                        cross_species_ids=len(
                            {r["species_id"] for v in cross for r in v} - {""}
                        ),
                        non_acgt_records=sum(
                            len(v) for s, v in groups.items() if set(s) - set("ACGT")
                        ),
                    )
                )
                if scope != "all" or subset != "all":
                    continue
                for s, group in groups.items():
                    h = digest(s)
                    if mask != "full":
                        for r in group:
                            r[mask + "_sha256"] = h
                    if len(group) < 2:
                        continue
                    tids, sids = unique(group, "taxon_id"), unique(group, "species_id")
                    shared = common_lineage(tids, tax)
                    by_taxon = Counter(r["taxon_id"] for r in group)
                    for r in group:
                        if by_taxon[r["taxon_id"]] > 1:
                            r["flags"].append(mask + "_repeat_within_taxon")
                        if len(tids) > 1:
                            r["flags"].append(mask + "_cross_taxon")
                        if len(sids) > 1:
                            r["flags"].append(mask + "_cross_species")
                    duplicates.append(
                        dict(
                            marker=marker,
                            mask=mask,
                            sha256=h,
                            records=len(group),
                            rows=join(r["row_id"] for r in group),
                            reference_ids=join(r["reference_id"] for r in group),
                            taxon_ids=join(tids),
                            species_ids=join(sids),
                            unresolved_rows=sum(not r["species_id"] for r in group),
                            repeated_taxon=int(len(group) > len(tids)),
                            cross_taxon=int(len(tids) > 1),
                            cross_species=int(len(sids) > 1),
                            shared_id=shared[0],
                            shared_name=shared[1],
                            shared_rank=shared[2],
                            clean_acgt=int(not set(s) - set("ACGT")),
                        )
                    )
    return summary, duplicates


def inventory(rows, key):
    result = []
    for taxid, group in sorted(bins(rows, key).items()):
        name_key = "species" if key == "species_id" else "taxon_name"
        row = {
            key: taxid,
            name_key: join(unique(group, name_key)),
            "family": join(unique(group, "family")),
            "genus": join(unique(group, "genus")),
            "binomial": min(r["binomial"] for r in group),
            "markers": join(unique(group, "marker")),
        }
        if key == "taxon_id":
            for field in ("taxon_rank", "species_id", "species"):
                row[field] = join(unique(group, field))
        for marker in SOURCES:
            selected = [r for r in group if r["marker"] == marker]
            row[marker + "_records"] = len(selected)
            row[marker + "_full_patterns"] = len(unique(selected, "full_sha256"))
            row[marker + "_full_conflict_rows"] = sum(
                "full_cross_species" in r["flags"] for r in selected
            )
        result.append(row)
    return result


def main(repo, out):
    root = repo / "reference_databases"
    inputs = [file_info(root / k) for k in PINS]
    for row in inputs:
        if row["git_blob"] != PINS[row["file"]]:
            raise ValueError(
                f"{row['file']} differs from {RELEASE}. Refusing mixed sources."
            )
    raw = {marker: list(fasta(root / file)) for marker, file in SOURCES.items()}
    if any(len(s) != 641 for _, s in raw["COX1"]):
        raise ValueError("Unexpected COX1 alignment width")
    ids = {parse(h)[1] for records_ in raw.values() for h, _ in records_}
    tax = lineages(root / "taxonomy.zip", ids)
    tips = tree_counts(root / "COX1.reference.resolved.nwk")
    aligned = Counter(h for h, _ in raw["COX1"])
    tree = [
        dict(
            header=h,
            alignment_count=aligned[h],
            tree_count=tips[h],
            counts_match=int(aligned[h] == tips[h]),
        )
        for h in sorted(tips.keys() | aligned.keys())
    ]
    combined, coverage, mask_table, duplicates, flags = [], [], [], [], []
    for marker in SOURCES:
        rows = records(marker, raw[marker], tax, tips)
        stats, repeated = masks(marker, rows, tax)
        mask_table.extend(stats)
        duplicates.extend(repeated)
        for row in rows:
            del row["_seq"]
        combined.extend(rows)
        for scope in ("all", "Culicidae"):
            selected = [r for r in rows if scope == "all" or r["family"] == scope]
            lengths = [r["bases"] for r in selected]
            counts = Counter(f for r in selected for f in set(r["flags"]))
            for flag in sorted(counts):
                flags.append(
                    dict(
                        marker=marker,
                        scope=scope,
                        flag=flag,
                        flagged=counts[flag],
                        records=len(selected),
                    )
                )
            species = bins(selected, "species_id")
            coverage.append(
                dict(
                    marker=marker,
                    scope=scope,
                    records=len(selected),
                    reference_ids=len(unique(selected, "reference_id")),
                    headers=len(unique(selected, "header")),
                    taxon_ids=len(unique(selected, "taxon_id")),
                    species_ids=len(species),
                    genera=len(unique(selected, "genus_id")),
                    families=len(unique(selected, "family_id")),
                    binomial_species_ids=len(
                        {r["species_id"] for r in selected if r["binomial"]}
                    ),
                    single_record_species=sum(len(v) == 1 for v in species.values()),
                    single_pattern_species=sum(
                        len(unique(v, "full_sha256")) == 1 for v in species.values()
                    ),
                    no_species_records=sum(not r["species_id"] for r in selected),
                    min_bases=min(lengths, default=""),
                    max_bases=max(lengths, default=""),
                    median_bases=statistics.median(lengths) if lengths else "",
                    known_country_records=0,
                    known_voucher_records=0,
                    known_accession_records=0,
                )
            )
    taxa = inventory(combined, "taxon_id")
    species = inventory(combined, "species_id")
    overlap = []
    for scope in ("all", "Culicidae"):
        for subset in ("all", "binomial"):
            group = [
                s
                for s in species
                if (scope == "all" or s["family"] == scope)
                and (subset == "all" or s["binomial"])
            ]
            labels = Counter(s["markers"] for s in group)
            overlap.append(
                dict(
                    scope=scope,
                    subset=subset,
                    union_species=len(group),
                    both=labels["COX1|ITS2"],
                    COX1_only=labels["COX1"],
                    ITS2_only=labels["ITS2"],
                )
            )
    for row in combined:
        row["flags"] = join(row["flags"])
    all_fields = list(dict.fromkeys(k for row in combined for k in row))
    out.mkdir(parents=True, exist_ok=True)
    tables = {
        "inputs": inputs,
        "tree_labels": tree,
        "records": combined,
        "taxa": taxa,
        "species": species,
        "overlap": overlap,
        "coverage": coverage,
        "masks": mask_table,
        "duplicates": duplicates,
        "quality": flags,
    }
    schema = {
        "records": all_fields,
        "duplicates": DUP_FIELDS,
        "quality": ["marker", "scope", "flag", "flagged", "records"],
    }
    for name, data in tables.items():
        tsv(out, name, data, schema.get(name))
    manifest = dict(
        schema=1,
        tag=RELEASE,
        commit=COMMIT,
        taxonomy_member=MEMBER,
        source=f"https://github.com/JasonMohabir/VecTreeID/tree/{COMMIT}/reference_databases",
        script_sha256=file_info(Path(__file__))["sha256"],
        inputs=inputs,
        outputs=[
            dict(file_info(out / (name + ".tsv")), rows=len(data))
            for name, data in tables.items()
        ],
        tree_counts_match=(tips == aligned),
        markers=coverage,
        species_overlap=overlap,
        definitions=[
            "No specimens or sequences were added or excluded. Row IDs use marker and 1-based file order.",
            "Taxon IDs come from headers. Species IDs use the deepest species-rank node of the bundled lineage.",
            f"Binomial selects a species name by regex {BINOMIAL} only. It does not validate the name.",
            "Culicidae uses the bundled family name. All includes records without a family.",
            "Overlap counts distinct shared species IDs. There is no specimen pairing or evidence of geographic coverage.",
            "Full hashes are SHA-256 of uppercase ungapped records. Gaps are '-' or '.'. No reverse complements are merged.",
            "End masks concatenate the indicated first and last COX1 alignment columns. ITS2 lacks common aligned coordinates.",
            "Non-ACGT symbols compare literally. Empty observations do not enter signature groups.",
            "Duplicates lists repeated strings per marker and mask. Missing species IDs do not count as distinct species.",
            "A cross-species match may reflect a shared marker or an annotation issue. No causal label was assigned.",
            "Shared lineage is the deepest node present in all involved lineages. Absent lineages yield blanks.",
            "Length indicators use DADA2 query ranges [400,500) COX1 and [100,500) ITS2. They do not filter references.",
            "Quality counts include only observed flags. A row may carry multiple flags. Tree checks compare label multiplicities.",
            "Unknown source, voucher and collection fields reflect absent per-record links in the four pinned inputs.",
        ],
    )
    (out / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(
        json.dumps(
            dict(coverage=coverage, overlap=overlap, tree_counts_match=tips == aligned),
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--repo", type=Path, required=True, help="Root of a VecTreeID v0.2.2 export"
    )
    parser.add_argument(
        "--out", type=Path, required=True, help="Destination for metadata only"
    )
    args = parser.parse_args()
    main(args.repo, args.out)

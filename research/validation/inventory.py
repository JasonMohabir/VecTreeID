"""Identify conflicts and missing reference support without moving test cases into training."""

from collections import Counter, defaultdict
from pathlib import Path

from acquire import digest, read, save
from design import mask
from engine import fa


def main():
    labels = {r["taxon"]: r for r in read("report/labels.tsv")}
    curated = {
        r["header"]: r for r in read("report/curation.tsv") if r["status"] == "accepted"
    }
    source = {r["accession"]: r for r in read("report/sources.tsv")}
    counts = defaultdict(Counter)
    conflicts = []
    for arm in ["release", "extended"]:
        members = defaultdict(lambda: defaultdict(list))
        ids = {
            row.split("\t")[0]: row.split(";")[-1]
            for row in Path(arm + "/taxa.tsv").read_text().splitlines()
        }
        for k, s in fa(arm + "/ref.fa").items():
            tax = ids[k]
            pattern = digest(mask(s))
            members[pattern][tax].append(k)
            c = counts[tax]
            c[arm] += 1
            if arm == "extended" and k in curated:
                row = curated[k]
                c["backed_additions"] += int(row["backed"])
                c["new_accessions"] += 1
                c["linked_sources"] += int(bool(source[row["accession"]]["group"]))
        for p, taxa in sorted(members.items()):
            for tax in taxa:
                counts[tax][arm + "_patterns"] += 1
                if len(taxa) > 1:
                    counts[tax][arm + "_conflicts"] += 1
            if len(taxa) > 1:
                conflicts.append(
                    dict(
                        arm=arm,
                        sha451=p,
                        species_ids="|".join(sorted(taxa)),
                        names="|".join(labels[t]["name"] for t in sorted(taxa)),
                        tips=",".join(k for t in sorted(taxa) for k in taxa[t]),
                    )
                )
    save("report/conflicts.tsv", conflicts)
    panel = defaultdict(list)
    for r in read("report/cases.tsv"):
        panel[r["truth"]].append(r)
    for r in read("report/curation.tsv"):
        if r["status"] in [
            "full_label_conflict",
            "whole_record_label_conflict",
            "coding_review",
        ]:
            counts[r["species"]]["held_for_review"] += 1
            labels.setdefault(r["species"], dict(family="Culicidae", name=r["name"]))
    rows = []
    for t in sorted(set(counts) | set(panel)):
        q = panel[t]
        z = labels.get(t)
        if z and z["family"] != "Culicidae":
            continue
        c = counts[t]
        rows.append(
            dict(
                taxon=t,
                name=z["name"] if z else q[0]["label"],
                **{
                    k: c[k]
                    for k in [
                        "release",
                        "extended",
                        "new_accessions",
                        "backed_additions",
                        "linked_sources",
                        "held_for_review",
                        "release_patterns",
                        "extended_patterns",
                        "release_conflicts",
                        "extended_conflicts",
                    ]
                },
                primary_rows=len(q),
                primary_sources=len({r["study"] for r in q}),
                gappa_calls=sum(bool(r["extended_gappa"]) for r in q),
                gappa_disagreements=sum(
                    bool(r["extended_gappa"]) and r["extended_gappa"] != t for r in q
                ),
                information_calls=sum(bool(r["extended_information"]) for r in q),
                information_disagreements=sum(
                    bool(r["extended_information"]) and r["extended_information"] != t
                    for r in q
                ),
            )
        )
    save(
        "report/support.tsv",
        sorted(
            rows,
            key=lambda r: (
                bool(r["extended"]),
                -r["primary_sources"],
                -r["primary_rows"],
                r["name"],
            ),
        ),
    )


if __name__ == "__main__":
    main()

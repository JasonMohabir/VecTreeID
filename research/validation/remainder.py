"""Search remaining named ENA records for missed coordinates, without using classification outcomes."""

import re
import subprocess
import time
from pathlib import Path

from acquire import BINOMIAL, digest, read, request, save
from Bio import SeqIO


def select():
    base = {r["accession"] for r in read("selected.tsv")}
    pool = sorted(
        (
            r
            for r in read("short.tsv")
            if r["accession"] not in base
            and re.fullmatch(BINOMIAL, r["scientific_name"])
            and "unverified" not in r["description"].lower()
        ),
        key=lambda r: (-int(r["base_count"]), r["accession"]),
    )
    rows = []
    for r in pool:
        rows.append(
            dict(
                accession=r["accession"],
                scientific_name=r["scientific_name"],
                tax_id=r["tax_id"],
                length=int(r["base_count"]),
                first_public=r["first_public"],
                study=r["study_accession"],
                sample=r["sample_accession"],
                voucher=r["specimen_voucher"],
                country=r["country"].split(":")[0].strip(),
                identifier_listed=int(bool(r["identified_by"])),
                doi=r["doi"],
                year=next(
                    iter(
                        re.findall(
                            r"(?<![0-9])(?:19|20)\d\d(?![0-9])", r["collection_date"]
                        )
                    ),
                    "",
                ),
                previous=0,
                source="short",
            )
        )
    save("reserve.tsv", rows)


def scan():
    folder = Path("reserve")
    folder.mkdir(exist_ok=True)
    pool = read("reserve.tsv")
    keys = [r["accession"] for r in pool]
    found = set()
    with open("reserve_matches.tsv", "w") as dest:
        print(
            "accession",
            "version",
            "sha256",
            "max_ungapped_overlap",
            "candidate",
            sep="\t",
            file=dest,
        )
        for i in range(0, len(keys), 180):
            batch = keys[i : i + 180]
            name = folder / digest(",".join(batch))[:16]
            p = name.with_suffix(".fa")
            if not p.exists():
                request(
                    "https://www.ebi.ac.uk/ena/browser/api/fasta/" + ",".join(batch), p
                )
                time.sleep(0.35)
            records = {
                r.id.split("|")[-1].split(".")[0]: r for r in SeqIO.parse(p, "fasta")
            }
            if set(records) != set(batch):
                raise ValueError((len(records), len(batch), p))
            m = name.with_suffix(".hit")
            if not m.exists():
                subprocess.run(
                    [
                        "blastn",
                        "-task",
                        "blastn",
                        "-word_size",
                        "15",
                        "-query",
                        str(p),
                        "-db",
                        "coordinate_db",
                        "-max_hsps",
                        "1",
                        "-max_target_seqs",
                        "5",
                        "-num_threads",
                        "4",
                        "-outfmt",
                        "6 qseqid qstart qend sstart send gapopen length pident",
                        "-out",
                        str(m),
                    ],
                    check=True,
                )
            lengths = {}
            for line in m.read_text().splitlines():
                ident, x, y, a, b, g, n, pi = line.split()
                k = ident.split("|")[-1].split(".")[0]
                x, y, a, b, g, n = map(int, (x, y, a, b, g, n))
                if g or float(pi) < 75:
                    continue
                lengths[k] = max(n, lengths.get(k, 0))
                direction = 1 if b > a else -1
                left = x - 1 - (a - 1) * direction
                right = left + 640 * direction
                if (
                    n >= 550
                    and min(left, right) >= 0
                    and max(left, right) < len(records[k])
                ):
                    found.add(k)
            for k in batch:
                print(
                    k,
                    records[k].id.split("|")[-1],
                    digest(str(records[k].seq).upper()),
                    lengths.get(k, 0),
                    int(k in found),
                    sep="\t",
                    file=dest,
                )
            if i % 900 == 0:
                print(i, len(found), flush=True)
            dest.flush()
    print("screened", len(keys), "possible", len(found))
    if found:
        save("reserve_hits.tsv", [r for r in pool if r["accession"] in found])


if __name__ == "__main__":
    if not Path("reserve.tsv").exists():
        select()
    scan()

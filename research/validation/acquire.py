"""Acquire ENA metadata and cache public insect records for retrospective testing."""

import argparse
import csv
import hashlib
import re
import subprocess
import time
from pathlib import Path

FIELDS = "accession,scientific_name,tax_id,description,base_count,first_public,study_accession,sample_accession,specimen_voucher,country,identified_by,doi,collection_date"
FILTERS = {
    "short": 'tax_tree(7157) AND base_count>=641 AND base_count<13000 AND (description="*oxidase*" OR description="*COI*" OR description="*cox1*" OR description="*mitochondri*")',
    "long": 'tax_tree(7157) AND base_count>=13000 AND base_count<=20500 AND description="*mitochondri*"',
}
BINOMIAL = r"[A-Z][a-z]+ [a-z][a-z-]+"


def digest(x):
    return hashlib.sha256(x.encode()).hexdigest()


def read(p):
    with open(p, encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(p, rows):
    with open(p, "w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(
            f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


def request(url, p, args=()):
    temp = p.with_suffix(".tmp")
    subprocess.run(
        [
            "curl",
            "-fSs",
            "--retry",
            "3",
            "--max-time",
            "210",
            *args,
            url,
            "-o",
            str(temp),
        ],
        check=True,
    )
    temp.replace(p)


def select(previous):
    prior = {
        r["accession"]
        for folder in ("external", "transfer")
        for r in read(previous / folder / "selected.tsv")
    }
    selected = {}
    for key, pattern in FILTERS.items():
        p = Path(key + ".tsv")
        if not p.exists():
            request(
                "https://www.ebi.ac.uk/ena/portal/api/search",
                p,
                [
                    "-G",
                    "--data-urlencode",
                    "query=" + pattern,
                    "--data-urlencode",
                    "result=sequence",
                    "--data-urlencode",
                    "limit=0",
                    "--data-urlencode",
                    "fields=" + FIELDS,
                    "--data-urlencode",
                    "format=tsv",
                ],
            )
        for r in read(p):
            acc = r["accession"]
            desc = r["description"].lower()
            bp = int(r["base_count"])
            if acc not in prior:
                if (
                    not re.fullmatch(BINOMIAL, r["scientific_name"])
                    or "unverified" in desc
                ):
                    continue
                if key == "short":
                    marker = re.search(
                        r"\b(?:cox1|coi|co1)\b|cytochrome (?:c )?oxidase subunit (?:1|i)\b",
                        desc,
                    )
                    if not (
                        bp >= 3000
                        or (
                            marker
                            and (
                                bp >= 1000
                                or re.search(r"3.prime|3.p|3[’']|coi-3|3end", desc)
                            )
                        )
                        or ("KP942677" <= acc <= "KP942777")
                    ):
                        continue
            row = dict(
                accession=acc,
                scientific_name=r["scientific_name"],
                tax_id=r["tax_id"],
                length=bp,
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
                previous=int(acc in prior),
                source=key,
            )
            selected[acc] = row
    print(
        "selected",
        len(selected),
        "previous",
        len(prior),
        "missing",
        sorted(prior - set(selected))[:10],
        flush=True,
    )
    assert prior <= set(selected)
    save(
        "selected.tsv",
        sorted(selected.values(), key=lambda r: (r["source"], r["accession"])),
    )


def batches():
    records = read("selected.tsv")
    for key, count in [("long", 40), ("short", 70)]:
        ids = [r["accession"] for r in records if r["source"] == key]
        for i in range(0, len(ids), count):
            keys = ids[i : i + count]
            yield (
                keys,
                Path("ena") / (key + "-" + digest(",".join(keys))[:16] + ".embl"),
            )


def fetch():
    Path("ena").mkdir(exist_ok=True)
    for i, (keys, p) in enumerate(batches()):
        if not p.exists():
            request("https://www.ebi.ac.uk/ena/browser/api/embl/" + ",".join(keys), p)
            time.sleep(0.4)
        found = re.findall(r"^ID +([A-Z0-9_]+);", p.read_text(), re.M)
        if sorted(found) != sorted(keys):
            raise ValueError((p, set(keys) - set(found)))
        print(i, len(keys), p, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--select",
        type=Path,
        help="directory containing the previous external and transfer panels",
    )
    args = parser.parse_args()
    if args.select:
        select(args.select)
    fetch()

import csv
import hashlib
import json
import os
import re
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path as P

from Bio import SeqIO

from design import mask, write


def h(x):
    return hashlib.sha256(x.encode()).hexdigest()


def read(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def dump(p, d):
    with open(p, "w") as f:
        w = csv.DictWriter(
            f, fieldnames=list(d[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(d)


def run(folder="external"):
    P(folder).mkdir(exist_ok=True)
    os.chdir(folder)
    if not P("selected.tsv").exists():
        pool = [
            r
            for r in read("sizes.tsv")
            if "mitochondri" in r["description"].lower()
            and "unverified" not in r["description"].lower()
            and re.fullmatch("[A-Z][a-z]+ [a-z][a-z-]+", r["scientific_name"])
            and "2025-01-01" <= r["first_public"] <= "2026-12-15"
        ]
        counts = Counter()
        selected = []
        for r in sorted(pool, key=lambda x: h(x["accession"])):
            if counts[r["tax_id"]] < 5:
                selected.append(r)
                counts[r["tax_id"]] += 1
        print("eligible/selected", len(pool), len(selected), len(counts))
        dump("selected.tsv", selected)
    records = read("selected.tsv")
    accs = [r["accession"] for r in records]
    fasta = {}
    for start in range(0, len(accs), 25):
        group = accs[start : start + 25]
        f = P("part" + str(start) + ".fa")
        if not f.exists():
            subprocess.run(
                [
                    "curl",
                    "-fsSL",
                    "--retry",
                    "3",
                    "--max-time",
                    "90",
                    "https://www.ebi.ac.uk/ena/browser/api/fasta/" + ",".join(group),
                    "-o",
                    str(f),
                ],
                check=True,
            )
            time.sleep(0.4)
        block = {i.id.split("|")[1]: i for i in SeqIO.parse(f, "fasta")}
        assert set(block) == set(group), (start, set(group) - set(block))
        fasta.update(block)
    write(P("raw.fa"), ((k, str(v.seq)) for k, v in fasta.items()))
    if not P("hits.tsv").exists():
        subprocess.run(
            [
                "makeblastdb",
                "-in",
                "../../reference_databases/COX1.reference.msa",
                "-dbtype",
                "nucl",
                "-out",
                "bounds",
            ],
            check=True,
        )
        subprocess.run(
            [
                "blastn",
                "-task",
                "blastn",
                "-word_size",
                "15",
                "-query",
                "raw.fa",
                "-db",
                "bounds",
                "-max_hsps",
                "1",
                "-max_target_seqs",
                "5",
                "-num_threads",
                "5",
                "-outfmt",
                "6 qseqid sseqid qstart qend sstart send gapopen length pident bitscore",
                "-out",
                "hits.tmp",
            ],
            check=True,
        )
        P("hits.tmp").replace("hits.tsv")
    loc = defaultdict(list)
    for s in open("hits.tsv"):
        q, ref, x, y, a, b, g, length, pi, score = s.strip().split("\t")
        x, y, a, b, g, length = map(int, (x, y, a, b, g, length))
        if g or length < 550 or float(pi) < 75:
            continue
        direction = 1 if b > a else -1
        left = x - 1 - (a - 1) * direction
        right = left + 640 * direction
        if min(left, right) >= 0 and max(left, right) < len(fasta[q].seq):
            loc[q].append((left, right, direction))
    refs = json.load(open("../../seq.json"))
    met = json.load(open("../../met.json"))
    known = {v["species"] for v in met.values()}
    rh = {mask(s) for s in refs.values()}
    rf = set(refs.values())
    use = {}
    audit = []
    for r in records:
        k = r["accession"]
        r = dict(r)
        r.update(
            version=fasta[k].id.split("|")[-1],
            matches=len(loc[k]),
            start="",
            end="",
            signature="",
            present=int(r["tax_id"] in known),
            exact641="",
            exact451="",
            status="no_qualified_interval",
        )
        if loc[k]:
            if len(set(loc[k])) != 1:
                r["status"] = "conflicting_intervals"
            else:
                x, y, sign = loc[k][0]
                s = fasta[k].seq[min(x, y) : max(x, y) + 1]
                s = str(s if sign > 0 else s.reverse_complement()).upper()
                assert len(s) == 641
                r.update(
                    start=x + 1,
                    end=y + 1,
                    signature=h(s),
                    exact641=int(s in rf),
                    exact451=int(mask(s) in rh),
                )
                if set(s) - set("ACGT"):
                    r["status"] = "ambiguous"
                else:
                    r["status"] = "ok"
                    use[k] = s
        audit.append(r)
    dump("panel_audit.tsv", audit)
    print("filters", Counter(r["status"] for r in audit))
    write(P("queries.fa"), ((k, mask(v)) for k, v in use.items()))
    write(P("ends.fa"), ((k, v[:227] + "N" * 10 + v[-224:]) for k, v in use.items()))
    write(P("complete.fa"), use.items())


if __name__ == "__main__":
    run()

"""Project independent accession candidates and group by public study evidence."""

import re
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

from acquire import batches, digest, read, request, save
from Bio import SeqIO
from Bio.Seq import Seq
from curate import clean_voucher, paper, stop
from design import mask, write
from engine import fa


class Union:
    def __init__(self):
        self.parent = {}

    def find(self, x):
        p = self.parent.setdefault(x, x)
        if x != p:
            self.parent[x] = self.find(p)
        return self.parent[x]

    def join(self, a, b):
        x, y = sorted((self.find(a), self.find(b)))
        self.parent[y] = x


def extract(block):
    k, version = re.search(r"^ID\s+(\S+); SV (\d+);", block, re.M).groups()
    if "\nSQ   " not in block:
        # ENA CON records describe an assembly in place of a literal sequence.
        if "\nCO   " not in block:
            raise ValueError("Missing sequence: " + k)
        p = Path("ena") / (k + ".fa")
        if not p.exists():
            request("https://www.ebi.ac.uk/ena/browser/api/fasta/" + k, p)
        record = SeqIO.read(p, "fasta")
        assert record.id.split("|")[-1] == k + "." + version
        seq = str(record.seq).upper()
    else:
        seq = re.sub(
            "[^A-Za-z]", "", block.split("\nSQ   ")[1].split("\n", 1)[1]
        ).upper()
    if not seq or set(seq) - set("ACGTRYSWKMBDHVN"):
        raise ValueError(k)
    titles = [
        "".join(re.findall(r"[a-z0-9]+", t.lower()))
        for t in re.findall(
            r'^RT   "(.+?)";', re.sub(r'\nRT   (?!")', " ", block), re.M
        )
    ]
    pmid = set(re.findall(r"^RX   PUBMED; (\d+)", block, re.M))
    doi = set(re.findall(r"^RX   DOI; (\S+)", block, re.M))
    tokens = (
        {"title:" + t for t in titles if len(t) > 20}
        | {"pmid:" + v for v in pmid}
        | {"doi:" + v.rstrip(".").lower() for v in doi}
    )
    # Drop generic record descriptions from publications when no title is supplied.
    return k, k + "." + version, seq, tokens, "|".join(sorted(pmid))


def prepare():
    ledger = {x["accession"]: x for x in read("selected.tsv")}
    keyset = {}
    sequences = {}
    links = Union()
    for ids, f in batches():
        for b in f.read_text().split("\n//"):
            if not b.strip():
                continue
            k, version, seq, tokens, pmid = extract(b)
            r = ledger[k]
            r.update(version=version, pubmed=pmid)
            if len(seq) != int(r["length"]):
                raise ValueError((k, "length changed"))
            if r["doi"]:
                tokens.add("doi:" + r["doi"].lower())
            if r["study"]:
                tokens.add("project:" + r["study"])
            if paper(k):
                tokens.add("publication:" + paper(k))
            keyset[k] = tokens.copy()
            if r["sample"]:
                tokens.add("sample:" + r["sample"])
            if clean_voucher(r["voucher"]):
                tokens.add("voucher:" + r["voucher"].casefold())
            for t in tokens:
                links.join(k, t)
            sequences[k] = seq
    assert set(ledger) == set(sequences)
    prior = {links.find(k) for k, r in ledger.items() if r["previous"] == "1"}
    for k, r in ledger.items():
        g = links.find(k)
        r.update(
            group=digest(g)[:16] if keyset[k] else "",
            shared_source=int(g in prior),
            source=paper(k) or r["source"],
            raw_sha256=digest(sequences[k]),
        )
    save("report/sources.tsv", list(ledger.values()))
    write(
        Path("screen.fa"),
        ((k, s) for k, s in sequences.items() if not int(ledger[k]["previous"])),
    )
    return ledger


def project():
    ledger = prepare()
    q = fa("screen.fa")
    ref = fa("release/ref.fa")
    subprocess.run(
        [
            "makeblastdb",
            "-in",
            "release/ref.fa",
            "-dbtype",
            "nucl",
            "-out",
            "coordinate_db",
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
            "screen.fa",
            "-db",
            "coordinate_db",
            "-max_hsps",
            "1",
            "-max_target_seqs",
            "5",
            "-num_threads",
            "5",
            "-outfmt",
            "6 qseqid sseqid qstart qend sstart send gapopen length pident bitscore",
            "-out",
            "mapping.tsv",
        ],
        check=True,
    )
    hits = defaultdict(set)
    overlaps = Counter()
    with open("mapping.tsv") as f:
        for line in f:
            k, _, x, y, a, b, g, n, pi, _ = line.split()
            x, y, a, b, g, n = map(int, (x, y, a, b, g, n))
            overlaps[k] = max(overlaps[k], n)
            if g or n < 550 or float(pi) < 75:
                continue
            direction = 1 if b > a else -1
            left = x - 1 - (a - 1) * direction
            right = left + 640 * direction
            if min(left, right) >= 0 and max(left, right) < len(q[k]):
                hits[k].add((left, right, direction))
    prev = {r["sequence_sha256"] for r in read("report/curation.tsv")}
    signatures = defaultdict(set)
    for k, s in ref.items():
        signatures["release"].add(digest(mask(s)))
    for m in ["extended", "backed"]:
        signatures[m].update(digest(mask(s)) for s in fa(m + "/ref.fa").values())
    ref641 = {digest(s) for s in ref.values()}
    log = []
    keep = {}
    for k, v in q.items():
        r = ledger[k]
        x = hits[k]
        a = dict(
            query=k,
            truth=r["tax_id"],
            label=r["scientific_name"],
            study=r["group"],
            shared=int(r["shared_source"]),
            paper=paper(k),
            voucher=int(clean_voucher(r["voucher"]) or paper(k) == "Foster2017"),
            identifier=int(r["identifier_listed"]),
            country=r["country"],
            max_overlap=overlaps[k],
            status="insufficient_span",
            start="",
            end="",
            sha641="",
            sha451="",
            in_prior="",
            in_release="",
            release451="",
            backed451="",
            extended451="",
            coding_flag="",
        )
        if len(x) > 1:
            a["status"] = "coordinate_disagreement"
        if len(x) == 1:
            first, last, direction = x.pop()
            s = v[min(first, last) : max(first, last) + 1]
            if direction < 0:
                s = str(Seq(s).reverse_complement())
            assert len(s) == 641
            a.update(start=first + 1, end=last + 1, status="ambiguous")
            if not set(s) - set("ACGT"):
                keep[k] = s
                h = digest(s)
                z = digest(mask(s))
                a.update(
                    status="ok",
                    sha641=h,
                    sha451=z,
                    in_prior=int(h in prev),
                    in_release=int(h in ref641),
                    coding_flag=int(stop(s)),
                    **{m + "451": int(z in values) for m, values in signatures.items()},
                )
        log.append(a)
    assert not set(keep).intersection(
        r["accession"] for r in read("report/curation.tsv")
    )
    write(Path("queries.fa"), ((k, mask(s)) for k, s in keep.items()))
    save("report/panel.tsv", log)
    print("panel", Counter(r["status"] for r in log))
    print(
        "usable",
        Counter(
            (int(bool(r["study"])), r["shared"]) for r in log if r["status"] == "ok"
        ),
    )
    print(
        "publication checks",
        Counter((r["paper"], r["status"]) for r in log if r["paper"]),
    )


if __name__ == "__main__":
    project()

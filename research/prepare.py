"""Run from a fresh v0.2.2 export. All large and intermediate files stay here."""

import hashlib
import json
import re
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path as P

from Bio import SeqIO
from ete3 import Tree

from vectreeid.stages import LineageReader, fasta_text, taxid

p = P("reference_databases")
inputs = {
    p / "COX1.reference.msa": "6ab5465bd5aaa33498d941577b2db4b11b35881a",
    p / "COX1.reference.resolved.nwk": "a97fbeead972cd9e259cc5bbef6b545d220e5a79",
    p / "taxonomy.zip": "b7787d3ae7f29bc3bb013038dccba7db56d419c8",
    P(
        "assignment_results/All_ASVSeqs_FieldSamples.xlsx"
    ): "f9c13cf8e3001f0f6ea99f9aefb1172351a1b65f",
}
for path, blob in inputs.items():
    data = path.read_bytes()
    assert hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest() == blob
print("Inputs OK")
z = zipfile.ZipFile(list(inputs)[-1])
ss = ["".join(i.itertext()) for i in ET.fromstring(z.read("xl/sharedStrings.xml"))]
rows = [
    {
        re.sub("[0-9]+", "", c.get("r")): ss[int(c[0].text)]
        if c.get("t") == "s"
        else c[0].text
        for c in row
        if len(c)
    }
    for row in ET.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(".//{*}row")
]
d = {r["B"]: r for r in rows if r.get("A") == "COX1"}
assert len(d) == 228
P("field.json").write_text(json.dumps(d))
P("field.fa").write_text(fasta_text({k: r["D"] for k, r in d.items()}))
print(
    "field",
    len(set(r["D"] for r in d.values())),
    Counter((r.get("H"), r.get("I")) for r in d.values()),
    Counter(
        tuple(map(len, r["D"].split("N" * 10))) for r in d.values() if r["H"] == "1"
    ),
)
seq = {i.id: str(i.seq).upper() for i in SeqIO.parse(p / "COX1.reference.msa", "fasta")}
tree = Tree(str(p / "COX1.reference.resolved.nwk"), format=1)
assert Counter(tree.get_leaf_names()) == Counter(seq.keys()) and len(seq) == 2849
assert all(len(x) == 641 and not set(x) - set("ATCG") for x in seq.values())
with zipfile.ZipFile(p / "taxonomy.zip") as z:
    tax = LineageReader(z.open("taxonomy/ncbi_taxon_lineage.diptera.dict.pkl")).load()
ids = set(taxid(n) for n in seq)
print(
    "missing",
    ids - tax.keys(),
    "ranks",
    Counter(tax[i][-1][2] for i in ids if i in tax),
)
tx = {i: tax[i] for i in ids if i in tax}
P("tax.json").write_text(json.dumps(tx))


def info(n):
    lin = tx.get(taxid(n), [])
    ranks = {r: a for a, b, r, t in lin}
    names = {r: b for a, b, r, t in lin}
    return dict(
        id=taxid(n),
        species=ranks.get("species", ""),
        name=names.get("species", ""),
        family=names.get("family", ""),
        genus=names.get("genus", ""),
        named=bool(re.fullmatch(r"[A-Z][a-z]+ [a-z][a-z-]+", names.get("species", ""))),
    )


met = {k: info(k) for k in seq}
P("placement/labels.json").write_text(
    json.dumps(
        {
            k: {f: v[f] for f in ["name", "species", "genus", "family"]}
            for k, v in met.items()
        },
        sort_keys=True,
    )
)
P("seq.json").write_text(json.dumps(seq))
P("met.json").write_text(json.dumps(met))
for scope, keys in [
    ("all", list(seq)),
    ("Culicidae", [n for n in seq if met[n]["family"] == "Culicidae"]),
]:
    print(scope)
    a = Counter(taxid(k) for k in keys)
    print(
        len(keys),
        len(a),
        Counter(a.values()).most_common(8),
        [(tx[k][-1][1], v) for k, v in a.most_common(10)],
    )
    print(
        "not binomials",
        len(set(met[k]["id"] for k in keys if not met[k]["named"])),
        [met[k]["name"] for k in keys if not met[k]["named"]][:6],
    )
    for ends in [(641, 0), (227, 226), (227, 224), (150, 150), (250, 250)]:
        groups = defaultdict(Counter)
        for k in keys:
            groups[seq[k][: ends[0]] + (seq[k][-ends[1] :] if ends[1] else "")][
                taxid(k)
            ] += 1
        mixed = [v for v in groups.values() if len(v) > 1]
        print(
            ends,
            "unique, mixed, entries affected, taxa affected, minimum errors",
            len(groups),
            len(mixed),
            sum(sum(v.values()) for v in mixed),
            len(set().union(*mixed)),
            sum(sum(v.values()) - max(v.values()) for v in mixed),
        )
    print("named rows", sum(met[n]["named"] for n in keys))
print(
    "near-zero",
    Counter((n.is_leaf(), n.dist <= 1e-8) for n in tree.traverse() if not n.is_root()),
)
print("root", len(tree.children))

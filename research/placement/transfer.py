"""Frozen policy transfer to an older, taxon-disjoint set of ENA submissions."""

import argparse
import re
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

from engine import save, table
from external import h

D = Path("transfer")


def select(source):
    old = table("external/selected.tsv")
    previous = {r["tax_id"] for r in old}
    meta = {r["accession"]: r for r in table(source / "meta.tsv")}
    projects = {meta[r["accession"]]["study_accession"] for r in old} - {""}
    groups = defaultdict(list)
    for r in table(source / "sizes.tsv"):
        if (
            "mitochondri" in r["description"].lower()
            and "unverified" not in r["description"].lower()
            and re.fullmatch("[A-Z][a-z]+ [a-z][a-z-]+", r["scientific_name"])
            and "2017-01-01" <= r["first_public"] < "2025-01-01"
            and r["tax_id"] not in previous
            and meta[r["accession"]]["study_accession"] not in projects
        ):
            groups[r["tax_id"]].append(r)

    def order(r):
        return (not bool(meta[r["accession"]]["specimen_voucher"]), h(r["accession"]))

    picks = [min(groups[k], key=order) for k in sorted(groups)]
    D.mkdir(exist_ok=True)
    save(D / "selected.tsv", picks)
    save(D / "meta.tsv", [meta[r["accession"]] for r in picks])
    print("Selected", len(picks), "distinct held-out species IDs")


def validate():
    selected = table(D / "selected.tsv")
    old = table("external/selected.tsv")
    check = {r["tax_id"] for r in selected}
    assert len(check) == len(selected) and not check.intersection(
        r["tax_id"] for r in old
    )

    def projects(file):
        return {r["study_accession"] for r in table(file)} - {""}

    assert not projects(D / "meta.tsv").intersection(projects("external/meta.tsv"))
    out = []
    for p in [
        "models.json",
        "decision.json",
        "synthesis.json",
        "labels.json",
        "transfer/selected.tsv",
    ]:
        out.append(dict(asset=p, sha256=sha256(Path(p).read_bytes()).hexdigest()))
    save(D / "frozen.tsv", out)


def report():
    import synthesis
    from benchmark import NAMES, counts, map_rows
    from evaluate import baseline

    base = baseline(D)
    truth = {
        r["accession"]: r for r in table(D / "panel_audit.tsv") if r["status"] == "ok"
    }
    calls = {k: map_rows(D / k / "calls.tsv") for k in ["guard", "open", "synthesis"]}
    meta = {r["accession"]: r for r in table(D / "meta.tsv")}
    rows = []
    assert set(truth) == set(base) and all(set(truth) == set(v) for v in calls.values())
    for q, r in truth.items():
        row = dict(
            query=q,
            truth=r["tax_id"],
            truth_genus=r["scientific_name"].split()[0],
            known=int(r["present"]),
            exact451=int(r["exact451"]),
            exact641=int(r["exact641"]),
            project_recorded=int(bool(meta[q]["study_accession"])),
            voucher=int(bool(meta[q]["specimen_voucher"])),
        )
        row.update(base[q])
        for k in calls:
            z = calls[k][q]
            row[k] = z["nearest"] if z["decision"] == "species" else ""
            row[k + "_genus"] = z["genus"] if z["decision"] != "defer" else ""
        mix = calls["synthesis"][q]
        row.update({m: mix[m] for m in synthesis.VOTES})
        for m in [*base[q], *synthesis.VOTES]:
            if row[m] not in NAMES:
                row[m] = ""
        rows.append(row)
    save(D / "predictions.tsv", rows)
    scores = []
    ranks = []
    for name, d in [
        ("older", rows),
        ("older_new451", [r for r in rows if not r["exact451"]]),
        ("older_new641", [r for r in rows if not r["exact641"]]),
        ("older_voucher", [r for r in rows if r["voucher"]]),
    ]:
        for key in [
            "guard",
            "open",
            "synthesis",
            "tree",
            "blast",
            "agreement",
            *synthesis.VOTES,
        ]:
            scores.append(counts(name, key, d))
        for k in ["guard_genus", "open_genus", "synthesis_genus"]:
            n = sum(bool(r[k]) for r in d)
            c = sum(r[k] == r["truth_genus"] for r in d)
            ranks.append(
                dict(
                    panel=name,
                    method=k,
                    n=len(d),
                    correct=c,
                    wrong=n - c,
                    deferred=len(d) - n,
                )
            )
    save(D / "species.tsv", scores)
    save(D / "genus.tsv", ranks)
    print("Scored", len(rows), "distinct species IDs")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--select", type=Path, help="Original ENA snapshot with sizes.tsv and meta.tsv"
    )
    parser.add_argument("--report", action="store_true")
    args = parser.parse_args()
    if args.select:
        select(args.select)
    if args.report:
        report()
    else:
        validate()

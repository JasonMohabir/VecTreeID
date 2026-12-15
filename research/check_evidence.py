"""Verify release files, fitted assets, exported calls and displayed counts offline."""

import csv
import json
import sys
from collections import Counter
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parent
E = ROOT / "evidence"
P = E / "placement"


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def verify(path, digest):
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"File digest mismatch for {path}")


def check_panels():
    main = read(P / "report/predictions.tsv")
    older = read(P / "transfer/predictions.tsv")
    recent = [r for r in main if r["arm"] == "ENA"]
    assert (len(main), len(recent), len(older)) == (2937, 460, 118)
    assert not {r["truth"] for r in older}.intersection(r["truth"] for r in recent)
    assert len(set(r["truth"] for r in older)) == len(older)
    panels = {
        "ENA": recent,
        "older": older,
        "record": [r for r in main if r["arm"] in ("record", "absent")],
        "novel": [r for r in main if r["arm"] in ("novel", "absent")],
        "genus_removed": [r for r in main if r["arm"] == "genus"],
    }
    for name, folder in [("ENA", "external"), ("older", "transfer")]:
        labels = {
            x["accession"]: x
            for x in read(P / folder / "panel_audit.tsv")
            if x["status"] == "ok"
        }
        meta = {
            x["accession"]: x for x in read(ROOT / "placement" / folder / "meta.tsv")
        }
        assert set(labels) == {r["query"] for r in panels[name]}
        for r in panels[name]:
            row = labels[r["query"]]
            assert row["tax_id"] == r["truth"] and row["present"] == r["known"]
        prefix = "" if name == "ENA" else "older_"
        panels[prefix + "voucher"] = [
            r for r in panels[name] if meta[r["query"]]["specimen_voucher"]
        ]
        for length in (451, 641):
            panels[prefix + "new" + str(length)] = [
                r
                for r in panels[name]
                if labels[r["query"]]["exact" + str(length)] == "0"
            ]
    bad = {v for r in read(P / "rotation_audit.tsv") for v in [r["first"], r["second"]]}
    panels["no_conflicts"] = [r for r in recent if r["query"] not in bad]
    checks = 0
    for folder in ("report", "transfer"):
        for rank in ("species", "genus"):
            for row in read(P / folder / (rank + ".tsv")):
                m = row["method"]
                data = panels[row["panel"]]
                truth = "truth" if rank == "species" else "truth_genus"
                known = [r for r in data if rank == "genus" or int(r["known"])]
                c = sum(r[m] == r[truth] for r in known)
                w = sum(bool(r[m]) for r in known) - c
                assert (c, w) == (int(row["correct"]), int(row["wrong"])), (folder, row)
                if rank == "species":
                    f = sum(bool(r[m]) and not int(r["known"]) for r in data)
                    assert f == int(row["overcalls"]) and len(known) == int(
                        row["n_present"]
                    )
                    assert len(data) - len(known) == int(row["n_missing"])
                    assert len(known) - c - w == int(row["withheld_present"])
                else:
                    assert len(data) == int(row["n"]) and len(data) - c - w == int(
                        row["deferred"]
                    )
                checks += 1
    print(f"Checked {checks} species and genus comparisons")
    return recent


def main():
    if sys.flags.optimize:
        raise RuntimeError("Checks require assertions")
    catalog = E / "catalog"
    index = json.loads((catalog / "manifest.json").read_text())
    verify(ROOT / "catalog.py", index["script_sha256"])
    for row in index["outputs"]:
        verify(catalog / row["file"], row["sha256"])
    for row in index["inputs"]:
        verify(ROOT.parent / "reference_databases" / row["file"], row["sha256"])
    archive = json.loads((E / "paired/summary.json").read_text())
    verify(ROOT.parent / archive["source"], archive["sha256"])
    for row in read(P / "transfer/frozen.tsv"):
        verify(ROOT / "placement" / row["asset"], row["sha256"])
    run = P / "final_synthesis"
    manifest = json.loads((run / "run.json").read_text())
    for path, digest in manifest["assets"].items():
        verify(ROOT / "placement" / path, digest)
    verify(run / "calls.tsv", manifest["calls_sha256"])
    recent = check_panels()
    calls = {r["query"]: r for r in read(run / "calls.tsv")}
    assert len(calls) == len(recent)
    assert Counter(r["decision"] for r in calls.values()) == manifest["counts"]
    for r in recent:
        call = calls[r["query"]]
        assert call["reported_species_id"] == r["synthesis"]
        assert bool(call["reported"]) == (call["decision"] != "defer")
    text = (P / "explorer.html").read_text(encoding="utf-8")
    payload = json.loads(
        text.split('type="application/json">', 1)[1].split("</script>", 1)[0]
    )
    assert {r["query"] for r in payload["rows"]} == set(calls)
    for r in payload["rows"]:
        assert r["group"] is not None and calls[r["query"]]["reported"] == r["reported"]
    for r in read(P / "report/invariance.tsv"):
        assert not any(
            int(r[k])
            for k in (
                "label_change",
                "reason_change",
                "projection_change",
                "above_tolerance",
            )
        )
    print("Verified pinned inputs, models, catalog, decisions, invariance and viewer")


if __name__ == "__main__":
    main()

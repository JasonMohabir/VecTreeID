"""Require traceability, panel separation, complete method output and reproducible scores."""

from collections import defaultdict
from pathlib import Path

from acquire import digest, read, save
from apply import checksums
from design import mask
from engine import fa, load
from ete3 import Tree
from scores import ARMS, RANKS, frontier
from summarize import independent


def verify():
    if not __debug__:
        raise RuntimeError("Use Python without -O")
    data = read("report/curation.tsv")
    sources = {r["accession"]: r for r in read("report/sources.tsv")}
    panel = {r["query"]: r for r in read("report/panel.tsv") if r["status"] == "ok"}
    query = fa("queries.fa")
    assert len(query) == len(panel) == 1608 and set(query) == set(panel)
    assert all(digest(s) == panel[k]["sha451"] for k, s in query.items())
    assert not set(query) & {r["accession"] for r in data}
    prior = {sources[r["accession"]]["group"] for r in data}
    primary = {k for k, r in panel.items() if independent(r)}
    assert len(primary) == 817 and not {panel[k]["study"] for k in primary} & prior
    assert all(sources[k]["tax_id"] == panel[k]["truth"] for k in query)
    assert len({panel[k]["study"] for k in primary}) == 97
    accepted = {r["header"]: r for r in data if r["status"] == "accepted"}
    assert len(accepted) == 491
    for r in accepted.values():
        assert r["version"] == sources[r["accession"]]["version"]
        assert r["species"] == sources[r["accession"]]["tax_id"]
    cal = read("report/calibration.tsv")
    for r in cal:
        r["known"] = bool(int(r["known"]))
    assert len(cal) == 1235 and len({(r["arm"], r["query"]) for r in cal}) == len(cal)
    th = load("report/frozen.json")
    for m in RANKS:
        chosen = max(
            (p for p in frontier(cal, m) if 100 * p["correct"] >= 99 * p["calls"]),
            key=lambda p: p["calls"],
            default=None,
        )
        assert th[m] == chosen, (m, chosen)
    original = fa("release/ref.fa")
    rows = []
    for arm in ARMS:
        ref = fa(arm + "/ref.fa")
        paths = Path(arm + "/taxa.tsv").read_text().splitlines()
        taxa = {s.split("\t")[0]: s.split(";")[-1] for s in paths}
        tips = Tree(arm + "/tree.nwk", format=1).get_leaf_names()
        assert set(ref) == set(tips) == set(taxa)
        assert len(tips) == len(taxa) == len(ref) == len(paths)
        if arm != "traceable":
            assert all(ref[k] == s for k, s in original.items())
        else:
            assert set(ref) == set(accepted)
        for k, s in ref.items():
            assert len(s) == 641 and set(s) <= set("ACGT")
            if k in original:
                continue
            a = accepted[k]
            assert (
                digest(s) == a["sequence_sha256"]
                and digest(mask(s)) == a["observed_sha256"]
            )
            assert a["species"] == taxa[k]
            if arm == "backed":
                assert a["backed"] == "1"
        calls = read(arm + "/predictions.tsv")
        assert len(calls) == len(query) and {r["query"] for r in calls} == set(query)
        for m in RANKS + ["information_cal", "separation_cal"]:
            pattern = defaultdict(set)
            for r in calls:
                pattern[query[r["query"]]].add(r[m])
            assert all(len(v) == 1 for v in pattern.values()), (arm, m)
            test = [r for r in calls if r["query"] in primary]
            expected = next(
                r
                for r in read("report/scores.tsv")
                if r["panel"] == "independent" and r["arm"] == arm and r["method"] == m
            )
            assert sum(bool(r[m]) for r in test) == int(expected["calls"])
            assert sum(r[m] == panel[r["query"]]["truth"] for r in test) == int(
                expected["correct"]
            )
        rows.append(
            dict(
                arm=arm,
                tips=len(tips),
                queries=len(calls),
                unique_observations=len(pattern),
                methods_matched=6,
            )
        )
    save("report/library.tsv", checksums(Path(".")))
    save("report/verified.tsv", rows)
    print(
        "Verified references, taxonomy, tree, signatures, source groups, thresholds and fixed scores."
    )


if __name__ == "__main__":
    verify()

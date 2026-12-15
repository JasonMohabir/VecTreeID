"""A second accession test drawn from the remaining screened sequences.

Freeze both the base classifier policies and two exploratory fallback rules.
All accessions in the first screen are treated as prior sources for this test.
"""

import argparse
import os
from pathlib import Path

from accuracy import assess
from acquire import fetch, read, save
from diagnostics import blind_rescue
from panel import project
from summarize import combine, independent


def prepare():
    here = Path.cwd().resolve()
    out = here / "confirmation"
    out.mkdir()
    prior = read("selected.tsv")
    new = read("reserve_hits.tsv")
    assert not {r["accession"] for r in prior} & {r["accession"] for r in new}
    for r in prior:
        r["previous"] = 1
    os.chdir(out)
    Path("ena").symlink_to(here / "ena")
    save("selected.tsv", prior + new)
    Path("report").mkdir()
    for f in ["curation.tsv", "labels.tsv", "frozen.json"]:
        (Path("report") / f).symlink_to(here / "report" / f)
    for arm in ["release", "extended", "backed"]:
        Path(arm).mkdir()
        for f in ["ref.fa", "taxa.tsv", "tree.nwk"]:
            (Path(arm) / f).symlink_to(here / arm / f)
    fetch()
    project()


def evaluate():
    prior = {r["sha451"] for r in read("report/panel.tsv") if r["status"] == "ok"}
    prior.update(r["observed_sha256"] for r in read("report/curation.tsv"))
    os.chdir("confirmation")
    ledger = {r["query"]: r for r in read("report/panel.tsv") if r["status"] == "ok"}
    base = combine("release", ledger)
    ext = combine("extended", ledger)
    results = []
    cases = []
    for r, b in zip(ext, base, strict=True):
        assert r["query"] == b["query"]
        r["rescue"] = blind_rescue(r, b)
        r["fallback"] = r["gappa"] or b["gappa"]
        cases.append(
            dict(
                query=r["query"],
                submitted=r["label"],
                truth=r["truth"],
                study=r["study"],
                shared=r["shared"],
                new_pattern=int(r["sha451"] not in prior and r["extended451"] == "0"),
                release_gappa=b["gappa"],
                release_information=b["information"],
                **{
                    k: r[k]
                    for k in [
                        "gappa",
                        "information",
                        "agreement",
                        "separation_cal",
                        "rescue",
                        "fallback",
                    ]
                },
            )
        )
    for arm, tab in [("release", base), ("extended", ext)]:
        d = [r for r in tab if independent(r)]
        for tag, rows in [
            ("all", tab),
            ("source_disjoint", d),
            (
                "strict_unseen",
                [r for r in d if r["sha451"] not in prior and r["extended451"] == "0"],
            ),
            ("same_source", [r for r in tab if int(r["shared"])]),
            (
                "unknown_source",
                [r for r in tab if not r["study"] and not int(r["shared"])],
            ),
        ]:
            if not rows:
                continue
            for m in [
                "gappa",
                "information",
                "agreement",
                "separation_cal",
                "information_cal",
            ] + (["rescue", "fallback"] if arm == "extended" else []):
                results.append(dict(panel=tag, arm=arm, method=m, **assess(rows, m)))
    save("report/cases.tsv", cases)
    save("report/scores.tsv", results)
    for r in results:
        if r["panel"] in ("all", "source_disjoint") and r["arm"] == "extended":
            print(
                r["panel"],
                r["method"],
                r["n"],
                r["calls"],
                r["correct"],
                r["precision"],
                r["coverage"],
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["prepare", "evaluate"])
    if p.parse_args().mode == "prepare":
        prepare()
    else:
        evaluate()

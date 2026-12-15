"""Retrospective provenance checks. Neither filter changes the primary predictions."""

import os
import re
from collections import defaultdict
from itertools import combinations
from pathlib import Path

from accuracy import assess
from acquire import batches, read, save
from diagnostics import published_flag
from summarize import combine, independent


def author_pairs(b, surnames_only=False):
    # Compare normalized names only in memory. Retain no personal details in outputs.
    credit = " ".join(line[5:] for line in b.splitlines() if line.startswith("RA   "))
    people = set()
    for name in re.split("[,;]", credit):
        match = re.fullmatch(r"([\w' -]+) ([A-Z])\.(?:[A-Z]\.)*", name.strip())
        if match:
            surname = re.sub(r"[^a-z]", "", match[1].lower())
            if len(surname) > 1:
                people.add((surname, "" if surnames_only else match[2]))
    return set(combinations(sorted(people), 2))


def extract_pairs():
    index = {}
    for keys, path in batches():
        for b in path.read_text().split("\n//"):
            if b.strip():
                k = re.search(r"^ID\s+(\S+);", b, re.M)[1]
                index[k] = (author_pairs(b), author_pairs(b, True))
    return index


def build():
    wd = Path.cwd()
    os.chdir("confirmation")
    try:
        pairs = extract_pairs()
    finally:
        os.chdir(wd)
    sources = {r["accession"]: r for r in read("confirmation/report/sources.tsv")}
    assert set(sources) == set(pairs)
    prior = {r["accession"] for r in read("selected.tsv") if r["previous"] == "1"}
    initial = {r["accession"] for r in read("selected.tsv")}
    screening = []
    for known, arm in [(prior, "first"), (initial, "second")]:
        used = set().union(*(pairs[k][0] for k in known))
        loose = set().union(*(pairs[k][1] for k in known))
        for k in sorted((initial if arm == "first" else set(pairs)) - known):
            z, surnames = pairs[k]
            screening.append(
                dict(
                    query=k,
                    panel=arm,
                    has_pair=int(bool(z)),
                    overlap=int(bool(z & used)),
                    surname_overlap=int(bool(surnames & loose)),
                    source=sources[k]["group"],
                )
            )
    save("report/author_overlap.tsv", screening)
    return {r["query"]: r for r in screening}


def main():
    screen = build()
    flags = defaultdict(set)
    origins = defaultdict(list)
    data = {}
    early = [r for r in read("report/panel.tsv") if r["status"] == "ok"]
    for r in early:
        if published_flag(r["query"]):
            flags[r["sha451"]].add(r["truth"])
            origins[r["sha451"]].append(r)
    save(
        "report/published_patterns.tsv",
        [
            dict(sha451=p, submitted_ids="|".join(sorted(ids)))
            for p, ids in sorted(flags.items())
        ],
    )
    for tag, directory in [("first", ""), ("second", "confirmation/")]:
        ledger = {
            r["query"]: r
            for r in read(directory + "report/panel.tsv")
            if r["status"] == "ok"
        }
        base = combine(directory + "release", ledger)
        extended = combine(directory + "extended", ledger)
        keep = []
        for r, b in zip(extended, base, strict=True):
            if not independent(r):
                continue
            assert r["query"] == b["query"]
            r["original"] = b["gappa"]
            r["fallback"] = r["gappa"] or r["original"]
            # A literature flag can only trigger deferral. It never supplies a call.
            r["review_all"] = r["fallback"] if r["sha451"] not in flags else ""
            r["review_conflict"] = (
                r["fallback"]
                if r["sha451"] not in flags or r["fallback"] in flags[r["sha451"]]
                else ""
            )
            # The query and every accession in its source component must be absent.
            for field, exclude in [
                ("omit_accession", "query"),
                ("omit_source", "study"),
            ]:
                labels = {
                    x["truth"]
                    for x in origins.get(r["sha451"], [])
                    if x[exclude] != r[exclude]
                }
                r[field] = (
                    r["fallback"] if not labels or r["fallback"] in labels else ""
                )
            r["panel"] = tag
            keep.append(r)
        data[tag] = keep
    data["pooled"] = data["first"] + data["second"]
    result = []
    for tag, rows in data.items():
        tests = {
            "all": rows,
            "non_origin": [r for r in rows if not published_flag(r["query"])],
            "author_pair_clear": [
                r
                for r in rows
                if screen[r["query"]]["has_pair"] and not screen[r["query"]]["overlap"]
            ],
            "surname_pair_clear": [
                r
                for r in rows
                if screen[r["query"]]["has_pair"]
                and not screen[r["query"]]["surname_overlap"]
            ],
            "author_pair_overlap": [r for r in rows if screen[r["query"]]["overlap"]],
            "unknown_authors": [r for r in rows if not screen[r["query"]]["has_pair"]],
        }
        for cohort, d in tests.items():
            if not d:
                continue
            for m in (
                "original",
                "gappa",
                "information",
                "separation_cal",
                "fallback",
                "review_all",
                "review_conflict",
                "omit_accession",
                "omit_source",
            ):
                result.append(dict(panel=tag, cohort=cohort, method=m, **assess(d, m)))
    save("report/provenance.tsv", result)
    save(
        "report/review_decisions.tsv",
        [
            {
                k: r[k]
                for k in [
                    "query",
                    "panel",
                    "truth",
                    "sha451",
                    "original",
                    "gappa",
                    "information",
                    "fallback",
                    "review_all",
                    "review_conflict",
                    "omit_accession",
                    "omit_source",
                ]
            }
            for r in data["pooled"]
        ],
    )
    for r in result:
        if r["cohort"] in ("all", "author_pair_clear", "author_pair_overlap") and r[
            "method"
        ] in ("original", "gappa", "review_all", "review_conflict"):
            print(
                *(
                    r[k]
                    for k in [
                        "panel",
                        "cohort",
                        "method",
                        "n",
                        "calls",
                        "correct",
                        "wrong",
                        "precision",
                        "coverage",
                    ]
                )
            )


if __name__ == "__main__":
    main()

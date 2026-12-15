"""Exploratory stability of the literature-based review list across exclusion units."""

from collections import defaultdict

from accuracy import assess
from acquire import read, save
from diagnostics import malaysia_batches, published_flag
from engine import fa


def related(key):
    # Conservative study-family sensitivity. The four series have overlapping
    # authors, locations, and masked patterns. Specimen overlap is unknown.
    return (
        malaysia_batches(key)
        or "KP896550" <= key <= "KP896575"
        or "KR061437" <= key <= "KR061456"
    )


def main():
    sequences = fa("queries.fa") | fa("confirmation/queries.fa")
    groups = {
        r["query"]: r["study"]
        for path in ["report/", "confirmation/report/"]
        for r in read(path + "panel.tsv")
        if r["status"] == "ok"
    }
    rows = read("report/review_decisions.tsv")
    flags = [r for r in rows if r["panel"] == "first" and published_flag(r["query"])]
    assert len(flags) == 27
    result = []
    for r in rows:
        k = r["query"]
        r["known"] = True  # A missing ID cannot equal a proposed label.
        r["study"] = groups[k]
        r["series"] = "MY_overlap" if related(k) else r["study"]
    for level in ["study", "series"]:
        for r in rows:
            k = r["query"]
            distances = defaultdict(set)
            for flag in flags:
                if r[level] == flag[level]:
                    continue
                d = sum(
                    x != y
                    for x, y in zip(sequences[k], sequences[flag["query"]], strict=True)
                )
                distances[d].add(flag["truth"])
            ids = set()
            for radius in range(4):
                ids.update(distances[radius])
                call = r["fallback"]
                r[f"radius_{radius}"] = call if not ids or call in ids else ""
            if level == "study":
                assert r["radius_0"] == r["omit_source"]
        for panel in ["first", "second", "pooled"]:
            tab = [r for r in rows if panel == "pooled" or r["panel"] == panel]
            for m in ["original", "fallback"] + [f"radius_{i}" for i in range(4)]:
                values = assess(tab, m)
                result.append(
                    dict(
                        exclude=level,
                        panel=panel,
                        method=m,
                        **{
                            k: values[k]
                            for k in [
                                "n",
                                "calls",
                                "correct",
                                "wrong",
                                "precision",
                                "coverage",
                                "balanced_precision",
                                "balanced_coverage",
                            ]
                        },
                    )
                )
    save("report/stress.tsv", result)


if __name__ == "__main__":
    main()

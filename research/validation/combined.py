"""Pool the fixed methods across the two accession studies and audit the second screen."""

from pathlib import Path

from accuracy import assess, paired
from acquire import read, save
from diagnostics import blind_rescue
from summarize import combine, independent


def main():
    raw = {r["accession"]: r for r in read("confirmation/report/sources.tsv")}
    reserve = {r["accession"]: r for r in read("reserve_hits.tsv")}
    curation = {r["observed_sha256"] for r in read("report/curation.tsv")}
    first = {r["query"]: r for r in read("report/panel.tsv") if r["status"] == "ok"}
    second = {
        r["query"]: r
        for r in read("confirmation/report/panel.tsv")
        if r["status"] == "ok"
    }
    assert set(reserve) == set(second) and not set(first) & set(second)
    assert all(independent(r) for r in second.values())
    assert not (
        {raw[k]["group"] for k in second}
        & {r["group"] for k, r in raw.items() if k not in second}
    )
    screen = Path("reserve_matches.tsv")
    if screen.is_file():
        potential = {r["accession"]: r for r in read(screen) if r["candidate"] == "1"}
        assert set(potential) == set(reserve)
        for k, r in potential.items():
            assert (
                raw[k]["version"] == r["version"]
                and raw[k]["raw_sha256"] == r["sha256"]
            )
    results = []
    differences = []
    sources = []
    prior = curation | {r["sha451"] for r in first.values()}
    observations = {}
    for arm in ("release", "extended"):
        early = [r for r in combine(arm, first) if independent(r)]
        late = combine("confirmation/" + arm, second)
        observations[arm] = {
            "first": early,
            "second": late,
            "pooled": early + late,
            "strict_unseen": [
                r
                for r in early
                if r["extended451"] == "0" and r["sha451"] not in curation
            ]
            + [r for r in late if r["extended451"] == "0" and r["sha451"] not in prior],
        }
    for tag, data in observations["extended"].items():
        base = observations["release"][tag]
        for r, b in zip(data, base, strict=True):
            assert r["query"] == b["query"]
            r["rescue"] = blind_rescue(r, b)
            r["fallback"] = r["gappa"] or b["gappa"]
        for arm in ("release", "extended"):
            d = observations[arm][tag]
            for m in [
                "gappa",
                "information",
                "agreement",
                "separation_cal",
                "information_cal",
            ] + (["rescue", "fallback"] if arm == "extended" else []):
                a = assess(d, m)
                results.append(
                    dict(
                        panel=tag,
                        arm=arm,
                        method=m,
                        patterns=len({r["sha451"] for r in d}),
                        **a,
                    )
                )
                if tag == "second":
                    for g in sorted({r["study"] for r in d}):
                        z = [r for r in d if r["study"] == g]
                        sources.append(
                            dict(
                                arm=arm,
                                method=m,
                                source_group=g,
                                first=z[0]["query"],
                                **assess(z, m),
                            )
                        )
        for m in ("gappa", "information", "fallback", "rescue"):
            original = m if m in ("gappa", "information") else "gappa"
            for cluster in ("truth", "study"):
                paired_rows = [
                    dict(truth=r["truth"], before=b[original], after=r[m], known=True)
                    for r, b in zip(data, base, strict=True)
                ]
                if cluster == "study":
                    # Preserve agreement/deferral indicators when resampling whole studies.
                    for row, r in zip(paired_rows, data, strict=True):
                        for col in ("before", "after"):
                            if row[col]:
                                row[col] = (
                                    r["study"] if row[col] == r["truth"] else "wrong"
                                )
                        row["truth"] = r["study"]
                a = paired(paired_rows, "before", "after")
                a["clusters"] = a.pop("species")
                differences.append(
                    dict(panel=tag, cluster=cluster, baseline=original, trial=m, **a)
                )
    save("report/combined.tsv", results)
    save("report/combined_pairs.tsv", differences)
    save("confirmation/report/groups.tsv", sources)
    for r in results:
        if r["panel"] != "first" and r["method"] in (
            "gappa",
            "information",
            "fallback",
            "separation_cal",
        ):
            print(
                *(
                    r[k]
                    for k in [
                        "panel",
                        "arm",
                        "method",
                        "n",
                        "calls",
                        "correct",
                        "wrong",
                        "precision",
                        "coverage",
                        "studies",
                        "species",
                        "patterns",
                        "missing_n",
                        "missing_calls",
                    ]
                )
            )


if __name__ == "__main__":
    main()

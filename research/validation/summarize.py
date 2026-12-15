"""Evaluate prespecified decision rules and exploratory precision-coverage bounds."""

from collections import Counter
from pathlib import Path

from accuracy import assess, paired
from acquire import digest, read, save
from engine import load
from scores import ARMS, RANKS, frontier


def independent(r):
    return bool(r["study"]) and r["shared"] == "0"


def groups(d):
    test = [r for r in d if independent(r)]
    unique = {}
    for r in sorted(test, key=lambda x: digest(x["query"])):
        unique.setdefault((r["truth"], r["sha451"]), r)
    return {
        "independent": test,
        "voucher": [r for r in test if int(r["voucher"])],
        "identifier": [r for r in test if int(r["voucher"]) and int(r["identifier"])],
        "distinct451": list(unique.values()),
        "unmatched641": [
            r for r in test if not int(r["in_prior"]) and not int(r["in_release"])
        ],
        "unmatched451": [
            r for r in test if not int(r["extended451"]) and not int(r["in_prior"])
        ],
        "brazil": [r for r in test if r["paper"] == "Brasil2026"],
        "sweden": [r for r in test if r["paper"] == "Sweden2017"],
        "foster_shared": [r for r in d if r["paper"] == "Foster2017"],
        "all_new_accessions": d,
        "same_source": [r for r in d if r["shared"] == "1"],
    }


def combine(arm, ledger):
    obs = []
    for r in read(Path(arm) / "predictions.tsv"):
        t = ledger[r["query"]]
        assert t["truth"] == r["truth"]
        obs.append({**t, **r, "known": bool(int(r["known"]))})
    if len(ledger) != len(obs) or len(set(r["query"] for r in obs)) != len(obs):
        raise ValueError(arm)
    return sorted(obs, key=lambda r: r["query"])


def bounds(tag, arm, d, floor):
    for method in RANKS:
        points = list(frontier(d, method))
        for constraint in ["at_99", "at_98", "at_95", "keep_coverage"]:
            if constraint == "keep_coverage":
                feasible = [p for p in points if p["calls"] >= floor]
                pick = max(
                    feasible, key=lambda p: (p["precision"], p["calls"]), default={}
                )
            else:
                target = int(constraint[-2:]) / 100
                feasible = [p for p in points if p["precision"] >= target]
                pick = max(feasible, key=lambda p: p["calls"], default={})
            blank = dict(
                cutoff="",
                calls="",
                correct="",
                missing_calls="",
                precision="",
                coverage="",
            )
            yield dict(
                panel=tag,
                arm=arm,
                method=method,
                n=len(d),
                floor_calls=floor,
                condition=constraint,
                **(blank | pick),
            )


def main():
    ledger = {r["query"]: r for r in read("report/panel.tsv") if r["status"] == "ok"}
    assert not set(ledger) & set(x["accession"] for x in read("report/curation.tsv"))
    rows = {arm: combine(arm, ledger) for arm in ARMS}
    result = []
    cases = []
    differences = []
    extrema = []
    curves = []
    summaries = []
    mixture = []
    frozen = load("report/frozen.json")
    methods = RANKS + [m + "_cal" for m in RANKS if frozen[m]]
    levels = {arm: groups(d) for arm, d in rows.items()}
    for tag, base in levels["release"].items():
        if not base:
            continue
        floor = max(sum(bool(r[m]) for r in base) for m in ["gappa", "information"])
        summaries.append(
            dict(
                panel=tag,
                n=len(base),
                taxa=len(set(r["truth"] for r in base)),
                sources=len(set(r["study"] for r in base if r["study"])),
                observations=len(set(r["sha451"] for r in base)),
                countries=len(set(r["country"] for r in base if r["country"])),
                vouchers=sum(int(r["voucher"]) for r in base),
                flagged=sum(int(r["coding_flag"]) for r in base),
                largest_taxon=Counter(r["truth"] for r in base).most_common(1)[0][1],
            )
        )
        for arm in ARMS:
            data = levels[arm][tag]
            assert [r["query"] for r in data] == [r["query"] for r in base]
            for m in methods:
                a = assess(data, m)
                result.append(dict(panel=tag, arm=arm, method=m, **a))
                if tag == "independent" and a["known_n"] and a["missing_n"]:
                    for pi in [0.01, 0.1, 0.25, 0.39, 0.5, 0.75]:
                        cov = (1 - pi) * a["known_coverage"] + pi * a["missing_fpr"]
                        pr = (1 - pi) * a["known_yield"] / cov if cov else ""
                        mixture.append(
                            dict(
                                arm=arm,
                                method=m,
                                absent_share=pi,
                                precision=pr,
                                coverage=cov,
                            )
                        )
            if tag in ["independent", "unmatched451", "voucher", "distinct451"]:
                extrema.extend(bounds(tag, arm, data, floor))
                if tag == "independent":
                    for m in RANKS:
                        curves.extend(
                            dict(arm=arm, method=m, **p) for p in frontier(data, m)
                        )
                for m in ["gappa", "information", "agreement", "separation"]:
                    for original in ["release", "refit"]:
                        if arm == original or (
                            original == "refit" and arm == "release"
                        ):
                            continue
                        # Use common truth. An absent taxon cannot be returned by that arm.
                        paired_rows = [
                            dict(truth=r["truth"], known=True, before=s[m], after=r[m])
                            for r, s in zip(data, levels[original][tag], strict=True)
                        ]
                        differences.append(
                            dict(
                                panel=tag,
                                original=original,
                                arm=arm,
                                method=m,
                                **paired(paired_rows, "before", "after"),
                            )
                        )
                differences.append(
                    dict(
                        panel=tag,
                        original=arm,
                        arm=arm,
                        method="information_minus_gappa",
                        **paired(data, "gappa", "information"),
                    )
                )
        if tag == "independent":
            for j, r in enumerate(base):
                entry = {
                    k: r[k]
                    for k in [
                        "query",
                        "truth",
                        "label",
                        "study",
                        "country",
                        "voucher",
                        "identifier",
                        "sha451",
                        "in_release",
                        "in_prior",
                        "extended451",
                    ]
                }
                for arm in ARMS:
                    v = levels[arm][tag][j]
                    for k in ["known", *methods]:
                        entry[arm + "_" + k] = int(v[k]) if k == "known" else v[k]
                cases.append(entry)
    for name, tab in [
        ("scores", result),
        ("cases", cases),
        ("paired", differences),
        ("panels", summaries),
        ("limits", extrema),
        ("curves", curves),
        ("mixture", mixture),
    ]:
        if tab:
            save("report/" + name + ".tsv", tab)
    print(len(cases), "primary cases")
    for r in result:
        if r["panel"] == "independent":
            print(
                r["arm"],
                r["method"],
                r["correct"],
                r["wrong"],
                r["missing_calls"],
                *[
                    round(r[x], 4) if r[x] != "" else "-"
                    for x in [
                        "precision",
                        "coverage",
                        "balanced_precision",
                        "balanced_coverage",
                    ]
                ],
            )


if __name__ == "__main__":
    main()

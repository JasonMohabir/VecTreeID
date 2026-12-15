"""After-the-fact sensitivity and optimal agreement bounds. No model training."""

from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from accuracy import assess
from acquire import digest, read, save
from engine import fa
from summarize import combine, groups


# Bega thesis (2023) pp. 106-107, section 4.4. Ranges include both endpoints.
# Flags concern unexpected clustering. They cannot replace specimen labels.
def published_flag(key):
    return (
        key
        in {
            "HQ398902",
            "KY982363",
            "KY982365",
            "KY982361",
            "MF148257",
            "MF148262",
            "MF148266",
            "MF148269",
            "MF148272",
            "MF148273",
            "MF148302",
            "MT434294",
        }
        or "KY982343" <= key <= "KY982352"
        or "MF148294" <= key <= "MF148300"
    )


def malaysia_batches(key):
    return "KY982334" <= key <= "KY982366" or "MF148249" <= key <= "MF148303"


def attainable(records, restricted=False):
    """Best correct count at each k for a deterministic function of 451 bases."""
    patterns = defaultdict(Counter)
    for r in records:
        patterns[r["sha451"]][r["truth"], r["known"]] += 1
    best = [0] + [-1] * len(records)
    for counts in patterns.values():
        size = sum(counts.values())
        hits = max(
            (v for (_, known), v in counts.items() if known or not restricted),
            default=0,
        )
        for k in range(len(records), size - 1, -1):
            if best[k - size] >= 0:
                best[k] = max(best[k], best[k - size] + hits)
    return best, patterns


def ceilings(tag, data, floor):
    for restricted in (False, True):
        best, patterns = attainable(data, restricted)
        possible = [k for k in range(1, len(best)) if best[k] >= 0]
        at99 = max((k for k in possible if 100 * best[k] >= 99 * k), default=0)
        keep = max((k for k in possible if k >= floor), key=lambda k: (best[k] / k, k))
        yield dict(
            panel=tag,
            allowed="extended" if restricted else "all_submitted",
            n=len(data),
            patterns=len(patterns),
            ambiguous=sum(len(c) > 1 for c in patterns.values()),
            affected=sum(sum(c.values()) for c in patterns.values() if len(c) > 1),
            forced_hits=best[-1],
            forced_precision=best[-1] / len(data),
            floor_calls=floor,
            keep_calls=keep,
            keep_precision=best[keep] / keep,
            max_calls_at_99=at99,
            max_coverage_at_99=at99 / len(data),
        )


def blind_rescue(r, b):
    if r["gappa"]:
        return r["gappa"]
    if (
        b["gappa"] == r["nearest"]
        and int(r["d1"]) <= 13
        and float(r["separation_score"]) >= 2
    ):
        return b["gappa"]
    return ""


def hidden_check(rows):
    """Assess an unused 190-column segment separately, with no feedback to calls."""
    seq = fa("screen.fa")
    library = fa("extended/ref.fa")
    taxa = {
        line.split("\t")[0]: line.split(";")[-1]
        for line in Path("extended/taxa.tsv").read_text().splitlines()
    }
    ids = np.array([taxa[k] for k in library])
    mat = np.frombuffer(
        "".join(s[227:417] for s in library.values()).encode(), np.uint8
    ).reshape(len(ids), 190)
    from Bio.Seq import Seq

    for r in rows:
        key = r["query"]
        if not any(
            [
                published_flag(key),
                malaysia_batches(key),
                any(r[m] and r[m] != r["truth"] for m in ("gappa", "information")),
            ]
        ):
            continue
        a, b = int(r["start"]), int(r["end"])
        s = seq[key][min(a, b) - 1 : max(a, b)]
        if b < a:
            s = str(Seq(s).reverse_complement())
        assert digest(s) == r["sha641"]
        d = (mat != np.frombuffer(s[227:417].encode(), np.uint8)).sum(axis=1)
        nearest = sorted(set(ids[d == d.min()]))
        yield dict(
            query=key,
            submitted=r["label"],
            truth=r["truth"],
            study=r["study"],
            bega_2023=int(published_flag(key)),
            gappa=r["gappa"],
            information=r["information"],
            sha451=r["sha451"],
            d1=r["d1"],
            d2=r["d2"],
            middle_best=int(d.min()),
            middle_ids="|".join(nearest),
            middle_to_submitted=int(d[ids == r["truth"]].min()) if r["known"] else "",
            middle_unique_support=int(bool(r["gappa"]) and nearest == [r["gappa"]]),
        )


def main():
    ledger = {r["query"]: r for r in read("report/panel.tsv") if r["status"] == "ok"}
    ext = combine("extended", ledger)
    base = combine("release", ledger)
    prior = {r["observed_sha256"] for r in read("report/curation.tsv")}
    for r, b in zip(ext, base, strict=True):
        assert r["query"] == b["query"]
        r["rescue"] = blind_rescue(r, b)
        r["fallback"] = r["gappa"] or b["gappa"]
    arms = {"release": groups(base), "extended": groups(ext)}
    bounds = []
    for tag in (
        "independent",
        "unmatched451",
        "voucher",
        "distinct451",
        "all_new_accessions",
    ):
        d = arms["release"][tag]
        threshold = max(sum(bool(r[m]) for r in d) for m in ("gappa", "information"))
        bounds.extend(ceilings(tag, arms["extended"][tag], threshold))
    save("report/ceilings.tsv", bounds)
    save("report/review.tsv", list(hidden_check(arms["extended"]["independent"])))
    results = []
    for arm, panels in arms.items():
        d = panels["independent"]
        sources = {r["study"] for r in d if malaysia_batches(r["query"])}
        extra = {
            "unflagged_bega": [r for r in d if not published_flag(r["query"])],
            "other_sources": [r for r in d if r["study"] not in sources],
            "flagged_bega": [r for r in d if published_flag(r["query"])],
            "uganda_rDNA": [r for r in d if "MG753657" <= r["query"] <= "MG753770"],
            "mixed_complex": [r for r in d if "MG930826" <= r["query"] <= "MG930896"],
            "without_mixed": [
                r for r in d if not "MG930826" <= r["query"] <= "MG930896"
            ],
            "both_reviews": [
                r
                for r in d
                if not published_flag(r["query"])
                and not "MG930826" <= r["query"] <= "MG930896"
            ],
            "matched451": [r for r in d if r["extended451"] == "1"],
            "strict_unseen": [
                r for r in d if r["extended451"] == "0" and r["sha451"] not in prior
            ],
        }
        for tag, tab in {**panels, **extra}.items():
            if not tab:
                continue
            for m in ["gappa", "information", "separation_cal"] + (
                ["rescue", "fallback"] if arm == "extended" else []
            ):
                results.append(dict(panel=tag, arm=arm, method=m, **assess(tab, m)))
    save("report/sensitivity.tsv", results)
    influence = []
    for arm, panels in arms.items():
        d = panels["independent"]
        for group in sorted({r["study"] for r in d}):
            other = [r for r in d if r["study"] != group]
            for m in ("gappa", "information"):
                x = assess(other, m)
                influence.append(
                    dict(
                        arm=arm,
                        method=m,
                        excluded=group,
                        excluded_n=len(d) - len(other),
                        **{
                            k: x[k]
                            for k in [
                                "n",
                                "calls",
                                "correct",
                                "wrong",
                                "precision",
                                "coverage",
                            ]
                        },
                    )
                )
    save("report/influence.tsv", influence)


if __name__ == "__main__":
    main()

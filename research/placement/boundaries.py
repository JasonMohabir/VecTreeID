"""Empirical limits and precision diagnostics. These are conditional on the sample."""

from collections import Counter, defaultdict
from pathlib import Path

from scipy.stats import beta

from engine import load, save, table

MASKS = {
    "full": (641, 0),
    "ends451": (227, 224),
    "ends300": (150, 150),
    "ends500": (250, 250),
}


def oracle(records):
    size = Counter(y for x, y in records)
    groups = defaultdict(Counter)
    for x, y in records:
        groups[x][y] += 1
    best = sum(max(c.values()) for c in groups.values())
    weighted = sum(
        max(v / size[s] for s, v in c.items()) for c in groups.values()
    ) / len(size)
    return dict(
        records=len(records),
        species=len(size),
        patterns=len(groups),
        conflicting=sum(len(c) > 1 for c in groups.values()),
        minimum_mistakes=len(records) - best,
        record_ceiling=best / len(records),
        species_balanced_ceiling=weighted,
    )


def ceilings():
    labels = load("../met.json")
    seq = load("../seq.json")
    for tag, (left, right) in MASKS.items():
        for subset in ("all", "Culicidae"):
            for names in (False, True):
                sample = [
                    (s[:left] + (s[-right:] if right else ""), labels[k]["species"])
                    for k, s in seq.items()
                    if (subset == "all" or labels[k]["family"] == subset)
                    and (not names or labels[k]["named"])
                ]
                yield dict(
                    mask=tag, scope=subset, named_only=int(names), **oracle(sample)
                )


def upper(n, k, alpha=0.05):
    # Exact binomial upper endpoint for independent, prespecified tests.
    if not n:
        return ""
    return 1.0 if k == n else float(beta.ppf(1 - alpha, k + 1, n - k))


def diagnostics(folder):
    # Keep a species as a single unit for the "any false name" measure.
    preds = [
        x
        for x in table(folder / "predictions.tsv")
        if x["arm"] == "ENA" and not int(x["known"])
    ]
    taxa = {r["truth"] for r in preds}
    for r in table(folder / "species.tsv"):
        if r["panel"] != "ENA":
            continue
        c, w, f, n = map(
            int, (r["correct"], r["wrong"], r["overcalls"], r["n_missing"])
        )
        affected = len({x["truth"] for x in preds if x[r["method"]]})
        yield dict(
            method=r["method"],
            species_calls=c + w + f,
            incorrect=w + f,
            incorrect_upper_95_iid=upper(c + w + f, w + f),
            n_missing=n,
            overcalls=f,
            overcall_upper_95_iid=upper(n, f),
            absent_taxa=len(taxa),
            taxa_with_overcall=affected,
            any_overcall_upper_95_iid_taxa=upper(len(taxa), affected),
        )


if __name__ == "__main__":
    directory = Path("report")
    save(directory / "bounds.tsv", list(ceilings()))
    save(directory / "uncertainty.tsv", list(diagnostics(directory)))

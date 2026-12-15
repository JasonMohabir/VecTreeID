"""Paired perturbations of reference annotation and placement assumptions."""

from pathlib import Path
from random import Random
from statistics import median

from benchmark import META, NAMES, REPORT, counts, map_rows, score
from design import write
from engine import fa, features, runepa, save
from learn import rows


def analyze():
    truth = map_rows("decisions.tsv")
    base = Path("external")
    ref = fa(base / "ref.fa")
    baseline = {}
    results = []

    def evaluate(arm, data, changed=0):
        for r in data:
            t = truth[r["query"]]
            r.update(
                truth=t["truth"], known=int(t["known"]), truth_genus=t["label_genus"]
            )
            score(r)
            for m in ["guard", "combined", "open_placement"]:
                if r[m] not in NAMES:
                    r[m] = ""
            if arm == "release_tree":
                baseline[r["query"]] = r
        assert set(truth) == {x["query"] for x in data}
        for key in ["guard", "combined", "open_placement", "placement_genus"]:

            def flip(r):
                return r[key] != baseline[r["query"]][key]

            if key == "placement_genus":
                # Genus error is recorded across all 460 queries, including missing species.
                c = sum(r[key] == r["truth_genus"] for r in data)
                w = sum(bool(r[key]) for r in data) - c
                f = ""
            else:
                x = counts(arm, key, data)
                c, w, f = x["correct"], x["wrong"], x["overcalls"]
            results.append(
                dict(
                    arm=arm,
                    method=key,
                    swapped_labels=changed,
                    n=len(data),
                    changes=sum(map(flip, data)),
                    correct=c,
                    wrong=w,
                    overcalls=f,
                    median_support_change=median(
                        abs(r["support"] - baseline[r["query"]]["support"])
                        for r in data
                    ),
                )
            )

    evaluate("release_tree", rows(base))
    for arm in ["jc_model", "lengths", "refit", "sparse"]:
        evaluate(arm, rows(Path(arm)))
    for i in range(3):
        for pct in [1, 5]:
            rng = Random(8317 + i)
            ids = rng.sample(sorted(ref), round(len(ref) * pct / 100))
            permuted = ids[1:] + ids[:1]
            met = META | {k: META[j] for k, j in zip(ids, permuted)}
            n = sum(met[k]["species"] != META[k]["species"] for k in ids)
            d = features(
                base / "ref.fa",
                base / "queries.fa",
                base / "stable/epa_result.jplace",
                met,
            )
            evaluate(f"permute{pct}_rep{i}", d, n)
    # Repeatable observation-level stress only, independent of the reference labels.
    for count in [1, 3]:
        out = Path("noise" + str(count))
        q = fa(base / "queries.fa")
        for key, s in q.items():
            rng = Random("observation." + key)
            seq = list(s)
            sites = rng.sample([j for j, c in enumerate(seq) if c != "N"], 3)
            for j in sites[:count]:
                seq[j] = rng.choice("ACGT".replace(seq[j], ""))
            q[key] = "".join(seq)
        if not out.exists():
            out.mkdir()
            write(out / "queries.fa", q.items())
            runepa(
                base / "ref.fa",
                base / "tree.nwk",
                out / "queries.fa",
                out / "stable",
                2,
            )
        assert q == fa(out / "queries.fa")
        evaluate(
            out.name,
            features(
                base / "ref.fa",
                out / "queries.fa",
                out / "stable/epa_result.jplace",
                META,
            ),
        )
    REPORT.mkdir(exist_ok=True)
    save(REPORT / "perturbations.tsv", results)


if __name__ == "__main__":
    analyze()

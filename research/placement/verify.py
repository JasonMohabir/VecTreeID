"""Check the final CLI, reporting invariants and agreement with held-out predictions."""

from collections import Counter
from pathlib import Path

from engine import save, table


def main():
    report = Path("report")
    public = {
        r["query"]: r for r in table(report / "predictions.tsv") if r["arm"] == "ENA"
    }
    assert len(public) == 460
    result = []
    for name, m in [
        ("replay", "guard"),
        ("open_replay", "open_placement"),
        ("mix_replay", "synthesis"),
        ("partial", "guard_partial"),
    ]:
        for panel, n in [("public", 460), ("field", 228)]:
            if name == "partial" and panel == "public":
                continue
            data = table(Path(name) / (panel + "_invariance.tsv"))
            assert len(data) == n
            diff = {
                k: sum(int(r[k]) for r in data)
                for k in (
                    "label_change",
                    "reason_change",
                    "projection_change",
                )
            }
            assert diff["label_change"] == 0
            calls = table(Path(name) / (panel + "0") / "calls.tsv")
            assert len(calls) == n
            split = {
                r["query"]: r
                for i in range(1, 5)
                for r in table(Path(name) / f"{panel}{i}" / "calls.tsv")
            }
            assert set(split) == {r["query"] for r in calls}
            nums = [
                "combined_score",
                "distance_score",
                "synthesis_score",
                "p_genus",
                "p_missing",
                "p_missing_in_genus",
                "p_candidate",
                "py_missing",
            ]
            errors = []
            for row in calls:
                other = split[row["query"]]
                assert all(
                    row.get(k) == other.get(k)
                    for k in [
                        "decision",
                        "reported",
                        "reported_species_id",
                        "reason",
                        "placement_id",
                    ]
                )
                err = []
                for key in nums:
                    a, b = row.get(key), other.get(key)
                    assert bool(a) == bool(b)
                    if a:
                        err.append(abs(float(a) - float(b)))
                errors.append(max(err, default=0.0))
            diff.update(
                score_differences=sum(e > 0 for e in errors),
                max_absolute_difference=max(errors),
                above_tolerance=sum(e > 1e-12 for e in errors),
            )
            assert not diff["above_tolerance"]
            cnt = Counter(r["decision"] for r in calls)
            for r in calls:
                assert bool(r["reported"]) == (r["decision"] != "defer")
                if panel == "public":
                    v = public[r["query"]]
                    assert (r["nearest"] if r["decision"] == "species" else "") == v[
                        m
                    ], r["query"]
                if r["p_genus"]:
                    assert (
                        0
                        <= float(r["p_candidate"])
                        <= float(r["p_genus"])
                        <= 1.000000001
                    )
            result.append(
                dict(
                    method=m,
                    panel=panel,
                    records=n,
                    species=cnt["species"],
                    genus=cnt["genus"],
                    defer=cnt["defer"],
                    **diff,
                )
            )
    save(report / "invariance.tsv", result)
    print("All checks passed")


if __name__ == "__main__":
    main()

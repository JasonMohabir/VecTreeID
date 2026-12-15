from collections import defaultdict

from engine import P, fa, features, load, predict, save, table


def main():
    d = table("augmentation_design.tsv")
    obs = {r["query"]: r for r in d if r["role"] != "add"}
    models = load("models.json")
    full = fa("external/complete.fa")
    for arm in ["control", "expanded"]:
        out = P(arm)
        m = load(out / "local.json")
        rows = features(
            out / "ref.fa", out / "queries.fa", out / "stable/epa_result.jplace", m
        )
        for r in rows:
            predict(r, models)
            a = obs[r["query"]]
            for k in [
                "candidate",
                "support",
                "d1",
                "d2",
                "reported",
                "nearest",
                "guard",
                "gap_only",
                "combined",
                "decision",
                "reason",
                "distance",
            ]:
                a[arm + "_" + k] = r[k]
    save("addition_predictions.tsv", list(obs.values()))
    scores = []
    for subset, key in [
        ("missing", lambda r: r["role"] == "new"),
        ("missing_novel", lambda r: r["role"] == "new" and int(r["unseen"])),
        ("missing_geo", lambda r: r["role"] == "new" and int(r["different_country"])),
        (
            "missing_project",
            lambda r: r["role"] == "new" and int(r["different_project"]),
        ),
        ("existing", lambda r: r["role"] == "existing"),
    ]:
        a = [r for r in obs.values() if key(r)]
        for arm in ["control", "expanded"]:
            for policy in ["guard", "gap_only", "combined", "distance", "nearest"]:
                k = arm + "_" + policy
                c = sum(r[k] == r["truth"] for r in a)
                w = sum(bool(r[k]) and r[k] != r["truth"] for r in a)
                row = dict(
                    panel=subset,
                    arm=arm,
                    method=policy,
                    n=len(a),
                    taxa=len(set(r["truth"] for r in a)),
                    correct=c,
                    wrong=w,
                    defer=len(a) - c - w,
                )
                scores.append(row)
                if policy in ["guard", "combined", "nearest"]:
                    print(*row.values())
    save("addition_scores.tsv", scores)
    groups = defaultdict(list)
    for r in d:
        groups[full[r["query"]]].append(r)
    conflicts = []
    for group in groups.values():
        if len({r["truth"] for r in group}) > 1:
            print("shared 641", [(r["query"], r["label"]) for r in group])
            conflicts.extend(
                [
                    dict(
                        cluster=group[0]["query"],
                        query=r["query"],
                        label=r["label"],
                        truth=r["truth"],
                        role=r["role"],
                    )
                    for r in group
                ]
            )
    if conflicts:
        save("external_conflicts.tsv", conflicts)


if __name__ == "__main__":
    main()

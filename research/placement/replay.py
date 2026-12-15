import subprocess
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor

from design import write
from engine import P, fa, save, table


def main():
    relaxed = "--relaxed" in sys.argv
    policy = (
        "synthesis"
        if "--synthesis" in sys.argv
        else "open"
        if "--open" in sys.argv
        else "guard"
    )
    root = P(
        "mix_replay"
        if policy == "synthesis"
        else "open_replay"
        if policy == "open"
        else "partial"
        if relaxed
        else ("recheck" if "--recheck" in sys.argv else "replay")
    )
    root.mkdir(exist_ok=False)
    tasks = []
    for panel, path, layout in [
        ("field", "../field.fa", "fragments"),
        ("public", "external/complete.fa", "aligned"),
    ]:
        if relaxed and panel == "public":
            continue
        data = list(fa(path).items())
        for i, group in enumerate([data] + [data[j::4] for j in range(4)]):
            file = root / f"{panel}{i}.fa"
            write(file, group)
            tasks.append((file, layout))

    def execute(arg):
        f, input_layout = arg
        subprocess.run(
            [
                sys.executable,
                "place.py",
                "--query",
                str(f),
                "--out",
                str(f.with_suffix("")),
                "--repo",
                "..",
                "--layout",
                input_layout,
                "--policy",
                policy,
                "--threads",
                "2",
                "--min-observed",
                "440" if relaxed else "451",
            ],
            check=True,
        )

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(execute, tasks))
    for panel in ["field", "public"]:
        if relaxed and panel == "public":
            continue

        def d(i):
            return {r["query"]: r for r in table(root / f"{panel}{i}" / "calls.tsv")}

        base = d(0)
        other = {k: v for j in range(1, 5) for k, v in d(j).items()}
        assert set(base) == set(other)
        cmp = []
        for k, r in base.items():
            b = other[k]
            cmp.append(
                dict(
                    query=k,
                    all=r["reported"],
                    split=b["reported"],
                    label_change=int(
                        r["reported"] != b["reported"] or r["decision"] != b["decision"]
                    ),
                    reason_change=int(r["reason"] != b["reason"]),
                    projection_change=int(r["placement_id"] != b["placement_id"]),
                    score_change=int(
                        any(
                            r.get(key) != b.get(key)
                            for key in [
                                "combined_score",
                                "distance_score",
                                "synthesis_score",
                                "p_genus",
                                "p_missing",
                                "p_candidate",
                            ]
                        )
                    ),
                )
            )
        save(root / f"{panel}_invariance.tsv", cmp)
        print(
            panel,
            Counter(r["reason"] for r in base.values()),
            [sum(r[f] for r in cmp) for f in list(cmp[0])[3:]],
        )


if __name__ == "__main__":
    main()

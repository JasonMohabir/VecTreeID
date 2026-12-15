"""Descriptive ranking diagnostics at matched issued counts. Never fit thresholds here."""

from benchmark import NAMES, REPORT, counts
from engine import save, table


def main():
    data = table(REPORT / "predictions.tsv")
    policies = [
        "distance_p_candidate",
        "placement_p_candidate",
        "synthesis_score",
        "distance_score",
        "combined_score",
    ]
    out = []
    for name, obs in [
        ("ENA", [r for r in data if r["arm"] == "ENA"]),
        ("novel", [r for r in data if r["arm"] in ("novel", "absent")]),
    ]:
        known = [r for r in obs if int(r["known"])]
        for r in obs:
            r["known"] = int(r["known"])
        for m in policies:
            for target in [0.1, 0.25, 0.4, 0.5, 0.6, 0.7, 0.8]:
                n = round(target * len(known))
                vals = sorted(
                    (float(r[m]) for r in known if r["nearest"] in NAMES), reverse=True
                )
                if len(vals) < n:
                    continue
                cutoff = vals[n - 1]
                for r in obs:
                    r["trial"] = (
                        r["nearest"]
                        if r["nearest"] in NAMES and float(r[m]) >= cutoff
                        else ""
                    )
                out.append(
                    dict(
                        counts(name, "trial", obs),
                        method=m,
                        target=target,
                        issued_target=n,
                        cutoff=cutoff,
                    )
                )
    save(REPORT / "matched.tsv", out)


if __name__ == "__main__":
    main()

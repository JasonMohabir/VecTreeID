"""Compare species decisions on a common set. Reuse no true labels as features."""

from collections import defaultdict
from pathlib import Path

import numpy as np

import synthesis
from decision import probabilities, select
from engine import load, predict, save, table
from learn import rows

REPORT = Path("report")
META = load("../met.json")
NAMES = {v["species"]: v["name"] for v in META.values() if v["named"]}
GENUS = {v["species"]: v["genus"] for v in META.values()}
MODELS = load("decision.json")
LEGACY = load("models.json")
PRIMARY = [
    "nearest",
    "gap_only",
    "guard",
    "combined",
    "distance",
    "open_distance",
    "open_placement",
]
OTHER = [
    "synthesis",
    "gappa95",
    "nb8",
    "nb8_boot80",
    "word8_boot80",
    "information",
    "py_species",
]
BASE = ["tree", "blast", "agreement"]
SOFT = ["proximity_0.001", "proximity_0.003", "proximity_0.01"]
SOURCES = ["comparators", "novelty", "information"]


def map_rows(path, key="query"):
    data = table(path)
    index = {r[key]: r for r in data}
    if len(data) != len(index):
        raise ValueError(f"Duplicate keys in {path}")
    return index


def extra(folder):
    out = synthesis.gappa_calls(Path("gappa") / folder / "per_query.tsv")
    for name in SOURCES:
        more = map_rows(Path("comparisons") / name / folder / "calls.tsv")
        if set(more) != set(out):
            raise ValueError(("Off-panel calls", folder, name, len(more), len(out)))
        for q, r in more.items():
            out[q].update(r)
    return out


def score(r):
    predict(r, LEGACY)
    for key in ["distance", "placement"]:
        m = MODELS[key]
        prob = probabilities(r, m)
        rank, label, _ = select(r, prob)
        r.update({key + "_" + k: v for k, v in prob.items()})
        r["open_" + key] = r["nearest"] if rank == "species" else ""
        r[key + "_rank"] = rank
        r[key + "_label"] = label
        r[key + "_genus"] = r["genus"] if rank != "defer" else ""


def observations():
    ensemble = load("synthesis.json")
    data = []
    ref = map_rows("decisions.tsv")
    soft = defaultdict(dict)
    for r in table("geometry.tsv"):
        x = soft[r["query"]]
        x["proximity_" + r["tau"]] = (
            r["taxon_id"] if float(r["support"]) >= 0.95 else ""
        )
        x["edpl"] = r["edpl"]
    for task in ["external", "test", "unseen"]:
        for folder in (
            [Path("external")]
            if task == "external"
            else sorted(Path(task).glob("*[0-4]"))
        ):
            other = extra(folder)
            if task == "test":
                ref = {
                    r["query"]: r
                    for r in table("holdout.tsv")
                    if r["design"] + r["fold"] == folder.name
                }
            if task == "unseen":
                ref = load(folder / "truth.json")
            for r in rows(folder):
                q = r["query"]
                if q not in ref:
                    continue
                v = ref[q]
                score(r)
                r.update(other[q])
                r["synthesis"] = r["nearest"] if synthesis.accepted(r, ensemble) else ""
                r["synthesis_score"] = synthesis.score(r, ensemble)
                if task == "unseen":
                    r.update(
                        truth=v["species"], truth_genus=v["genus"], known=0, arm="genus"
                    )
                else:
                    r.update(
                        truth=v["truth"],
                        known=int(v["known"]),
                        **{k: v[k] for k in BASE},
                    )
                    if task == "external":
                        r.update(
                            arm="ENA",
                            truth_genus=v["label_genus"],
                            voucher=int(v["voucher"]),
                            exact451=int(v["exact451"]),
                            conflicted=int(v["whole_conflict"]),
                            **soft[q],
                        )
                    else:
                        r.update(arm=v["design"], truth_genus=GENUS[r["truth"]])
                for k in PRIMARY + OTHER + BASE + SOFT:
                    if k in r and r[k] not in NAMES:
                        r[k] = ""
                data.append(r)
    return data


def ratio(n, d):
    return round(n / d, 6) if d else ""


def macro(xs, criterion):
    groups = defaultdict(list)
    for r in xs:
        groups[r["truth"]].append(int(criterion(r)))
    return (
        round(float(np.mean([np.mean(g) for g in groups.values()])), 6)
        if groups
        else ""
    )


def counts(panel, method, obs):
    k = [r for r in obs if r["known"]]
    u = [r for r in obs if not r["known"]]
    c = sum(r[method] == r["truth"] for r in k)
    w = sum(bool(r[method]) for r in k) - c
    f = sum(bool(r[method]) for r in u)
    return dict(
        panel=panel,
        method=method,
        n_present=len(k),
        correct=c,
        wrong=w,
        withheld_present=len(k) - c - w,
        n_missing=len(u),
        overcalls=f,
        false_call_rate=ratio(f, len(u)),
        known_yield=ratio(c, len(k)),
        known_precision=ratio(c, c + w),
        precision_at_panel_mix=ratio(c, c + w + f),
        macro_yield=macro(k, lambda r: r[method] == r["truth"]),
        macro_false_call=macro(u, lambda r: bool(r[method])),
    )


def rank_results(tag, d):
    for m in ["genus_fallback", "py_genus", "distance_genus", "placement_genus"]:
        c = sum(r[m] == r["truth_genus"] for r in d)
        n = sum(bool(r[m]) for r in d)
        yield dict(
            panel=tag,
            method=m,
            n=len(d),
            correct=c,
            wrong=n - c,
            deferred=len(d) - n,
            precision=ratio(c, n),
            yield_rate=ratio(c, len(d)),
        )


def calibration(tag, d):
    for method in ["distance", "placement", "py"]:
        for key, truth in [
            ("p_candidate", lambda r: r["nearest"] == r["truth"]),
            ("p_missing", lambda r: not r["known"]),
            ("p_genus", lambda r: r["genus"] == r["truth_genus"]),
        ]:
            if method == "py" and key != "p_missing":
                continue
            field = method + "_" + key if method != "py" else "py_missing"
            p = np.array([float(r[field]) for r in d])
            y = np.array([int(truth(r)) for r in d])
            loss = np.square(p - y)
            z = np.clip(p, 1e-12, 1 - 1e-12)
            log = -(y * np.log(z) + (1 - y) * np.log(1 - z))
            ix = np.minimum((10 * p).astype(int), 9)
            for bin_id in [-1, *sorted(set(ix))]:
                subset = ix >= 0 if bin_id == -1 else ix == bin_id
                yield dict(
                    panel=tag,
                    model=method,
                    outcome=key,
                    bin="all" if bin_id == -1 else bin_id,
                    n=sum(subset),
                    mean=float(p[subset].mean()),
                    observed=float(y[subset].mean()),
                    brier=float(loss[subset].mean()),
                    log_loss=float(log[subset].mean()),
                )


def sweep(tag, d):
    for k in ["distance", "placement"]:
        for prior in [0.1, 0.5, 0.9]:
            probs = [probabilities(r, MODELS[k], prior) for r in d]
            for th in [0.6, 0.7, 0.8, 0.85, 0.9, 0.95, 0.975, 0.99, 0.995, 0.999]:
                for r, p in zip(d, probs, strict=True):
                    r["trial"] = (
                        r["nearest"] if select(r, p, th)[0] == "species" else ""
                    )
                yield dict(counts(tag, "trial", d), method=k, prior=prior, threshold=th)


def transfer_rates(results):
    for r in results:
        if r["panel"] != "ENA":
            continue
        c = (r["correct"] + r["wrong"]) / r["n_present"]
        b = r["wrong"] / r["n_present"]
        f = r["overcalls"] / r["n_missing"]
        for pi in [0.01, 0.1, 0.25, 0.5, 0.75, 0.9]:
            coverage = (1 - pi) * c + pi * f
            yield dict(
                method=r["method"],
                missing_share=pi,
                coverage=coverage,
                precision=ratio((1 - pi) * (c - b), coverage),
                correct_per_query=(1 - pi) * (c - b),
            )


def pairs(obs):
    rng = np.random.default_rng(72061)
    for present in [True, False]:
        d = [r for r in obs if bool(r["known"]) == present]
        ids = sorted({r["truth"] for r in d})
        w = rng.multinomial(len(ids), np.full(len(ids), 1 / len(ids)), size=5000) / len(
            ids
        )
        for a, b in [
            ("tree", "guard"),
            ("open_distance", "open_placement"),
            ("guard", "open_placement"),
            ("tree", "gappa95"),
            ("tree", "synthesis"),
            ("guard", "synthesis"),
            ("gap_only", "guard"),
            ("agreement", "open_placement"),
        ]:
            for label in ["correct", "wrong"] if present else ["overcall"]:

                def hit(r, m):
                    return int(
                        bool(r[m]) and (r[m] == r["truth"]) == (label == "correct")
                    )

                delta = np.array(
                    [
                        np.mean([hit(r, b) - hit(r, a) for r in d if r["truth"] == k])
                        for k in ids
                    ]
                )
                lo, hi = np.quantile(w @ delta, [0.025, 0.975])
                yield dict(
                    present=int(present),
                    taxa=len(ids),
                    baseline=a,
                    challenger=b,
                    metric=label,
                    gained=sum(hit(r, b) > hit(r, a) for r in d),
                    lost=sum(hit(r, b) < hit(r, a) for r in d),
                    macro_delta=delta.mean(),
                    low=lo,
                    high=hi,
                )


def main():
    REPORT.mkdir(exist_ok=True)
    data = observations()
    summary = []
    ranks = []
    cal = []
    curves = []
    ena = [r for r in data if r["arm"] == "ENA"]
    assert len(ena) == 460
    methods = PRIMARY + OTHER + BASE
    for name, d, selected in [
        ("ENA", ena, methods + SOFT),
        ("new451", [r for r in ena if not r["exact451"]], methods + SOFT),
        ("voucher", [r for r in ena if r["voucher"]], methods + SOFT),
        ("no_conflicts", [r for r in ena if not r["conflicted"]], methods + SOFT),
        ("record", [r for r in data if r["arm"] in ("record", "absent")], methods),
        ("novel", [r for r in data if r["arm"] in ("novel", "absent")], methods),
        ("genus_removed", [r for r in data if r["arm"] == "genus"], PRIMARY + OTHER),
    ]:
        assert d
        summary.extend(counts(name, k, d) for k in selected)
        ranks.extend(rank_results(name, d))
        if name in ["ENA", "novel", "record", "genus_removed"]:
            cal.extend(calibration(name, d))
            curves.extend(sweep(name, d))
    save(REPORT / "species.tsv", summary)
    save(REPORT / "genus.tsv", ranks)
    save(REPORT / "calibration.tsv", cal)
    save(REPORT / "sensitivity.tsv", curves)
    save(REPORT / "prevalence.tsv", list(transfer_rates(summary)))
    save(REPORT / "paired.tsv", list(pairs(ena)))
    keys = [
        "query",
        "arm",
        "truth",
        "truth_genus",
        "known",
        "d1",
        "gap",
        "support",
        "edpl",
        "distance_score",
        "combined_score",
        "synthesis_score",
        "genus",
        "genus_fallback",
        "distance_genus",
        "placement_genus",
        "py_genus",
        "py_missing",
        *methods,
        *SOFT,
    ]
    keys += [k for k in ena[0] if k.startswith(("distance_p_", "placement_p_"))]
    save(REPORT / "predictions.tsv", [{k: r.get(k, "") for k in keys} for r in data])
    cli = Path("open_replay/public0/calls.tsv")
    if cli.exists():
        calls = map_rows(cli)
        assert len(ena) == len(calls)
        for r in ena:
            v = calls[r["query"]]
            assert (v["decision"], v["reported"]) == (
                r["placement_rank"],
                r["placement_label"],
            ), r["query"]
    print(len(data), "records", len(summary), "comparisons")


if __name__ == "__main__":
    main()

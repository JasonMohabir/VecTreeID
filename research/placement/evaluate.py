import ast
from collections import defaultdict

import numpy as np

from engine import P, load, predict, save, table
from learn import dataset, rows

met = load("../met.json")
anc = {r[0]: r[0] for v in load("../tax.json").values() for r in v if r[2] == "species"}
anc.update({k.split("|")[1]: v["species"] for k, v in met.items()})
genus = {v["species"]: v["genus"] for v in met.values()}


def getid(x):
    return ast.literal_eval(x)[0] if x.startswith("(") else ""


def baseline(p):
    out = {}
    for a in table(p / "release" / "trial_COX1.asv_assignment.results.tsv"):
        b = (
            anc.get(getid(a["BLAST_TopHit_LCR"]), "")
            if a["PassedSpeciesAssignmentThreshold"] == "True"
            else ""
        )
        t = anc.get(getid(a["Tree_EPA_LCR"]), "")
        out[a[""]] = dict(blast=b, tree=t, agreement=t if t == b else "")
    return out


def allsets():
    models = load("models.json")
    d = dataset("test")
    states = {}
    for p in sorted(P("test").glob("*[0-4]")):
        states[p.name] = baseline(p)
    for r in d:
        predict(r, models)
        r.update(states[r["design"] + r["fold"]][r["query"]])
    save("holdout.tsv", d)
    u = [r for r in d if r["design"] == "absent"]
    for m in ["novel", "record"]:
        yield m, [r for r in d if r["design"] == m], u
    p = P("external")
    labels = {
        r["accession"]: r for r in table(p / "panel_audit.tsv") if r["status"] == "ok"
    }
    states = baseline(p)
    d = rows(p)
    assert len(d) == len(labels) == len(states)
    for r in d:
        v = labels[r["query"]]
        r.update(
            truth=v["tax_id"],
            label=v["scientific_name"],
            known=int(v["present"]),
            exact451=int(v["exact451"]),
            exact641=int(v["exact641"]),
        )
        predict(r, models)
        r.update(states[r["query"]])
    save("external_predictions.tsv", d)
    for name, s in [
        ("ENA", d),
        ("ENA_unseen", [r for r in d if not r["exact451"]]),
        ("ENA_new641", [r for r in d if not r["exact641"]]),
    ]:
        yield name, [r for r in s if r["known"]], [r for r in s if not r["known"]]


def macro(d, fn):
    a = defaultdict(list)
    for r in d:
        a[r["truth"]].append(int(fn(r)))
    return float(np.mean([np.mean(v) for v in a.values()]))


def main():
    scores = []
    rank = []
    for study, k, u in allsets():
        print(
            study,
            "known/absent records and species",
            len(k),
            len(u),
            len({r["truth"] for r in k}),
            len({r["truth"] for r in u}),
        )
        for method in [
            "tree",
            "blast",
            "agreement",
            "gap_only",
            "guard",
            "distance",
            "combined",
        ]:
            yes = [r for r in k if r[method]]
            correct = sum(r[method] == r["truth"] for r in yes)
            over = sum(bool(r[method]) for r in u)
            s = dict(
                panel=study,
                method=method,
                n_known=len(k),
                issued=len(yes),
                correct=correct,
                wrong=len(yes) - correct,
                deferred=len(k) - len(yes),
                n_missing=len(u),
                overcalls=over,
                macro_correct=round(macro(k, lambda r: r[method] == r["truth"]), 5),
                macro_wrong=round(
                    macro(k, lambda r: r[method] and r[method] != r["truth"] or False),
                    5,
                ),
                macro_missing=round(macro(u, lambda r: bool(r[method])), 5),
            )
            scores.append(s)
            print(
                method,
                correct,
                s["wrong"],
                over,
                s["macro_correct"],
                s["macro_missing"],
            )
        for method in ["distance", "combined"]:
            score = method + "_score"
            for target in [0.25, 0.5, 0.6, 0.7, 0.8]:
                n = int(round(target * len(k)))
                vals = sorted((r[score] for r in k if r["nearest"]), reverse=True)
                if n > len(vals):
                    continue
                th = vals[n - 1]
                hits = [r for r in k if r[score] >= th]
                rank.append(
                    dict(
                        panel=study,
                        model=method,
                        requested=target,
                        threshold=th,
                        issued=len(hits),
                        wrong=sum(r["truth"] != r["nearest"] for r in hits),
                        overcalls=sum(r[score] >= th for r in u),
                    )
                )
    save("summary.tsv", scores)
    save("coverage.tsv", rank)


if __name__ == "__main__":
    main()

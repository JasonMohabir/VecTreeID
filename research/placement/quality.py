"""Independently check label collisions, strata, and the final executable's calls."""

from collections import Counter
from hashlib import sha256
from itertools import combinations

import numpy as np
from Bio.Seq import reverse_complement

from engine import fa, load, save, table


def main():
    raw = fa("external/raw.fa")
    labels = {r["accession"]: r for r in table("external/panel_audit.tsv")}
    meta = {r["accession"]: r for r in table("external/meta.tsv")}
    fa("external/complete.fa")
    ref = load("../met.json")
    named = {v["species"] for v in ref.values() if v["named"]}
    pairs = []
    conflicts = set()
    for a, b in combinations(raw, 2):
        if len(raw[a]) != len(raw[b]) or labels[a]["tax_id"] == labels[b]["tax_id"]:
            continue
        for strand, x in [("+", raw[a]), ("-", reverse_complement(raw[a]))]:
            shift = (x + x).find(raw[b])
            if shift < 0:
                continue
            assert x[shift:] + x[:shift] == raw[b]
            row = dict(
                first=a,
                first_label=labels[a]["scientific_name"],
                second=b,
                second_label=labels[b]["scientific_name"],
                bp=len(x),
                orientation=strand,
                left_rotation=shift,
                first_SHA256=sha256(raw[a].encode()).hexdigest(),
                second_SHA256=sha256(raw[b].encode()).hexdigest(),
            )
            pairs.append(row)
            conflicts.update((a, b))
            print(a, b, len(x), strand, shift)
            break
    if pairs:
        save("rotation_audit.tsv", pairs)
    d = table("external_predictions.tsv")
    c = {r["query"]: r for r in table("replay/public0/calls.tsv")}
    assert set(c) == {r["query"] for r in d}
    for r in d:
        z = c[r["query"]]
        r["cli"] = r["guard"] if r["guard"] in named else ""
        assert r["cli"] == (z["nearest"] if z["decision"] == "species" else "")
        r["tree_named"] = r["tree"] if r["tree"] in named else ""
        r["gap_named"] = r["gap_only"] if r["gap_only"] in named else ""
        r["label_genus"] = r["label"].split(" ")[0]
        r["genus_distance"] = (
            r["genus"] if float(r["d1"]) <= 45 and float(r["genus_gap"]) >= 2 else ""
        )
        r["genus_tree"] = r["genus_fallback"]
        r["voucher"] = int(bool(meta[r["query"]]["specimen_voucher"]))
        r["whole_conflict"] = int(r["query"] in conflicts)
        r["reported"] = z["reported"]
        r["decision"] = z["decision"]
        r["reason"] = z["reason"]
    save("decisions.tsv", d)
    data = []
    for scope, a in [
        ("all", d),
        ("novel451", [r for r in d if not int(r["exact451"])]),
        ("voucher", [r for r in d if r["voucher"]]),
        ("no_whole_conflict", [r for r in d if not r["whole_conflict"]]),
    ]:
        for m in [
            "tree",
            "tree_named",
            "blast",
            "agreement",
            "gap_only",
            "guard",
            "gap_named",
            "cli",
            "combined",
            "distance",
        ]:
            kn = [r for r in a if int(r["known"])]
            un = [r for r in a if not int(r["known"])]
            c = sum(r[m] == r["truth"] for r in kn)
            w = sum(r[m] != r["truth"] and bool(r[m]) for r in kn)
            f = sum(bool(r[m]) for r in un)
            row = dict(
                scope=scope,
                method=m,
                n_known=len(kn),
                correct=c,
                wrong=w,
                n_missing=len(un),
                overcalls=f,
            )
            data.append(row)
            if m in ["tree", "tree_named", "guard", "cli", "gap_named"]:
                print(*row.values())
    save("external_scores.tsv", data)
    print("guard vs gap discordance", sum(r["guard"] != r["gap_only"] for r in d))
    print("field", Counter(r["decision"] for r in table("replay/field0/calls.tsv")))
    rng = np.random.default_rng(24017)
    z = []
    for present in [True, False]:
        sub = [r for r in d if bool(int(r["known"])) == present]
        ids = sorted(set(r["truth"] for r in sub))
        W = rng.multinomial(len(ids), np.ones(len(ids)) / len(ids), 10000)
        for x, y in [
            ("tree", "guard"),
            ("tree_named", "cli"),
            ("distance", "combined"),
            ("genus_distance", "genus_tree"),
        ]:
            for metric in ["matches", "errors"]:
                if not present and metric == "matches" and not x.startswith("genus"):
                    continue
                truth = "label_genus" if x.startswith("genus") else "truth"

                def rate(r, k):
                    return int(
                        bool(r[k]) and (r[k] == r[truth]) == (metric == "matches")
                    )

                a = np.array(
                    [
                        [
                            sum(rate(r, x) for r in sub if r["truth"] == k),
                            sum(rate(r, y) for r in sub if r["truth"] == k),
                            sum(r["truth"] == k for r in sub),
                        ]
                        for k in ids
                    ]
                )
                delta = (a[:, 1] - a[:, 0]) / a[:, 2]
                ci = np.quantile(100 * (W @ delta) / len(ids), [0.025, 0.975])
                z.append(
                    dict(
                        present=present,
                        baseline=x,
                        alternative=y,
                        metric=metric,
                        total=len(sub),
                        taxa=len(ids),
                        base_n=a[:, 0].sum(),
                        alt_n=a[:, 1].sum(),
                        balanced_delta_pp=round(100 * delta.mean(), 3),
                        lo=round(ci[0], 3),
                        hi=round(ci[1], 3),
                    )
                )
    save("intervals.tsv", z)


if __name__ == "__main__":
    main()

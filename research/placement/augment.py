"""Pilot reference addition. Query accession is always disjoint from additions."""

import json
from collections import Counter, defaultdict
from hashlib import sha256

from design import mask, write
from engine import P, fa, load, save, table


def main():
    metadata = {r["accession"]: r for r in table("external/meta.tsv")}
    panel = {
        r["accession"]: r
        for r in table("external/panel_audit.tsv")
        if r["status"] == "ok"
    }
    full = fa("external/complete.fa")
    pool = defaultdict(list)
    for k, row in panel.items():
        if row["present"] == "0":
            pool[row["tax_id"]].append(k)

    def order(k):
        return (
            not bool(metadata[k]["specimen_voucher"]),
            sha256(k.encode()).hexdigest(),
        )

    picks = {t: min(x, key=order) for t, x in pool.items()}
    base = fa("external/ref.fa")
    added = {}
    selected = []
    audit = []
    met = load("../met.json")
    for k in sorted(full):
        r = panel[k]
        t = r["tax_id"]
        name = r["scientific_name"]
        a = picks.get(t)
        if a == k:
            tag = "ENA_" + k + "|" + t + "|" + name.replace(" ", "-")
            added[tag] = full[k]
            selected.append(k)
            met[tag] = dict(species=t, genus=name.split()[0], name=name)
            role = "add"
        elif not a:
            role = "existing"
        else:
            role = "new"

        def independent(field):
            return int(
                bool(
                    a
                    and metadata[k][field]
                    and metadata[a][field]
                    and metadata[k][field] != metadata[a][field]
                )
            )

        audit.append(
            dict(
                query=k,
                truth=t,
                label=name,
                role=role,
                anchor=a or "",
                voucher=metadata[k]["specimen_voucher"],
                project=metadata[k]["study_accession"],
                country=metadata[k]["country"],
                different_project=independent("study_accession"),
                different_country=independent("country"),
                different_sample=independent("sample_accession"),
            )
        )
    assert len(picks) == 191
    tests = set(full) - set(selected)
    ref = base | added
    sh = {mask(s) for s in ref.values()}
    for r in audit:
        r["unseen"] = int(mask(full[r["query"]]) not in sh)
    save("augmentation_design.tsv", audit)
    print(
        Counter((r["role"], r["unseen"]) for r in audit),
        sum(bool(metadata[k]["specimen_voucher"]) for k in selected),
    )
    assert not set(selected) & tests
    for arm, refs in [("control", base), ("expanded", ref)]:
        out = P(arm)
        out.mkdir(exist_ok=True)
        write(out / "ref.fa", refs.items())
        write(out / "queries.fa", ((k, mask(v)) for k, v in full.items() if k in tests))
        (out / "local.json").write_text(json.dumps(met))


if __name__ == "__main__":
    main()

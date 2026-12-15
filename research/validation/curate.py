"""Construct provenance-preserving COX1 candidate libraries using previous panels only."""

import argparse
import re
from collections import Counter, defaultdict
from pathlib import Path

from acquire import BINOMIAL, digest, read, save
from Bio.Seq import Seq
from design import mask, write
from engine import fa, load


def paper(k):
    if "PV662084" <= k <= "PV662106":
        return "Brasil2026"
    if "KP942677" <= k <= "KP942777":
        return "Sweden2017"
    if any(
        a <= k <= b
        for a, b in [
            ("MF381582", "MF381737"),
            ("MF040161", "MF040165"),
            ("KU551283", "KU551289"),
        ]
    ):
        return "Foster2017"
    return ""


def clean_voucher(s):
    return s.strip().lower() not in {
        "",
        "na",
        "n/a",
        "unknown",
        "none",
        "-",
        "not collected",
        "not applicable",
        "missing",
        "not provided",
    }


def stop(s):
    return "*" in str(Seq(s[1:640]).translate(5))


def prepare(study, repo):
    released = repo / "reference_databases"
    base = fa(released / "COX1.reference.msa")
    labels = load(repo / "research/placement/labels.json")
    assert len(base) == 2849 and set(base) == set(labels)
    tree = released / "COX1.reference.resolved.nwk"
    assert (
        digest(tree.read_text())
        == "bf745433a7026942227262a830445b8a34f01fdd1f901bf2a8e01d12918331d4"
    )
    assert (
        digest((released / "COX1.reference.msa").read_text())
        == "cf39f99b40cdf3c6348ff8b462e29137cf1cd1081dcd72187cbab12daac00051"
    )
    names = {v["species"]: v for v in labels.values()}
    original = defaultdict(set)
    for k, s in base.items():
        original[s].add(labels[k]["species"])
    original_ids = set(names)
    sources = {r["accession"]: r for r in read("selected.tsv") if int(r["previous"])}
    dna = {}
    audit = {}
    for panel in ["external", "transfer"]:
        d = study / panel
        dna.update(fa(d / "complete.fa"))
        audit.update({r["accession"]: r for r in read(d / "panel_audit.tsv")})
    assert set(audit) == set(sources) and len(dna) == 578
    pool = defaultdict(set)
    ends = defaultdict(set)
    for k, s in dna.items():
        assert digest(s) == audit[k]["signature"] and len(s) == 641
        pool[s].add(audit[k]["tax_id"])
        ends[mask(s)].add(audit[k]["tax_id"])
    for s, t in original.items():
        ends[mask(s)].update(t)
    forbidden = {
        x
        for r in read(repo / "research/evidence/placement/rotation_audit.tsv")
        for x in (r["first"], r["second"])
    }
    log = []
    kept = {}
    seen = set()

    def sortkey(k):
        return (
            not (clean_voucher(sources[k]["voucher"]) or paper(k) == "Foster2017"),
            -int(sources[k]["identifier_listed"]),
            digest(k),
        )

    for k in sorted(sources, key=sortkey):
        r = sources[k]
        a = audit[k]
        s = dna.get(k, "")
        t = a["tax_id"]
        name = a["scientific_name"]
        v = clean_voucher(r["voucher"]) or paper(k) == "Foster2017"
        why = ""
        if not s:
            why = a["status"]
        elif k in forbidden:
            why = "whole_record_label_conflict"
        elif t != r["tax_id"] or name != r["scientific_name"]:
            why = "annotation_changed"
        elif not re.fullmatch(BINOMIAL, name):
            why = "provisional_name"
        elif set(s) - set("ACGT") or stop(s):
            why = "coding_review"
        elif len(pool[s] | original[s]) > 1:
            why = "full_label_conflict"
        elif t in names and names[t]["family"] != "Culicidae":
            why = "lineage_conflict"
        elif t not in names and any(z["name"] == name for z in names.values()):
            why = "name_id_conflict"
        elif (t, s) in seen:
            why = "repeat_within_species"
        if not why:
            seen.add((t, s))
            identity = names.get(
                t, dict(name=name, genus=name.split()[0], species=t, family="Culicidae")
            )
            tag = (
                "ENA_"
                + a["version"]
                + "|"
                + t
                + "|"
                + identity["name"].replace(" ", "-")
            )
            labels[tag] = identity
            kept[tag] = (s, v)
            names[t] = identity
        log.append(
            dict(
                accession=k,
                version=a["version"],
                species=t,
                name=name,
                source=paper(k),
                backed=int(v),
                prior_species=int(t in original_ids),
                sequence_sha256=a["signature"],
                observed_sha256=digest(mask(s)) if s else "",
                release_exact=int(bool(s and t in original[s])),
                observed_conflict=int(bool(s and len(ends[mask(s)]) > 1)),
                status=why or "accepted",
                header="" if why else tag,
            )
        )
    Path("report").mkdir(exist_ok=True)
    save("report/curation.tsv", log)
    print("source decisions", Counter(r["status"] for r in log))
    inventories = []
    for model in ["release", "refit", "backed", "extended", "traceable"]:
        out = Path(model)
        out.mkdir(exist_ok=True)
        lib = {} if model == "traceable" else dict(base)
        if model not in ["release", "refit"]:
            for tag, (s, backed) in kept.items():
                if model == "backed" and not backed:
                    continue
                if model != "traceable" and labels[tag]["species"] in original[s]:
                    continue
                lib[tag] = s
        write(out / "ref.fa", lib.items())
        with (out / "taxa.tsv").open("w") as f:
            for tag in lib:
                z = labels[tag]
                print(
                    tag,
                    ";".join(
                        [
                            "Diptera",
                            z["family"] or "unassigned_family",
                            z["genus"] or "unassigned_genus",
                            z["species"],
                        ]
                    ),
                    sep="\t",
                    file=f,
                )
        if model == "release":
            (out / "tree.nwk").write_text(tree.read_text())
        taxa = {labels[k]["species"] for k in lib if labels[k]["family"] == "Culicidae"}
        patterns = defaultdict(set)
        for k, s in lib.items():
            patterns[mask(s)].add(labels[k]["species"])
        inventories.append(
            dict(
                arm=model,
                records=len(lib),
                added=sum(k.startswith("ENA_") for k in lib),
                mosquito_species=len(taxa),
                new_species=len(taxa - original_ids),
                observations=len(patterns),
                conflicting_patterns=sum(len(v) > 1 for v in patterns.values()),
                ref_sha256=digest((out / "ref.fa").read_text()),
            )
        )
    save("report/inventory.tsv", inventories)
    save("report/labels.tsv", [dict(taxon=k, **names[k]) for k in sorted(names)])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, required=True)
    p.add_argument("--repo", type=Path, required=True)
    a = p.parse_args()
    prepare(a.study, a.repo)

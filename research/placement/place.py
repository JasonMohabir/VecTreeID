"""Research CLI for the VecTreeID v0.2.2 COX1 reference coordinates."""

import argparse
import hashlib
import json
import re
import subprocess
from collections import Counter
from pathlib import Path as P

import synthesis
from decision import probabilities, select
from design import mask, write
from engine import fa, features, load, predict, runepa, save

HERE = P(__file__).resolve().parent


def sha(p):
    return hashlib.sha256(P(p).read_bytes()).hexdigest()


def inputs(a, ref, out):
    raw = fa(a.query)
    for k, s in raw.items():
        if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.|:-]*", k) or k.startswith(
            "Reference_"
        ):
            raise ValueError(
                "Use unique simple query IDs, excluding the Reference_ prefix"
            )
        if set(s) - set("ACGTN-"):
            raise ValueError(f"Unsupported symbol in {k}")
    if a.layout == "fragments":
        if any("-" in s for s in raw.values()):
            raise ValueError("Expected unaligned fragments")
        with (
            open(out / "aligned.fa", "w") as f,
            open(out / "alignment.log", "w") as log,
        ):
            subprocess.run(
                [
                    "mafft",
                    "--addfragments",
                    str(a.query.resolve()),
                    "--thread",
                    str(a.threads),
                    "--6merpair",
                    str(ref.resolve()),
                ],
                stdout=f,
                stderr=log,
                check=True,
            )
        alignment = fa(out / "aligned.fa")
        references = fa(ref)
        if set(alignment) != set(raw) | set(references):
            raise ValueError("Alignment IDs changed")
        index = [j for j, c in enumerate(alignment[next(iter(references))]) if c != "-"]

        def project(k):
            return "".join(alignment[k][j] for j in index)

        if len(index) != 641 or not all(project(k) == v for k, v in references.items()):
            raise ValueError("Reference coordinates changed")
        raw = {k: project(k) for k in raw}
    elif a.layout == "ends":
        raw = {
            k: s[:227] + "N" * 190 + s[227:] if len(s) == 451 else ""
            for k, s in raw.items()
        }
    return raw


def process(a):
    if a.threads < 1:
        raise ValueError("Use at least one thread")
    if not (0 < a.prior < 1 and 0.5 < a.threshold <= 1):
        raise ValueError("Expected prior in (0,1) and threshold in (0.5,1]")
    if a.policy != "guard" and a.min_observed != 451:
        raise ValueError("Learned policy requires complete observations")
    ref = a.repo / "reference_databases/COX1.reference.msa"
    tree = a.repo / "reference_databases/COX1.reference.resolved.nwk"
    for f, h in [
        (ref, "cf39f99b40cdf3c6348ff8b462e29137cf1cd1081dcd72187cbab12daac00051"),
        (tree, "bf745433a7026942227262a830445b8a34f01fdd1f901bf2a8e01d12918331d4"),
    ]:
        if sha(f) != h:
            raise ValueError(f"Reference checksum mismatch in {f}")
    out = a.out
    out.mkdir(parents=True, exist_ok=False)
    raw = inputs(a, ref, out)
    chosen = {
        k: mask(s).replace("-", "N")
        for k, s in raw.items()
        if len(s) == 641
        and sum(t in "ACGT" for t in s[:227] + s[-224:]) >= a.min_observed
    }
    representatives = {}
    mapping = {}
    for k, s in chosen.items():
        mapping[k] = representatives.setdefault(
            s, "q_" + hashlib.sha256(s.encode()).hexdigest()[:24]
        )
    estimates = {}
    if chosen:
        qpath = out / "masked.fa"
        write(qpath, sorted((v, k) for k, v in representatives.items()))
        jp = runepa(ref, tree, qpath, out / "epa", a.threads)
        met = load(HERE / "labels.json")
        models = load(HERE / "models.json")
        joint = load(HERE / "decision.json")["placement"]
        if a.policy in {"synthesis", "information", "gappa95"}:
            votes = synthesis.evidence(ref, qpath, jp, met, out / "gappa", a.policy)
            names = {v["species"]: v["name"] for v in met.values()}
        if a.policy == "synthesis":
            ensemble = load(HERE / "synthesis.json")
        for row in features(ref, qpath, jp, met):
            predict(row, models)
            if row["observed"] == 451:
                scores = probabilities(row, joint, a.prior)
                row.update(scores)
                if a.policy == "open":
                    row["decision"], row["reported"], row["reason"] = select(
                        row, scores, a.threshold
                    )
                if a.policy == "synthesis":
                    row.update(votes[row["query"]])
                    row["synthesis_score"] = synthesis.score(row, ensemble)
                    if synthesis.accepted(row, ensemble):
                        row.update(
                            decision="species",
                            reported=row["candidate"],
                            reason="synthesis_supported",
                        )
                    elif (
                        row["genus"]
                        and row["total"] >= 0.9998
                        and scores["p_genus"] >= a.threshold
                    ):
                        row.update(
                            decision="genus",
                            reported=row["genus"],
                            reason="only_genus_supported",
                        )
                    else:
                        row.update(
                            decision="defer", reported="", reason="insufficient_support"
                        )
            estimates[row["query"]] = row
    rows = []
    for k in raw:
        d = dict(
            query=k,
            decision="defer",
            reported="",
            reported_species_id="",
            reason="incomplete_coordinates",
            candidate="",
            nearest="",
            genus="",
            p_candidate="",
            p_missing="",
            p_missing_in_genus="",
            p_genus="",
            observed="",
            d1="",
            d2="",
            gap="",
            peak="",
            total="",
            edges="",
            support="",
            genus_support="",
            pendant="",
            distance_score="",
            combined_score="",
            placement_id="",
        )
        if a.policy == "synthesis":
            d.update(
                {key: "" for key in [*synthesis.VOTES, "synthesis_score", "py_missing"]}
            )
        if k in mapping:
            r = estimates[mapping[k]]
            d.update({f: r[f] for f in d if f in r and f != "query"})
            d["placement_id"] = mapping[k]
            if r["observed"] < 451:
                d["distance_score"] = d["combined_score"] = ""
            if d["decision"] == "species" and not re.fullmatch(
                "[A-Z][a-z]+ [a-z][a-z-]+", d["candidate"]
            ):
                d.update(
                    decision="genus" if r["genus_fallback"] else "defer",
                    reported=r["genus_fallback"],
                    reason="provisional_label",
                )
            if a.policy in {"gappa95", "information"}:
                taxon = votes[mapping[k]][a.policy]
                label = names.get(taxon, "")
                if re.fullmatch("[A-Z][a-z]+ [a-z][a-z-]+", label):
                    d.update(
                        decision="species",
                        reported=label,
                        reported_species_id=taxon,
                        reason=a.policy + "_supported",
                    )
                else:
                    d.update(
                        decision="defer",
                        reported="",
                        reason="provisional_label" if taxon else "insufficient_support",
                    )
            elif d["decision"] == "species":
                d["reported_species_id"] = d["nearest"]
        rows.append(d)
    save(out / "calls.tsv", rows)
    manifest = dict(
        policy=a.policy,
        prior=a.prior,
        threshold=a.threshold,
        assets={
            k: sha(HERE / k)
            for k in [
                "labels.json",
                "models.json",
                "decision.json",
                "engine.py",
                "decision.py",
                "place.py",
                "design.py",
                "synthesis.py",
                "synthesis.json",
                "comparators.py",
                "information.py",
                "novelty.py",
            ]
        },
        min_observed=a.min_observed,
        layout=a.layout,
        query_sha256=sha(a.query),
        ref_sha256=sha(ref),
        tree_sha256=sha(tree),
        inputs=len(raw),
        mapped=len(chosen),
        unique=len(representatives),
        counts=dict(Counter(r["decision"] for r in rows)),
        calls_sha256=sha(out / "calls.tsv"),
        threads=a.threads,
    )
    (out / "run.json").write_text(json.dumps(manifest, indent=2))
    print(json.dumps(manifest["counts"]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo", type=P, required=True, help="v0.2.2 VecTreeID checkout")
    p.add_argument(
        "--query", type=P, required=True, help="FASTA file of unique queries"
    )
    p.add_argument("--out", type=P, required=True, help="New directory")
    p.add_argument(
        "--layout",
        choices=["aligned", "ends", "fragments"],
        required=True,
        help="641 aligned columns, 451 homologous end bases, or unaligned ASVs",
    )
    p.add_argument("--threads", type=int, default=2)
    p.add_argument(
        "--min-observed",
        type=int,
        choices=range(440, 452),
        default=451,
        help="Use 451 for the benchmark, down to 440 for sensitivity tests",
    )
    p.add_argument(
        "--policy",
        choices=["guard", "open", "synthesis", "information", "gappa95"],
        default="guard",
    )
    p.add_argument(
        "--prior",
        type=float,
        default=0.5,
        help="Assumed missing fraction in the open model, including synthesis genus fallback",
    )
    p.add_argument(
        "--threshold",
        type=float,
        default=0.95,
        help="Open policy minimum support and synthesis genus fallback cutoff",
    )
    process(p.parse_args())

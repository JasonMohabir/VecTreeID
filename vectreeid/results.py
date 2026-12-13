"""Build per-query calls and per-sample output tables."""

import pandas as pd

from .stages import NO_CALL, lcr, taxid
from collections import defaultdict


def asv_assignment(sequences, passed, species, taxonomy, tree):
    summary = pd.DataFrame({"ASVSeq": pd.Series(sequences, dtype=object)})
    summary["PassedArtefactFilter"] = summary.index.isin(passed["query id"])
    summary["PassedSpeciesAssignmentThreshold"] = summary.index.isin(species["query id"])
    scores = ["percent coverage", "percent identity", "evalue"]
    # Retain diagnostic scores for low-confidence queries, but never let a failing
    # hit outrank one that passed both species thresholds for the same query.
    eligible = passed[~passed["query id"].isin(species["query id"])]
    candidates = pd.concat([species, eligible])
    grouped = candidates.groupby(["query id", *scores])["subject id"].agg(list).reset_index()
    best = grouped.sort_values(scores, ascending=[False, False, True]).drop_duplicates("query id").set_index("query id")
    ids = best["subject id"].map(lambda hits: sorted({taxid(hit) for hit in hits}))
    summary["BLAST_TopHit"] = ids
    for col, score in zip(["PercentCoverage", "PercentIdentity", "Evalue"], scores):
        summary["BLAST_Top" + col] = best[score]
    summary["BLAST_TopHit_LCR"] = ids.map(lambda keys: lcr(keys, taxonomy))
    if tree is not None:
        summary = summary.join(tree.add_prefix("Tree_"))
    return summary.fillna(NO_CALL)


def batch_assignment(records, summary, args, prefix, hit_ids):
    counts = pd.DataFrame(records, columns=["batch_name", "asv_ix", "ASV_ReadCount"])
    counts["ASV_ReadCount"] = counts.ASV_ReadCount.astype("int64")
    by_sample = counts.groupby("batch_name", sort=False)
    seqtab = by_sample[["asv_ix", "ASV_ReadCount"]].agg(list)
    seqtab.columns = ["ASV_ID", "Read_Count"]
    seqtab.rename_axis("Batch_Name").to_csv(f"{prefix}.seqtab.summary.tsv", sep="\t")
    counts["percent_reads"] = (counts.ASV_ReadCount / by_sample.ASV_ReadCount.transform("sum"))
    counts = counts[counts.percent_reads > args.min_abundance_assignment]
    ranks = counts.groupby("batch_name").ASV_ReadCount.rank(method="first", ascending=False)
    batch = counts[ranks <= args.max_haplotypes_per_sample].copy()
    batch = batch.assign(rank_in_sample=ranks, order=pd.factorize(batch.batch_name)[0])
    batch = batch.sort_values(["order", "rank_in_sample"]).drop(columns=["order", "rank_in_sample"])
    for col in ["PassedArtefactFilter", "PassedSpeciesAssignmentThreshold"]:
        batch[col] = batch.asv_ix.map(summary[col])
    batch["BLASTAssignment_TopHit"] = batch.asv_ix.map(summary.BLAST_TopHit_LCR)
    if args.blast_only:
        batch["TaxonomyAssignment"] = batch.BLASTAssignment_TopHit.where(
            batch.PassedSpeciesAssignmentThreshold, "Failed Species Threshold")
    else:
        batch["TreeAssignment_Placements"] = batch.asv_ix.map(summary.Tree_EPA_LCR)
        batch["TaxonomyAssignment"] = batch.TreeAssignment_Placements
    batch["TaxonomyAssignment"] = batch.TaxonomyAssignment.where(
        batch.PassedArtefactFilter, "Failed Artefact Filter")
    batch["status"] = [call_status(row, hit_ids) for row in batch.itertuples()]
    for i, key in enumerate(("taxon_id", "taxon_name", "taxon_rank")):
        batch[key] = [call[i] if isinstance(call, tuple) else "" for call in batch.TaxonomyAssignment]
    return batch.reset_index(drop=True)


def call_status(row, hit_ids):
    if row.asv_ix not in hit_ids:
        return "no_hit"
    if not row.PassedArtefactFilter:
        return "artefact_filter"
    if row.TaxonomyAssignment == "Failed Species Threshold":
        return "species_filter"
    if row.TaxonomyAssignment == NO_CALL:
        return "no_shared_lineage"
    if row.TaxonomyAssignment == "No taxonomy dictionary match":
        return "missing_lineage"
    return "assigned"


LABELS = {
    "no_reads": "No reads",
    "no_eligible_asvs": "No ASVs passed length and bimera checks",
    "sample_read_filter": "Below sample read cutoff",
    "asv_read_filter": "Below ASV read cutoff",
    "abundance_filter": "Below abundance cutoff",
    "no_hit": "No BLAST hit",
    "artefact_filter": "Failed artefact filter",
    "species_filter": "Failed species threshold",
    "no_shared_lineage": "No shared lineage",
    "missing_lineage": "Missing taxonomy entry",
    "assigned": "Assigned",
    "partial": "Partly assigned",
    "unassigned": "Multiple exclusion reasons",
}

SAMPLE_FIELDS = ["sample_id", "status", "input_reads", "retained_reads", "reported_asvs",
                 "assigned_asvs", "top_asv", "top_status", "taxon_id", "taxon_name", "taxon_rank"]


def sample_results(samples, batch):
    """Keep every original sample, even when no ASV reaches the batch table."""
    groups = defaultdict(list)
    for row in batch.itertuples():
        groups[row.batch_name].append(row)
    for sample in samples:
        rows = groups[sample["sample_id"]]
        assigned = sum(r.status == "assigned" for r in rows)
        status = sample["status"]
        if rows:
            if len({r.status for r in rows}) == 1:
                status = rows[0].status
            else:
                status = "partial" if assigned else "unassigned"
        elif status == "retained":
            status = "abundance_filter"
        top = rows[0] if rows else None
        yield dict(sample, status=status, reported_asvs=len(rows), assigned_asvs=assigned,
                   top_asv=top.asv_ix if top else "", top_status=top.status if top else "",
                   taxon_id=top.taxon_id if top else "", taxon_name=top.taxon_name if top else "",
                   taxon_rank=top.taxon_rank if top else "")

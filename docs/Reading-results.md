# Reading results

**Start with the sample ID.** Open the [expected sample table](../examples/ITS2/expected.samples.tsv) or the [demo](Getting-started.md) report at `results/demo/demo_ITS2.report.html`. Find S01. Each row summarizes a sample. An **amplicon sequence variant** (ASV) is a distinct sequence inferred from reads of the same marker. Many reads can support one ASV.

| Question | S01 in the report | Interpretation |
| --- | --- | --- |
| How many reads passed the initial filters? | Input reads **820**, retained **820** | All 820 reads passed. |
| How many sequences received a label? | ASVs **1 / 1** | Read this as **assigned / reported**. VecTreeID reported one ASV and assigned it a name. |
| How specific is the name? | *Anopheles minimus*, rank `species`, ID `112268` | The leading sequence matched a species entry in the reference catalog. |

**What does 62.5% mean?** Five of eight samples received at least one label. That percentage measures how often the demo returned a name. To measure how often the name is correct, we would need independent specimens with known identities. The demo queries come from the catalog itself.

## Trace the evidence

The demo files in `results/demo/` start with `demo_ITS2`. Each TSV file is a table with tabs between columns. Use the sample ID to find the ASV ID, then use the ASV ID to find the reference match.

| File suffix | What to find | What it tells you |
| --- | --- | --- |
| `.samples.tsv` | `sample_id` = `S01` | Each input ID has a row, including samples without a label. For S01, `status` is `assigned`. |
| `.batch_assignment.results.tsv` | `batch_name` = `S01` | Each reported ASV has a row for this sample. Copy its ID from `asv_ix`. Here it is `ASV_ITS2_demo_1`. |
| `.asv_assignment.results.tsv` | `ASV_ITS2_demo_1` in the first column | The best sequence matches in `BLAST_TopHit` point to ID `112268`. Their most specific shared name, in `BLAST_TopHit_LCR`, agrees with the sample row. |

**Can the same sequence appear in more than one sample?** In the default batch table, `ASV_ITS2_demo_1` appears only for S01. In the [two-ASV example](Examples.md#2-follow-a-second-sequence-in-s04) it also appears for S04 and S08. Its share of the reads varies by sample. Its reference label stays the same.

The ITS2 demo uses sequence similarity alone. Runs with **tree placement** have two additional sources of evidence. In `.epa-ng.results.tsv`, find the query ID to see which branches were plausible, the relative support for each and the references that descend from each branch. In `.tree.results.tsv`, `EPA_LCR` gives the most specific name those references share. [Learn to read a placement](Phylogenetic-placement.md).

Keep `.run.json` with the results. It records the settings, input checksums and list of output files.

## What if the best match and the final name differ?

A match measures agreement with one reference. A placement asks which branches of the tree could explain that sequence. In [the published COX1 example](Mosquitoes.md#what-the-culex-result-means), every aligned base matched a reference for *Culex quinquefasciatus*. Several branches remained plausible, so the authors reported the broader *Culex pipiens* complex.

## Three distinctions that matter

* **Label and rank.** An assignment can identify a species, a complex or a broader group. Some groups have no formal rank. Keep `taxon_name`, `taxon_id` and `taxon_rank` together.
* **Sample and leading sequence.** The report total includes any sample with at least one assigned ASV. The taxon columns describe only the most abundant reported ASV. A `partial` sample can therefore count toward the total and still have a blank name if only its second ASV received a label. Check `assigned_asvs` and the batch rows.
* **Reads and organisms.** The batch column `percent_reads` stores a fraction. In the two-ASV example, S04’s second ASV accounts for 145 of 647 retained reads, about 0.224 or 22.4%. A read fraction alone cannot tell you how many organisms were present. FASTA records have no measured read totals.

## When a report is empty

Check the command's exit status first. If it succeeded, inspect `status` in the sample table and the counts in `.asv.summary.txt` to see where records dropped out. A successful run can yield zero assignments. If it failed, earlier results may still be in the folder. Check the run record or use a fresh output directory.

[Status definitions](guide.md#sample-outcomes) · [Why a match can be ambiguous](Mosquitoes.md) · [Troubleshooting](guide.md#troubleshooting)

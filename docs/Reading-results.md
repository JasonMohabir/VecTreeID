# Reading results

Start with one row in `*.samples.tsv`. In the [example table](../examples/ITS2/expected.samples.tsv), S01 has 820 input reads, 820 retained reads and one reported ASV. The leading assignment is *Anopheles minimus*, rank `species`, taxon ID `112268`. Because the demo uses a reference sequence as its own query, this is a check on file handling and lookup.

## Trace the evidence

| Question | File suffix | What to read |
| --- | --- | --- |
| Did every sample survive? | `.samples.tsv` | All input IDs are present. Compare `status`, `input_reads` and `retained_reads`. |
| Which sequences were reported? | `.batch_assignment.results.tsv` | Match `batch_name` to the sample ID. Each `asv_ix` has a read count, fraction and outcome. |
| What was the best match? | `.asv_assignment.results.tsv` | Look up the ASV ID. Compare `BLAST_TopHit` and its shared lineage with the final call. |
| Which branches were plausible? | `.epa-ng.results.tsv` | In tree runs, find the query ID, edge numbers, likelihood weights and descendant tips. |
| Which label did the tree support? | `.tree.results.tsv` | Read `EPA_LCR` with the placement leaves. Compare it with the similarity result. |
| Can I audit this run? | `.run.json` | Keep the recorded settings, input checksums and output list with the results. |

**Try it.** Search for `ASV_ITS2_demo_1` in the demo batch table. With the default settings it appears for S01. In the [two-ASV example](Examples.md) the same ASV also appears in S04 and S08. Its reference label stays the same while its share of each sample changes.

## What if the best match and the final name differ?

Compare the rank as well as the name. In [the published COX1 example](Mosquitoes.md#what-the-culex-result-means), every aligned base matched a reference for *Culex quinquefasciatus*, but placement supported the *Culex pipiens* complex. The match describes the fragment. The reported name reflects the uncertainty across branches. The ITS2 demo uses similarity alone.

## Three distinctions that matter

* **Label and rank.** `assigned` can mean a species, a complex or a higher taxon. Keep `taxon_name`, `taxon_id` and `taxon_rank` together. A lineage entry can also have no formal rank.
* **Sample and leading sequence.** `assigned_asvs` counts all labeled ASVs. The sample's taxon fields describe the leading ASV. A `partial` sample may have an unlabeled leading sequence and a labeled second sequence.
* **Fraction and abundance.** The batch column `percent_reads` stores a fraction. A value of 0.224 represents 22.4% of retained reads. Read fractions alone do not establish numbers of organisms. FASTA queries have no measured read totals.

## When a report is empty

First check the command's exit status. A successful run can have no assignments. Inspect the sample statuses and `.asv.summary.txt` to see where records dropped out. A failed rerun can leave older results in place. Check the run record or use a fresh output directory.

[Status definitions](guide.md#sample-outcomes) · [Why a match can be ambiguous](Mosquitoes.md) · [Troubleshooting](guide.md#troubleshooting)

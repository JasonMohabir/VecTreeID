# VecTreeID

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="brand/vectreeid-dark.png">
  <img alt="VecTreeID" src="brand/vectreeid.png" width="300">
</picture>

**[Download v0.2.2](https://github.com/JasonMohabir/VecTreeID/releases/download/v0.2.2/VecTreeID-0.2.2.zip)** · [Installation](Getting-started.md) · [Input formats](guide.md#input-contract) · [Troubleshooting](guide.md#troubleshooting)

## Find your results

Open the HTML report in a browser or use the TSV files for analysis. Keep the files together so the links in the report work offline.

| File | What to look for |
| --- | --- |
| `*.report.html` | Search by sample ID and check the assignment or exclusion reason. |
| `*.samples.tsv` | One row per input ID. Read the leading sequence's `taxon_name` and `taxon_rank` together. |
| `*.batch_assignment.results.tsv` | All reported sequence variants for each sample. |
| `*.asv_assignment.results.tsv` | Reference matches for each sequence variant. |

[View the demo report](report.png) · [Sample table](../examples/ITS2/expected.samples.tsv) · [Trace an assignment](Reading-results.md) · [Status codes](guide.md#sample-outcomes)

## Run a sample

After [installation](Getting-started.md#install-once), run `python -m vectreeid --demo` in the VecTreeID folder. Open `results/demo/demo_ITS2.report.html`. Five of eight fictional samples receive a name. The remaining rows show a failed read cutoff, no eligible sequence variants and no reads.

For your own data, choose one marker per run. Use `python -m vectreeid queries.fa --amplicon ITS2` for an ITS2 FASTA file or `python -m vectreeid data/COX1` for a COX1 DADA2 folder.

[More examples](Examples.md) · [Field results](Field-results.md) · [Experimental COX1 results](https://github.com/JasonMohabir/VecTreeID/tree/research/open-set-placement/research) · [Citation](Study-notes.md#how-to-cite)

<details>
<summary>Why a perfect match can leave a species unresolved</summary>

Two species can share every base in the measured fragment. In this illustration the differences lie outside the sample. Check the reported rank before interpreting an identification as a species.

![Two fictional references match all eight observed bases and differ outside the fragment.](fragment.gif)

[Read length](Amplicon-information.md) · [Information limits](Information-limits.md) · [Genomic equity](Genomic-equity.md) · [Mosquito example](Mosquitoes.md)

</details>

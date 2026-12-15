<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/brand/vectreeid-dark.png">
  <img alt="VecTreeID" src="docs/brand/vectreeid.png" width="300">
</picture>

Identify mosquitoes and other flies from **COX1** or **ITS2** sequences. Give VecTreeID a FASTA file or DADA2 folder and get an offline HTML report and tab-separated results.

**[Download v0.2.2](https://github.com/JasonMohabir/VecTreeID/releases/download/v0.2.2/VecTreeID-0.2.2.zip)** · [View a report](docs/report.png) · [Sample table](examples/ITS2/expected.samples.tsv) · [User guide](docs/Home.md)

## How this differs from the published study

| Version | What you get |
| --- | --- |
| [Lima-Cordón et al. (2025)](https://doi.org/10.1111/1755-0998.14088) | The published pipeline used BLAST for sequence matching and EPA-ng for COX1 tree placement. The [original script](https://github.com/broadinstitute/VecTreeID/tree/b95c0bb698cd8af3980c3e9c9b62ada182c49173) reported the most specific name shared by the references under the retained placements. |
| **[This release · v0.2.2](docs/guide.md#what-changed)** | Keeps the original reference files and runs one marker at a time. Adds FASTA input, input checks and a searchable report that includes unassigned samples. Fixes COX1 tree parsing and ITS2 reference IDs. |
| [Research branch only](https://github.com/JasonMohabir/VecTreeID/tree/research/open-set-placement/research) | Expands COX1 coverage from 223 to 432 mosquito species. Gappa adds up placement support for each species. If the expanded library yields no species call, the fallback checks the original library. |

**The percentages answer different questions.** In the [field study](docs/Study-notes.md#which-counts-are-used-here), 1,966 of 1,986 mosquitoes (**99.0%**) received a name at any taxonomic level, including a species complex. In the separate [COX1 benchmark](https://github.com/JasonMohabir/VecTreeID/blob/research/open-set-placement/research/validation/report/combined.tsv), the experimental fallback named a species for 774 of 1,144 records (**67.66% coverage**). Of those calls, 737 matched the submitted species (**95.22% precision**).

## Example results

The ITS2 demo reports all eight samples. Five receive a name. Three show why no name was assigned.

| Sample | Input reads | Result |
| --- | ---: | --- |
| S01 | 820 | *Anopheles minimus* · species |
| S05 | 38 | Below the read cutoff |
| S06 | 384 | No eligible sequence variants |
| S07 | 0 | No reads |

## Quick start

Extract the ZIP and open the `VecTreeID` folder in a macOS or Linux terminal with [Conda](docs/Getting-started.md) installed.

```sh
conda env create -f TaxonomyAssignmentPipeline.yml
conda activate VecTreeID
python -m vectreeid --demo
```

Open `results/demo/demo_ITS2.report.html`. The demo uses fictional counts.

For your own data, choose one command based on your [input format](docs/guide.md#input-contract).

```sh
python -m vectreeid queries.fa --amplicon ITS2   # FASTA file
python -m vectreeid data/COX1                   # DADA2 folder
```

Start with `*.samples.tsv`. Read `taxon_name` and `taxon_rank` together. A result can identify a genus or species complex when the sequence fits several species.

[Read results](docs/Reading-results.md) · [Troubleshooting](docs/guide.md#troubleshooting) · [Field study](docs/Field-results.md)

[VecTreeID v0.2.2](https://github.com/JasonMohabir/VecTreeID/releases/tag/v0.2.2) · Jason T. Mohabir, Neafsey Lab · [Cite](docs/Study-notes.md#how-to-cite)

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/brand/vectreeid-dark.png">
  <img alt="VecTreeID" src="docs/brand/vectreeid.png" width="300">
</picture>

Identify mosquitoes and other flies from **COX1** or **ITS2** sequences. Give VecTreeID a FASTA file or DADA2 folder and get an offline HTML report and tab-separated results.

**[Download v0.2.2](https://github.com/JasonMohabir/VecTreeID/releases/download/v0.2.2/VecTreeID-0.2.2.zip)** · [View a report](docs/report.png) · [Sample table](examples/ITS2/expected.samples.tsv) · [User guide](docs/Home.md)

## How this branch differs from the published study

| Version | How it assigns a name |
| --- | --- |
| [Published VecTreeID (2025)](https://doi.org/10.1111/1755-0998.14088) | The study already used BLAST and EPA-ng. For COX1, the [original script](https://github.com/broadinstitute/VecTreeID/tree/b95c0bb698cd8af3980c3e9c9b62ada182c49173) reported the most specific name shared by the references under the retained placements. |
| [v0.2.2 download](docs/guide.md#what-changed) | Keeps the original reference files and runs one marker at a time. Adds FASTA input, input checks and a searchable report. Fixes COX1 tree parsing and ITS2 reference IDs. |
| **This experimental branch** | Adds 400 COX1 references, increasing mosquito species coverage from **223 to 432**. After EPA-ng placement, Gappa sums support by species. The fallback tries the original library if the expanded library yields no species call. |

## Experimental COX1 results

Across 1,144 records, the fallback matched **42 more submitted species IDs** than Gappa using the original library alone. Both had 37 disagreements. All 42 gains came from the first of two panels. The comparison uses Gappa for both libraries, so it does not measure improvement over the published pipeline or v0.2.2.

| Experimental method | Matches / calls | Precision | Coverage |
| --- | ---: | ---: | ---: |
| Gappa, original library | 695 / 732 | 94.95% | 63.99% |
| Gappa, expanded library | 714 / 751 | 95.07% | 65.65% |
| Information-weighted, expanded library | 425 / 464 | 91.59% | 40.56% |
| **Expanded Gappa with original fallback** | **737 / 774** | **95.22%** | **67.66%** |

The [paper’s 99.0%](docs/Study-notes.md#which-counts-are-used-here) counts field mosquitoes assigned at **any taxonomic level**, including a species complex. Here, **coverage** counts records receiving a species call. **Precision** measures agreement with submitted IDs among those calls. [See the benchmark and limitations](https://github.com/JasonMohabir/VecTreeID/tree/research/open-set-placement/research).

## Run the released tool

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

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/brand/vectreeid-dark.png">
  <img alt="VecTreeID" src="docs/brand/vectreeid.png" width="300">
</picture>

Identify mosquitoes and other flies from **COX1** or **ITS2** sequences. Give VecTreeID a FASTA file or DADA2 folder and get an offline HTML report and tab-separated results.

**[Download v0.2.2](https://github.com/JasonMohabir/VecTreeID/releases/download/v0.2.2/VecTreeID-0.2.2.zip)** · [View a report](docs/report.png) · [Sample table](examples/ITS2/expected.samples.tsv) · [User guide](docs/Home.md)

## COX1 results

The experimental library covers **432 mosquito species**, up from 223. In a comparison of 1,144 records, the fallback method returned 42 additional matching species names with the same 37 disagreements.

| Experimental method | Matches / calls | Precision | Coverage |
| --- | ---: | ---: | ---: |
| Gappa, original library | 695 / 732 | 94.95% | 63.99% |
| Gappa, expanded library | 714 / 751 | 95.07% | 65.65% |
| Information-weighted, expanded library | 425 / 464 | 91.59% | 40.56% |
| **Expanded Gappa with original fallback** | **737 / 774** | **95.22%** | **67.66%** |

These [benchmark results](https://github.com/JasonMohabir/VecTreeID/tree/research/open-set-placement/research) measure agreement with submitted species IDs. The experimental methods are separate from the v0.2.2 download.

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

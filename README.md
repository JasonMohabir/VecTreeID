<p align="center">
  <picture>
    <source media="(min-width: 560px)" srcset="docs/readme/masthead.svg">
    <source media="(prefers-color-scheme: dark)" srcset="docs/brand/vectreeid-dark.png">
    <img src="docs/brand/vectreeid.png" width="100%" alt="VecTreeID">
  </picture>
</p>

<p align="center">
  <strong>Identify mosquitoes and other flies with COX1 or ITS2.</strong><br>
  Get a searchable offline report and TSV tables from FASTA or DADA2 files.
</p>

<p align="center">
  <a href="https://github.com/JasonMohabir/VecTreeID/releases/download/v0.2.2/VecTreeID-0.2.2.zip"><img src="docs/readme/download.svg" height="42" alt="Download VecTreeID v0.2.2 ZIP"></a>&nbsp;&nbsp;<a href="#quick-start"><img src="docs/readme/start.svg" height="42" alt="Quick start"></a>&nbsp;
  <a href="docs/report.png"><img src="docs/readme/report.svg" height="42" alt="View the demo report"></a>&nbsp;&nbsp;<a href="docs/Home.md"><img src="docs/readme/guide.svg" height="42" alt="User guide"></a>
</p>

## Inside the report

<p align="center">
<a href="examples/ITS2/expected.samples.tsv">
  <picture>
    <source media="(max-width: 639px)" srcset="docs/readme/demo-small.svg">
    <img src="docs/readme/demo.svg" width="100%" alt="ITS2 demo. S01 through S04 and S08 received a name. S05, S06 and S07 remained in the report with a reason. Open the sample table.">
  </picture>
</a>
</p>

In the fictional demo, **S01** matched *Anopheles minimus*. **S05** fell below the read cutoff, **S06** had no eligible sequence variants, and **S07** had no reads.

<details>
<summary><strong>Preview the searchable report</strong></summary>

![The offline report filters the eight demo samples by name and outcome.](docs/report.gif)

[Still image](docs/report.png) · [Sample table](examples/ITS2/expected.samples.tsv) · [How to read a result](docs/Reading-results.md)

</details>

## Quick start

Extract the [v0.2.2 ZIP](https://github.com/JasonMohabir/VecTreeID/releases/download/v0.2.2/VecTreeID-0.2.2.zip) and open the `VecTreeID` folder in a macOS or Linux terminal with [Conda](docs/Getting-started.md) installed.

```sh
conda env create -f TaxonomyAssignmentPipeline.yml
conda activate VecTreeID
python -m vectreeid --demo
```

Open `results/demo/demo_ITS2.report.html` in your browser.

<details>
<summary><strong>Run your own data</strong> · FASTA or DADA2</summary>

Choose one marker per run. Replace the example path with your own file or directory.

```sh
python -m vectreeid queries.fa --amplicon ITS2   # FASTA file
python -m vectreeid data/COX1                   # DADA2 folder
```

A DADA2 folder needs `ASVBimeras.txt` and a count table such as `COX1_seqtab.tsv`. Add `--check` to validate the inputs before running. In `*.samples.tsv`, read `taxon_name` and `taxon_rank` together. Some sequences support a genus or species complex.

[Input formats](docs/guide.md#input-contract) · [Examples](docs/Examples.md) · [Troubleshooting](docs/guide.md#troubleshooting)

</details>

## What changed since publication?

| Version | How it works |
| --- | --- |
| [**2025 study**](https://doi.org/10.1111/1755-0998.14088) | Lima-Cordón et al. used BLAST for sequence matching and EPA-ng for COX1 placement. The [original script](https://github.com/broadinstitute/VecTreeID/tree/b95c0bb698cd8af3980c3e9c9b62ada182c49173) reported the most specific name shared by the references below the selected branches. |
| [**v0.2.2**](docs/guide.md#what-changed) | Keeps the original references. Adds FASTA input, input checks and searchable reports. Fixes COX1 tree parsing and ITS2 reference IDs. |
| [**Research**](https://github.com/JasonMohabir/VecTreeID/tree/research/open-set-placement#readme) | The experimental library expands COX1 coverage from **223 to 432 mosquito species**. Gappa sums support by species. If the expanded library yields no call, the fallback checks the original library. |

In the [field study](docs/Study-notes.md#which-counts-are-used-here), **99.0%** of mosquitoes (1,966 of 1,986) received a name at any taxonomic level, including a species complex.

The [experimental COX1 benchmark](https://github.com/JasonMohabir/VecTreeID/tree/research/open-set-placement/research) measured species calls on different records. The fallback named 774 of 1,144 records (**67.66% coverage**). Of those calls, 737 matched the submitted species (**95.22% precision**).

---

<p align="center">
  <strong>VecTreeID</strong> &nbsp;·&nbsp; Jason T. Mohabir &nbsp;·&nbsp; Neafsey Lab<br>
  <a href="https://github.com/JasonMohabir/VecTreeID/releases/tag/v0.2.2">Release</a> &nbsp;·&nbsp;
  <a href="docs/Field-results.md">Field study</a> &nbsp;·&nbsp;
  <a href="https://doi.org/10.1111/1755-0998.14088">Paper</a> &nbsp;·&nbsp;
  <a href="docs/Study-notes.md#how-to-cite">Cite</a>
</p>

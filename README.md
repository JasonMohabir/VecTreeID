<p align="center">
  <picture>
    <source media="(min-width: 560px)" srcset="docs/readme/masthead.svg">
    <source media="(prefers-color-scheme: dark)" srcset="docs/brand/vectreeid-dark.png">
    <img src="docs/brand/vectreeid.png" width="100%" alt="VecTreeID">
  </picture>
</p>

<p align="center">
  <strong>Experimental COX1 results · 1,144 records across 108 mosquito species</strong><br>
  The download below runs v0.2.2. The experimental classifiers are separate.
</p>

<p align="center">
  <a href="https://github.com/JasonMohabir/VecTreeID/releases/download/v0.2.2/VecTreeID-0.2.2.zip"><img src="docs/readme/download.svg" height="42" alt="Download VecTreeID v0.2.2 ZIP"></a>&nbsp;&nbsp;<a href="#quick-start"><img src="docs/readme/start.svg" height="42" alt="Quick start"></a>&nbsp;
  <a href="docs/report.png"><img src="docs/readme/report.svg" height="42" alt="View the demo report"></a>&nbsp;&nbsp;<a href="docs/Home.md"><img src="docs/readme/guide.svg" height="42" alt="User guide"></a>
</p>

## What the classifier returned

<p align="center">
  <a href="https://github.com/JasonMohabir/VecTreeID/blob/research/open-set-placement/research/validation/report/combined.tsv">
    <picture>
      <source media="(max-width: 639px)" srcset="docs/readme/benchmark-small.svg">
      <img src="docs/readme/benchmark.svg" width="100%" alt="Experimental Gappa fallback. 737 species calls matched the submitted IDs, 37 disagreed and 370 records received no species call. View the full results table.">
    </picture>
  </a>
</p>

The fallback named a species for **774 of 1,144 records**. Of those calls, **737 matched the submitted species**. That’s **42 more matches** than Gappa on the original library alone. Both methods had 37 disagreements. All 42 gains came from the first of two panels.

| Method | Precision | Coverage |
| --- | ---: | ---: |
| Gappa, original library | 94.95%<br>695/732 | 63.99%<br>732/1,144 |
| Gappa, expanded library | 95.07%<br>714/751 | 65.65%<br>751/1,144 |
| Information-weighted, expanded library | 91.59%<br>425/464 | 40.56%<br>464/1,144 |
| **Expanded Gappa with original fallback** | **95.22%**<br>737/774 | **67.66%**<br>774/1,144 |

[Benchmark summary](https://github.com/JasonMohabir/VecTreeID/tree/research/open-set-placement/research) · [All scores](https://github.com/JasonMohabir/VecTreeID/blob/research/open-set-placement/research/validation/report/combined.tsv) · [Species coverage](https://github.com/JasonMohabir/VecTreeID/blob/research/open-set-placement/research/validation/report/support.tsv)

## What changed since publication?

| Version | How it works |
| --- | --- |
| [**2025 study**](https://doi.org/10.1111/1755-0998.14088) | Lima-Cordón et al. used BLAST for sequence matching and EPA-ng for COX1 placement. The [original script](https://github.com/broadinstitute/VecTreeID/tree/b95c0bb698cd8af3980c3e9c9b62ada182c49173) reported the most specific name shared by the references below the selected branches. |
| [**v0.2.2**](docs/guide.md#what-changed) | Keeps the original references. Adds FASTA input, input checks and searchable reports. Fixes COX1 tree parsing and ITS2 reference IDs. |
| [**Research**](https://github.com/JasonMohabir/VecTreeID/tree/research/open-set-placement/research) | Adding 400 COX1 references expands coverage from **223 to 432 mosquito species**. After EPA-ng placement, Gappa sums support by species. If the expanded library yields no call, the fallback checks the original library. |

The [paper’s 99.0%](docs/Study-notes.md#which-counts-are-used-here) measures how many field mosquitoes received a name at any taxonomic level. Here, **coverage** is the share of records with a species call. **Precision** is the share of calls matching submitted species IDs. The baseline is Gappa on the original library. The study pipeline and v0.2.2 were outside this comparison.

<details>
<summary><strong>What limits the 99% claim?</strong></summary>

A retrospective review rule reached 99.73% precision, but the list included records that helped define the rule. Holding out each source lowered precision to 98.78%. Grouping four related series together lowered it to 95.18%. These data leave field precision uncertain.

[Source checks](https://github.com/JasonMohabir/VecTreeID/blob/research/open-set-placement/research/validation/report/stress.tsv) · [Full analysis](https://github.com/JasonMohabir/VecTreeID/tree/research/open-set-placement/research/validation)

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

---

<p align="center">
  <strong>VecTreeID</strong> &nbsp;·&nbsp; Jason T. Mohabir &nbsp;·&nbsp; Neafsey Lab<br>
  <a href="https://github.com/JasonMohabir/VecTreeID/releases/tag/v0.2.2">Release</a> &nbsp;·&nbsp;
  <a href="docs/Field-results.md">Field study</a> &nbsp;·&nbsp;
  <a href="https://doi.org/10.1111/1755-0998.14088">Paper</a> &nbsp;·&nbsp;
  <a href="docs/Study-notes.md#how-to-cite">Cite</a>
</p>

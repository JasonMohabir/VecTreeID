<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/brand/vectreeid-dark.png">
  <img alt="VecTreeID" src="docs/brand/vectreeid.png" width="365">
</picture>

**Taxonomic assignment from DNA amplicons**<br>
Developed for Neafsey Lab by **Jason T. Mohabir**

[Download v0.2.2 (.zip)](https://github.com/JasonMohabir/VecTreeID/releases/download/v0.2.2/VecTreeID-0.2.2.zip) · [Quick start](docs/Getting-started.md) · [Field guide](https://github.com/JasonMohabir/VecTreeID/wiki) · [Paper](https://doi.org/10.1111/1755-0998.14088) · [Cite](docs/Study-notes.md#how-to-cite)

VecTreeID identifies mosquitoes and other flies from sequences in DADA2 tables or FASTA files. It uses **phylogenetic placement for COX1** and **sequence similarity for ITS2**, one marker per run. The offline report keeps every sample ID and explains missing assignments.

## 100% identity. Which species?

A **100% match** means every aligned base agrees. The reads from an **amplicon** can miss the sites that distinguish close relatives.

In the field study, a COX1 fragment matched a *Culex quinquefasciatus* reference perfectly. Several branches still fit, so the authors reported **the *Culex pipiens* complex**.

![Four COX1 references. The diamond highlights the perfect match to Culex quinquefasciatus. The tree supported the Culex pipiens complex.](docs/culex-tree.png)

*Selected branches adapted from [Lima-Cordón et al. (2025), Fig. 6A](https://doi.org/10.1111/1755-0998.14088) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The illustration is AI-generated.*

[Read the tree](docs/Mosquitoes.md#read-figure-6a-from-right-to-left) · [Compare 150 and 250 bases per read](docs/Amplicon-information.md) · [Explore the math](docs/Information-limits.md)

## Run the eight-sample demo

On macOS or Linux, install [Conda](https://docs.conda.io/projects/conda/en/stable/user-guide/install/index.html). Extract the ZIP or [clone the repository](docs/Getting-started.md#clone-the-repository). Open the folder containing `TaxonomyAssignmentPipeline.yml` in a terminal.

```sh
conda env create -f TaxonomyAssignmentPipeline.yml
conda activate VecTreeID
python -m vectreeid --demo --check
python -m vectreeid --demo
```

Open `results/demo/demo_ITS2.report.html` in a browser. The demo uses fictional counts. Five of eight samples receive a label. Search for `S05` to see why its 38 reads fell below the cutoff.

![Offline demo report showing all eight samples, the exclusion reason for S05 and the five assigned samples](docs/report.gif)

[Still image](docs/report.png) · [Examples](docs/Examples.md) · [Expected sample table](examples/ITS2/expected.samples.tsv) · [Troubleshooting](docs/guide.md#troubleshooting)

## Use your own data

Replace the example paths with your files. A DADA2 folder needs `ASVBimeras.txt` and a count table such as `COX1_seqtab.tsv`. For FASTA, name the marker explicitly.

```sh
python -m vectreeid data/COX1 --check
python -m vectreeid data/COX1
python -m vectreeid queries.fa --amplicon ITS2
```

Start with `*.samples.tsv`. Read `taxon_name` and `taxon_rank` together. The [results guide](docs/Reading-results.md) explains how to trace an assignment to the supporting evidence.

## Explore the field study

The [illustrated field guide](docs/Home.md) covers the paper’s wider survey, including the blood-meal and plant markers. The downloadable extension bundles COX1 and ITS2.

| Question | Guide |
| --- | --- |
| Where did the samples come from? | [Sampling map and mosquito tree](docs/Biogeography.md) |
| When do species share a barcode? | [Species concepts and gene histories](docs/Species-concepts.md) |
| Which animals and plants did the team detect? | [Field results](docs/Field-results.md) · [Blood meals](docs/Cytb-and-16S.md) · [Plant DNA](docs/Plant-DNA.md) |
| What makes genomic surveillance useful to local teams? | [Sequencing technologies and genomic equity](docs/Genomic-equity.md) |

## About the extension

Jason Travis Mohabir and Aina Zurita Martinez developed the [original VecTreeID](https://github.com/broadinstitute/VecTreeID) in the Neafsey Laboratory. Jason T. Mohabir developed this extension. It fixes COX1 tree parsing and ITS2 reference identifiers, bundles the reference sets and adds a searchable report, a sample audit and run checksums.

[Technical reference](docs/guide.md) · [Changes from upstream](docs/guide.md#what-changed) · [Tests](https://github.com/JasonMohabir/VecTreeID/actions/workflows/tests.yml) · [Release notes](https://github.com/JasonMohabir/VecTreeID/releases/tag/v0.2.2)

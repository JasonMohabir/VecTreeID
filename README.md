<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/brand/vectreeid-dark.png">
  <img alt="VecTreeID" src="docs/brand/vectreeid.png" width="365">
</picture>

**Taxonomic assignment from DNA amplicons**<br>
Developed for Neafsey Lab by **Jason T. Mohabir**

[Download v0.2.2 (.zip)](https://github.com/JasonMohabir/VecTreeID/releases/download/v0.2.2/VecTreeID-0.2.2.zip) · [Quick start](docs/Getting-started.md) · [Field guide](https://github.com/JasonMohabir/VecTreeID/wiki) · [Paper](https://doi.org/10.1111/1755-0998.14088) · [Cite](docs/Study-notes.md#how-to-cite)

VecTreeID helps identify mosquitoes and other flies from short stretches of DNA called **barcodes**. Its offline report lists every sample. You can see the assigned name, how specific it is and why some samples received no name.

Start with a DADA2 table or FASTA file for one DNA marker. For **COX1**, VecTreeID asks where the sequence fits on a reference tree. For **ITS2**, it compares the sequence with labeled references. [See how to read either result](docs/Reading-results.md).

> **Research branch** · [Can a placement justify a species name?](https://github.com/JasonMohabir/VecTreeID/tree/research/open-set-placement/research) Compare the released COX1 method with Gappa, distance, word-based and open-set classifiers on two public panels. The study and its commands are separate from the release.

## 100% identity. Which species?

Every aligned base in one mosquito’s COX1 fragment matched a reference named *Culex quinquefasciatus*. Could the researchers name the species?

**Follow the red diamond to the green name below the tree.** The diamond marks the perfect match. Several branches fit the fragment, so the researchers could identify only a group of closely related species. They reported **the *Culex pipiens* complex**.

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

Open `results/demo/demo_ITS2.report.html` in a browser. All eight samples appear, and five receive a name. Compare `S05` (38 reads, below the cutoff) with `S07` (no reads). Both lack a name for different reasons. The demo uses fictional counts.

![Offline demo report showing all eight samples, the exclusion reason for S05 and the five assigned samples](docs/report.gif)

[Still image](docs/report.png) · [Examples](docs/Examples.md) · [Expected sample table](examples/ITS2/expected.samples.tsv) · [Troubleshooting](docs/guide.md#troubleshooting)

## Use your own data

Replace the example paths with your files. A DADA2 folder needs `ASVBimeras.txt` and a count table such as `COX1_seqtab.tsv`. For FASTA, name the marker explicitly.

```sh
python -m vectreeid data/COX1 --check
python -m vectreeid data/COX1
python -m vectreeid queries.fa --amplicon ITS2
```

Start with `*.samples.tsv`. Read `taxon_name` and `taxon_rank` together to see how specific each identification is. The [results guide](docs/Reading-results.md) shows where to find the evidence behind each name.

## Explore the field study

The [illustrated field guide](docs/Home.md) follows the survey in Guyana, Colombia and Venezuela. The paper also reports animal and plant DNA detected with other markers. This extension supports COX1 and ITS2.

| Question | Guide |
| --- | --- |
| Where did the samples come from? | [Sampling map and mosquito tree](docs/Biogeography.md) |
| When do species share a barcode? | [Species concepts and gene histories](docs/Species-concepts.md) |
| Which animals and plants did the team detect? | [Field results](docs/Field-results.md) · [Blood meals](docs/Cytb-and-16S.md) · [Plant DNA](docs/Plant-DNA.md) |
| What makes genomic surveillance useful to local teams? | [Sequencing technologies and genomic equity](docs/Genomic-equity.md) |

## About the extension

Jason Travis Mohabir and Aina Zurita Martinez developed the [original VecTreeID](https://github.com/broadinstitute/VecTreeID) in the Neafsey Laboratory. Jason T. Mohabir developed this extension. It fixes COX1 tree parsing and ITS2 reference identifiers, bundles the reference sets and adds a searchable report, a sample audit and run checksums.

[Technical reference](docs/guide.md) · [Changes from upstream](docs/guide.md#what-changed) · [Tests](https://github.com/JasonMohabir/VecTreeID/actions/workflows/tests.yml) · [Release notes](https://github.com/JasonMohabir/VecTreeID/releases/tag/v0.2.2)

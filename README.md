# VecTreeID

**Extension developed by Jason T. Mohabir**

Assign taxonomic labels to COX1 or ITS2 DNA barcodes from DADA2 tables or FASTA. VecTreeID keeps every sample ID, shows why a sample received no label and saves the evidence behind each assignment.

[Download 0.2.1](https://github.com/JasonMohabir/VecTreeID/releases/download/v0.2.1/VecTreeID-0.2.1.zip) · [Wiki](https://github.com/JasonMohabir/VecTreeID/wiki) · [Examples](docs/Examples.md) · [Reference](docs/guide.md) · [Paper](https://doi.org/10.1111/1755-0998.14088)

## Try the eight-sample demo

You need [Conda](https://docs.conda.io/projects/conda/en/stable/user-guide/install/index.html). Extract the ZIP and open a terminal in the folder containing `TaxonomyAssignmentPipeline.yml`. [Prefer Git?](docs/Getting-started.md#clone-the-repository)

```sh
conda env create -f TaxonomyAssignmentPipeline.yml
conda activate VecTreeID
python -m vectreeid --demo --check
python -m vectreeid --demo
```

Open `results/demo/demo_ITS2.report.html` in a browser. Five samples have labels. Search for `S05` to see why its 38 reads fell below the cutoff.

![Offline demo report showing all eight samples, the exclusion reason for S05 and the five assigned samples](docs/report.gif)

[Static preview](docs/report.png) · [Expected sample table](examples/ITS2/expected.samples.tsv) · [Troubleshooting](docs/guide.md#troubleshooting)

## Use your own data

Replace the example paths with your files. A DADA2 folder needs `ASVBimeras.txt` and a count table such as `COX1_seqtab.tsv`. For FASTA, name the marker explicitly.

```sh
python -m vectreeid data/COX1 --check
python -m vectreeid data/COX1
python -m vectreeid queries.fa --amplicon ITS2
```

Use `*.samples.tsv` for one row per sample. Read `taxon_name` alongside `taxon_rank`. In the [published mosquito study](docs/Mosquitoes.md), even a 100% COX1 match left several species plausible.

[How placement works](docs/Phylogenetic-placement.md) · [Species concepts](docs/Species-concepts.md) · [Illustrated results](docs/Field-results.md) · [Blood meals](docs/Cytb-and-16S.md) · [Plants](docs/Plant-DNA.md)

## About the extension

Jason Travis Mohabir and Aina Zurita Martinez developed the [original VecTreeID](https://github.com/broadinstitute/VecTreeID) in the Neafsey Laboratory. This extension fixes COX1 tree parsing and ITS2 reference identifiers, bundles both reference sets and adds an offline report, sample audit and run checksums.

[Changes from upstream](docs/guide.md#what-changed) · [Tests](https://github.com/JasonMohabir/VecTreeID/actions/workflows/tests.yml) · [Study methods and citation](docs/Study-notes.md)

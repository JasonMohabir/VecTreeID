# VecTreeID

**Extension developed by Jason T. Mohabir**

VecTreeID assigns taxonomic labels to DNA barcodes from DADA2 tables or FASTA files. It uses BLAST for ITS2 and adds tree placement for COX1. The sample table includes every input ID, even when no assignment is possible.

[Download ZIP](https://github.com/JasonMohabir/VecTreeID/archive/refs/heads/fix/cli-and-results.zip) · [User guide](docs/guide.md) · [Report preview](docs/report.png) · [Paper](https://doi.org/10.1111/1755-0998.14088)

## Install

Extract the ZIP and open the project folder, or clone this branch.

```sh
git clone --branch fix/cli-and-results --single-branch https://github.com/JasonMohabir/VecTreeID.git
cd VecTreeID
```

Create the Conda environment and run the included demo.

```sh
conda env create -f TaxonomyAssignmentPipeline.yml
conda activate VecTreeID
python -m vectreeid --demo
```

Open `results/demo/demo_ITS2.report.html`. Five of the eight [example samples](examples/ITS2/README.md) should receive a label.

## Run

A DADA2 folder must contain `ASVBimeras.txt` and a marker-specific count table such as `COX1_seqtab.tsv`. Replace the paths below with your own. Use `--check` to validate inputs without running the analysis.

```sh
python -m vectreeid data/COX1 --check
python -m vectreeid data/COX1
python -m vectreeid data/ITS2
python -m vectreeid queries.fa --amplicon ITS2
```

Results go to `results/<input-name>/` unless you specify `--out`. Open `*.report.html` to review assignments or use `*.samples.tsv` for analysis. Check `taxon_rank` alongside the name. A shared genus may be the most specific label supported.

## About this extension

This branch builds on [Broad Institute VecTreeID](https://github.com/broadinstitute/VecTreeID), originally developed by Jason Travis Mohabir and Aina Zurita Martinez. It fixes COX1 tree parsing and ITS2 header handling, preserves sample IDs, and reports why samples were excluded.

[Changes from upstream](docs/guide.md#what-changed) · [Assignment rules](docs/guide.md#how-a-label-is-chosen) · [Verification](docs/guide.md#verification) · [Troubleshooting](docs/guide.md#troubleshooting)

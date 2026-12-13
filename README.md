# ![VecTreeID · Taxonomic assignment for DNA barcodes](docs/vectreeid.svg)

**Extension developed by Jason T. Mohabir** · [Download ZIP](https://github.com/JasonMohabir/VecTreeID/archive/refs/heads/fix/cli-and-results.zip) · [User guide](docs/guide.md) · [Original study](https://doi.org/10.1111/1755-0998.14088)

Give VecTreeID a DADA2 folder or a FASTA file. It returns a taxonomic label for each supported assignment and accounts for **every input sample**, including those with zero reads or no usable match.

Two species can share a barcode. When equally supported matches have a genus in common, that genus can be the most specific defensible answer. VecTreeID reports the rank alongside the name and taxon ID so a genus call stays distinguishable from a species call.

[Install](#install) · [Try the demo](#try-the-demo) · [Run your data](#run-your-data) · [Interpret results](#interpret-results) · [What changed](#what-changed)

## Install

Use Conda or Mamba in a Unix shell. Clone this extension branch or extract the ZIP and open its top-level directory.

```sh
git clone --branch fix/cli-and-results --single-branch https://github.com/JasonMohabir/VecTreeID.git
cd VecTreeID
```

From that directory, create the environment once.

```sh
conda env create -f TaxonomyAssignmentPipeline.yml
conda activate VecTreeID
```

The environment includes BLAST, MAFFT, EPA-ng and ETE3. The bundled workflow reads the reference archive directly. No lab server, manual indexing or edits to installed Python packages are required.

## Try the demo

```sh
python -m vectreeid --demo
```

Open **`results/demo/demo_ITS2.report.html`** in a browser. Search by sample or taxon, filter by outcome, or download the sample table. The report works offline. Keep the other files beside it for the download links.

![VecTreeID showing five labeled samples and three distinct reasons for exclusion](docs/report.png)

**Expected result** · Five of eight samples receive a label. S05 has too few reads, S06 contains only an excluded sequence, and S07 has no reads. The [demo](examples/ITS2/README.md) uses fictional counts and known reference entries to check the installation. It cannot measure accuracy on independent samples.

## Run your data

Run these commands from the directory containing the `vectreeid/` package. Replace the example paths with yours.

| Input | Command | Default assignment |
| --- | --- | --- |
| DADA2 folder containing `COX1_seqtab.tsv` | `python -m vectreeid data/COX1` | BLAST screening, then tree placement |
| DADA2 folder containing `ITS2_seqtab.tsv` | `python -m vectreeid data/ITS2` | BLAST with shared-lineage resolution |
| FASTA file | `python -m vectreeid queries.fa --amplicon ITS2` | One result per record, without measured read counts |

A DADA2 folder also needs `ASVBimeras.txt`. The first column of the count table holds sample IDs. The remaining headers are sequences. The bimera table must include `sequence` and `bimera` columns. [See the exact file layout](docs/guide.md#input-contract).

**Check before running** by adding `--check`. VecTreeID reads the inputs, reports how many samples and sequences pass the initial filters, and checks required resources without starting the analysis.

```sh
python -m vectreeid data/COX1 --check
python -m vectreeid data/COX1 --name survey01 --out results/survey01 --threads 4
```

The short command infers the marker from a single recognized count table. If several are present, specify `--amplicon`. COX1 and ITS2 use the included references automatically. [Custom references and legacy commands](docs/guide.md#existing-workflows) remain available.

## Interpret results

The command prints the exact paths to the report and sample table. By default, a positional input writes to `results/<input-name>/`. Give each batch a distinct name or output folder.

| Start with | What it answers |
| --- | --- |
| **`*.report.html`** | Which samples received labels, and why did others drop out? |
| **`*.samples.tsv`** | What is the leading assignment for each original sample? Includes separate ID, name, rank, status and read columns. |
| `*.batch_assignment.results.tsv` | Which sequence variants were reported for a sample, and what evidence supported each one? |
| `*.asv_assignment.results.tsv` | Which matches passed the filters for each amplicon sequence variant (ASV)? |
| `*.run.json` | Which settings, input checksums and output files belong to this completed run? |

Read `status` and `taxon_rank` together. **Assigned** means a lineage was resolved at the displayed rank. **No hit** means the search completed without a match. A missing tool or invalid input produces a nonzero exit code. See the [decision rules and status definitions](docs/guide.md#how-a-label-is-chosen).

## What changed

This extension builds on [Broad Institute VecTreeID at b95c0bb](https://github.com/broadinstitute/VecTreeID/tree/b95c0bb698cd8af3980c3e9c9b62ada182c49173), originally developed by Jason Travis Mohabir and Aina Zurita Martinez in the Neafsey Laboratory.

| Area | Original public script | This extension |
| --- | --- | --- |
| First run | Site-specific environment and a manual ETE3 parser replacement | Portable environment file, stock ETE3 and a one-command demo |
| COX1 | Tree parsing could stop after EPA-ng because the taxonomy argument was missing | BLAST and placement share the loaded lineage dictionary |
| ITS2 | A fixed string slice could misread reference IDs | Handles tuple-style, whitespace-truncated and compact headers |
| Inputs | DADA2 tables, with possible loss of sample identifiers | DADA2 or FASTA, preserved IDs and validation of table dimensions and flags |
| Empty runs | Empty data frames could interrupt processing | Valid empty results include headers and a reason for each affected sample |
| Ranking | Rounding could turn unequal counts into a tie | Ranking uses counts and abundance filtering uses the unrounded fraction |
| Review and reuse | Separate result files and a shared placement filename | Searchable report, sample audit, batch-specific placements and checksums |

On the eight-sample demo, repeat runs took a median **0.88 seconds** with the lineage cache, compared with **3.98 seconds** without it on one Apple silicon Mac. The five TSV outputs matched byte for byte. [Benchmark scope and verification](docs/guide.md#verification).

## Reproduce and cite

Record the extension version and Git commit with your results. Cite the [VecTreeID study in *Molecular Ecology Resources*](https://doi.org/10.1111/1755-0998.14088) for the underlying approach and credit **Jason T. Mohabir** for this extension. This branch is maintained separately from the [upstream repository](https://github.com/broadinstitute/VecTreeID).

```sh
python -m vectreeid --version
python -m unittest discover -s tests -v
```

For the full command reference, run `python -m vectreeid --help`. For installation issues, empty results or migration from an earlier script, see the [troubleshooting guide](docs/guide.md#troubleshooting).

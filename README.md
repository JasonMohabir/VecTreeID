# VecTreeID

VecTreeID assigns taxonomic labels to DNA barcodes. It reads a DADA2 count table or a FASTA file and writes per-sequence and per-sample results. The included COX1 workflow combines BLAST with phylogenetic placement. ITS2 uses BLAST alone.

This is a development branch of [Broad Institute VecTreeID](https://github.com/broadinstitute/VecTreeID). The original pipeline was developed by Jason Travis Mohabir and Aina Zurita Martinez in the Neafsey Laboratory. See the [research paper](https://doi.org/10.1111/1755-0998.14088).

## Install and check

Use a fresh Conda environment. The commands below assume a Unix shell. If you downloaded the ZIP, open the extracted directory and start at the third line.

```sh
git clone --branch fix/cli-and-results --single-branch https://github.com/JasonMohabir/VecTreeID.git
cd VecTreeID
conda env create -f TaxonomyAssignmentPipeline.yml
conda activate VecTreeID
python -m unittest discover -s tests -v
```

The tests create temporary, fictional inputs. They exercise the installed BLAST, MAFFT and EPA-ng programs and check the output tables. Look for `OK` at the end. No lab account or network connection is needed after installation. This version reads jplace annotations with standard ETE3. Leave the installed ETE3 files unchanged.

## Run with the included references

Replace the input paths with the directories containing your files. Run each command on one line. The batch name becomes part of the filenames. Use a separate output directory for each run.

**COX1**

```sh
python taxon_assignment.master.py --bundled --amplicon COX1 --name batch01 --dada2_directory data/COX1 --working_directory results/COX1
```

**ITS2**

```sh
python taxon_assignment.master.py --bundled --amplicon ITS2 --name batch01 --dada2_directory data/ITS2 --working_directory results/ITS2
```

The `--bundled` option builds a temporary index from the included reference and reads the lineage dictionary directly from `reference_databases/taxonomy.zip`. It leaves the checkout unchanged. Both the original tuple-style ITS2 headers and compact pipe-separated headers are supported.

### Input files

* In each DADA2 directory, provide `COX1_seqtab.tsv` or `ITS2_seqtab.tsv` and `ASVBimeras.txt`. Both are tab-separated.
* The first column of the count table contains unique sample IDs. The remaining column headings are sequence strings. Counts must be nonnegative integers. The sample heading may be named, blank or omitted by R.
* The bimera file needs `sequence` and `bimera` columns. Use one row per sequence. Accepted flags are TRUE/FALSE, T/F and 1/0.
* For sequences without sample counts, replace `--dada2_directory data/ITS2` with `--input_fasta queries.fa`. Use unique IDs before the first space. Each record is reported separately with a placeholder count of one. These counts carry no abundance information. FASTA mode bypasses the DADA2 filters.

### Read the results

Start with `batch01_COX1.asv.summary.txt` and `batch01_COX1.batch_assignment.results.tsv` or their ITS2 equivalents.

| Output suffix | Contents |
| --- | --- |
| `.asv.summary.txt` | Input and retained counts, excluded samples and any reason for an empty run |
| `.batch_assignment.results.tsv` | Sample ID in `batch_name`, read counts, fraction in `percent_reads`, filter flags and final `TaxonomyAssignment` |
| `.asv_assignment.results.tsv` | One row per retained sequence, including match scores and shared lineage |
| `.seqtab.summary.tsv` | Sequence IDs and counts for each retained sample |
| `.blast.results.tsv` | Aggregated matches before filtering |
| `.tree.results.tsv`, `.epa-ng.results.tsv` | Placement summaries and edge details in tree mode |

A lineage tuple contains the taxon ID, name, rank and depth. A tied match can resolve to a common ancestor. A top BLAST hit alone does not establish a species call. Check the final assignment and filter flags. A missing dictionary entry is reported explicitly.

The original DADA2 defaults require more than 100 reads at both the sequence and sample levels. The minimum length is inclusive and the maximum exclusive. The default ranges are 400–499 for COX1 and 100–499 for ITS2. For the full list of options, run `python taxon_assignment.master.py --help`.

## Existing installations and custom references

The original stage flags remain available. Omit `--bundled` and provide `--taxonomy_dictionary_path` with a trusted lineage dictionary. Use `--run_blast` with `--reference_database` pointing to an indexed database prefix. Use `--blast_only` to skip placement. For a new tree run, include `--run_msa --reference_msa PATH --run_tree --reference_tree PATH`.

With explicit references, omitting a stage flag requests its cached output. Only reuse results with the same inputs, reference version and settings. The script checks query identities when available. It cannot establish the provenance of legacy caches. Placement files now use a batch-specific `.epa_result.jplace` suffix. The older `epa_result.jplace` is accepted when the named file is absent.

## Troubleshooting

* **No sequences passed** — Check the summary against your input lengths, counts and bimera flags. A valid empty run writes tables with headers and exits successfully.
* **No matches** — A completed search with zero hits is reported in the summary. A missing cache or failed external command exits with an error. Discard results from failed runs.
* **Permission denied** — Use a writable output directory and, if necessary, a writable `--temp_dir` without spaces. The bundled references only need read access.
* **Command not found** — Activate the environment and run the tests. If the shell treats a flag as a command, copy the complete single-line example.

The tests check software behavior. A new study still needs independent controls for scientific validation.

© 2024 Broad Institute

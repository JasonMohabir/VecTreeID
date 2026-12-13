# VecTreeID extension guide

[Wiki overview](Home.md) · [Quick start](Getting-started.md) · [Examples](Examples.md) · [Input contract](#input-contract) · [Decision rules](#how-a-label-is-chosen) · [Existing workflows](#existing-workflows) · [Troubleshooting](#troubleshooting)

If you already have a report, start with [sample outcomes](#sample-outcomes). If you are checking a name, see [how a label is chosen](#how-a-label-is-chosen).

## Input contract

VecTreeID takes one marker per run. A **DADA2 table** gives read counts for each sample and sequence. A **FASTA file** gives individual sequences without read counts. An **amplicon sequence variant** (ASV) is a distinct sequence inferred from reads of the same marker.

For DADA2, use one directory per batch and marker. Each directory holds two tab-separated files.

```text
data/
├── COX1/
│   ├── ASVBimeras.txt
│   └── COX1_seqtab.tsv
└── ITS2/
    ├── ASVBimeras.txt
    └── ITS2_seqtab.tsv
```

Compare the [demo count table](../examples/ITS2/ITS2_seqtab.tsv) with the [bimera flags](../examples/ITS2/ASVBimeras.txt). The sequence at the top of each count column also appears in the flag file. A bimera flag marks a possible combination of two parent sequences.

| File | Requirements |
| --- | --- |
| `<marker>_seqtab.tsv` | Each row starts with a unique sample ID. The heading for this column can be named, blank or omitted by R. Each remaining heading is a unique sequence. Each cell under a sequence is a nonnegative whole number of reads. |
| `ASVBimeras.txt` | Include one row for each sequence column. Extra sequences are allowed. The required fields are `sequence` and `bimera`. A flag of `TRUE`, `T` or `1` excludes the sequence. A flag of `FALSE`, `F` or `0` lets it proceed to the other checks. |
| FASTA | Supply `--amplicon`. Use unique identifiers before the first space. Each record must have a nonempty sequence. Multiline sequences are supported. |

FASTA records bypass DADA2 filtering. The sample table leaves read totals blank. For compatibility, the batch table uses a placeholder count of one per record. That value carries no information about abundance.

### Input checks

```sh
python -m vectreeid --demo --check
python -m vectreeid data/ITS2 --check
```

The first command checks the demo. The second checks the ITS2 directory shown above. Both validate the table structure, count the samples and sequences that pass the initial filters, and check for required files, programs and writable directories. Neither runs external tools or evaluates whether a reference suits the research question. If no sequences remain, the check skips unused tools.

## How a label is chosen

VecTreeID first determines which sequences to consider. It then evaluates each sequence against the reference catalog. Finally, it decides which sequences to show for each sample.

**1. Which sequences enter the search?** For DADA2 input, VecTreeID first excludes flagged bimeras and sequences outside the marker's length range. In the remaining table it totals each row (sample) and each column (ASV) independently. Both totals must exceed their respective thresholds. An ASV must also occur in at least one retained sample.

**2. How well does each reference match?** BLAST compares the input sequence, called the query, with reference sequences. *Coverage* asks how much of the query aligns. *Identity* asks how much of the aligned sequence agrees. A match must exceed the initial artefact cutoff on both measures. If at least one match also exceeds both stricter thresholds, VecTreeID sets `PassedSpeciesAssignmentThreshold` to true.

**3. Which name does the evidence support?** The answer depends on the method. A lineage lists the groups a reference belongs to, from broad groups to more specific ones.

* **BLAST only.** VecTreeID ranks matches that pass the stricter thresholds by highest coverage, then highest identity, then lowest E-value. If several matches tie, it reports the most specific name their lineages share. A query that passes only the initial screen keeps its match scores but receives no final label.
* **COX1 with tree placement.** Queries that pass the initial screen proceed to alignment and [placement on the tree](Phylogenetic-placement.md). VecTreeID collects the reference tips descending from each retained branch and reports the most specific name they all share. The BLAST species flag and the check for a single evolutionary group (monophyly) provide extra context. Neither is required for a placement to receive a label.

**4. Which ASVs appear in each sample's results?** VecTreeID divides each ASV's retained count by the sample's total retained count. It applies the abundance cutoff before rounding, then ranks the remaining ASVs by read count. Ties follow the order in the bimera file. The leading ASV can lack a name even if a less abundant ASV has one.

See [the mosquito case study](Mosquitoes.md) for a perfect sequence match that still left several species plausible.

### Defaults inherited from the original script

| Option | Default and interpretation |
| --- | --- |
| `--min_length`, `--max_length` | DADA2 only. COX1 includes 400–499 bases and ITS2 includes 100–499. The upper bound is exclusive. |
| `--min_asv_readcount`, `--min_sample_readcount` | The DADA2 column total and row total must each exceed 100. Exactly 100 fails. |
| `--artefact_cutoff` | Both match fractions must exceed 0.80. |
| `--min_coverage`, `--min_identity` | Coverage must exceed 0.95 and identity must exceed 0.97 for the species flag. |
| `--max_target_seq` | BLAST target limit of 150. |
| `--lwr_cutoff` | EPA-ng uses a cumulative likelihood weight of 0.99 to select placements. This setting cannot tell you the probability that a species name is correct. |
| `--min_abundance_assignment` | Retained read fraction must exceed 0.10. The historical `percent_reads` column stores a fraction from 0 to 1. |
| `--max_haplotypes_per_sample` | Report at most one ASV per sample by default. The batch table has one row per reported ASV in each sample. |

### Sample outcomes

[Follow a sample through its result files](Reading-results.md) or compare your demo with [the expected table](../examples/ITS2/expected.samples.tsv).

The **sample table** keeps one row per input ID. To interpret a row, read three sets of columns together.

* **Outcome.** `status` summarizes the sample. The table below explains each code.
* **Counts.** `reported_asvs` counts sequences shown for the sample. `assigned_asvs` counts how many received a label. The HTML summary counts a sample as assigned if at least one sequence received a label.
* **Leading sequence.** `top_asv`, `top_status`, `taxon_id`, `taxon_name` and `taxon_rank` describe the most abundant reported ASV. In a `partial` sample, its name can be blank even when a second ASV received a label.

| Status | Meaning |
| --- | --- |
| `assigned` | Every reported ASV received a label. Check the rank to see how specific each label is. |
| `partial` | At least one reported ASV received a label and at least one did not. |
| `unassigned` | No reported ASV received a label and the reasons differ among ASVs. Inspect the batch table. |
| `no_reads` | The sample had no reads in the input. |
| `no_eligible_asvs` | The sample had reads, but every sequence with reads failed a length or bimera check. |
| `sample_read_filter` | The total number of eligible reads in the sample was at or below the sample cutoff. |
| `asv_read_filter` | No remaining ASV had enough reads across the batch to exceed the ASV cutoff. |
| `abundance_filter` | No retained ASV exceeded the minimum fraction. |
| `no_hit` | The search returned no match for the reported ASV. |
| `artefact_filter` | Matches were present but none passed the initial screen. |
| `species_filter` | The BLAST-only result failed the stricter thresholds. |
| `missing_lineage` | A required reference ID was missing from the dictionary. |
| `no_shared_lineage` | The available lineages had no shared entry. |

### Where to check a result

| Question | File suffix |
| --- | --- |
| Which stages excluded samples or ASVs? | `.asv.summary.txt` |
| Which ASVs did each sample retain before the reporting limit? | `.seqtab.summary.tsv` |
| Which ASVs appeared in each sample's results? | `.batch_assignment.results.tsv` |
| What evidence supports each sequence's label? | `.asv_assignment.results.tsv` |
| How well did individual references match? | `.blast.results.tsv` |
| Which branches and names did the tree support? | `.epa-ng.results.tsv` and `.tree.results.tsv` for tree runs |

## Existing workflows

You can still run `taxon_assignment.master.py`. Keep the full folder together when updating because that script imports the adjacent `vectreeid/` package. The extension no longer needs the upstream `newick.py` file.

```sh
python taxon_assignment.master.py --amplicon ITS2 --bundled --name batch01 --dada2_directory data/ITS2 --working_directory results/batch01
```

With named input options, the default batch name is `Country_Batch0` and results go to the current working directory. The short positional form takes its batch name from the file or directory and writes to `results/<name>/`. Use `--out` or `--working_directory` to choose a different location.

### Custom references

For an existing installation, supply a trusted `--taxonomy_dictionary_path` and omit `--bundled`. The dictionary maps string taxon IDs to lists of tuples containing an ID, name, rank and integer depth. Use only trusted reference files. The bundled path supports COX1 and ITS2. Other accepted markers require explicit resources.

| Task | Options |
| --- | --- |
| Search an existing indexed database | `--run_blast --reference_database PREFIX` |
| Skip placement | `--blast_only` |
| Create a new alignment and placement | `--run_msa --reference_msa PATH --run_tree --reference_tree PATH` |
| Place using an existing alignment | `--run_tree --reference_tree PATH` |

With explicit resources, omitting a stage flag requests its saved output. Use the same inputs, names, references and settings. Saved matches use `<name>_<marker>.blastn`. VecTreeID records separate checksums for the query IDs and sequences used at the search and placement stages. A change to counts alone can reuse saved results if the stage receives the same queries. For older run records without these checksums, the original input files must match. Placements use `<name>_<marker>.epa_result.jplace` with a fallback to the original `epa_result.jplace`. Older caches without a run record have limited provenance. Regenerate them whenever their origin is uncertain.

### Changes for downstream scripts

Read TSV fields by name. Column order can differ from the original. `BLAST_TopHit` now contains a sorted list of taxon IDs. The batch output retains `TaxonomyAssignment` for older code. Use the separate status and taxon fields for new analyses. For compatibility, a legacy failed-artefact label can represent a query with no hits. The new `status` distinguishes those outcomes.

The program writes results to a staging directory before moving them into the output folder. After a failed rerun, earlier results may still be there. A reused folder can also contain files from another mode. Check the exit status and consult the latest successful `.run.json` for the list of outputs. Avoid concurrent jobs with the same output folder and batch name.

### Repeated runs

The bundled mode caches a subset of the original taxonomy dictionary as JSON in `.vectreeid-cache` inside the output folder. Changes to the reference files or taxonomy archive invalidate that cache. The lookup cache contains reference lineages only. Search results and placements are recomputed in bundled mode.

* Pass `--cache-dir PATH` to share lineages across batches using the same references.
* Pass `--no-cache` to bypass the lineage cache. The full dictionary then loads on each run.
* Pass `--threads N` to request a worker count from the external tools. Use the allocation given to your job.

The run record includes package version, Python and pandas versions, settings, completion time, status counts and SHA-256 checksums for input files and generated outputs. An external BLAST prefix identifies a database but does not hash the associated index files. Record the exact external database release separately.

## Troubleshooting

| Symptom | First check |
| --- | --- |
| The shell treats a flag as a command | Use the one-line examples. A missing continuation character can split a command into two. |
| `No module named vectreeid` | Activate the environment and run from the extracted checkout containing the package. |
| Several marker tables found | Specify `--amplicon` and verify the bimera file belongs to that table. |
| A file is unreadable or a tool is missing | Run `--check`. Ensure cloud-stored files have downloaded locally. Use a writable output path and a temporary directory without spaces. |
| Empty or unassigned result | Check `.samples.tsv` first, then examine the stage counts in `.asv.summary.txt`. A valid empty result exits successfully. |
| Saved output differs from the last completed run | Choose a fresh output directory and rerun the affected stages. |
| Results look unexpectedly specific | Check rank, filter flags and the reference catalog. A missing close relative can limit what reference-based methods establish. |

An exit code of **0** means completion, including a valid empty run or successful check. **1** indicates a runtime or input error. **2** indicates invalid command-line arguments.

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

## Verification

Run `python -m unittest discover -s tests -v` in the activated environment. Tests cover input parsing, exclusions, exact ranking, ties, missing dictionary entries, cached-file integrity, failed reruns, the demo, and real invocations of BLAST, MAFFT and EPA-ng with fictional fixtures.

The [automated tests](https://github.com/JasonMohabir/VecTreeID/actions/workflows/tests.yml) build one ZIP and verify its checksum on Linux and Apple Silicon macOS. Each runner installs from the extracted archive in a fresh environment. The demo test compares all eight rows to the expected table, including unassigned samples.

Catalog self-checks verify that known entries can be read and assigned. Independent labeled samples are needed to measure accuracy and assess the effect of missing or ambiguous references.

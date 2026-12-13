# VecTreeID extension guide

[Wiki overview](Home.md) · [Quick start](Getting-started.md) · [Examples](Examples.md) · [Input contract](#input-contract) · [Decision rules](#how-a-label-is-chosen) · [Existing workflows](#existing-workflows) · [Troubleshooting](#troubleshooting)

## Input contract

Use one directory per batch and marker. A typical layout looks like this.

```text
data/
├── COX1/
│   ├── ASVBimeras.txt
│   └── COX1_seqtab.tsv
└── ITS2/
    ├── ASVBimeras.txt
    └── ITS2_seqtab.tsv
```

Both files are tab-separated. The [included sample sheet](../examples/ITS2/ITS2_seqtab.tsv) and [bimera flags](../examples/ITS2/ASVBimeras.txt) demonstrate the format.

| File | Requirements |
| --- | --- |
| `<marker>_seqtab.tsv` | One unique sample ID per row. The first header may be named, blank or omitted by R. Each remaining header is a unique sequence. Counts are nonnegative whole numbers. |
| `ASVBimeras.txt` | One row for each sequence column. Additional sequences are allowed. Required fields are `sequence` and `bimera`. True flags exclude a sequence. Recognized pairs are TRUE/FALSE, T/F and 1/0. |
| FASTA | Supply `--amplicon`. Use unique identifiers before the first space. Each record must have a nonempty sequence. Multiline sequences are supported. |

FASTA records bypass DADA2 filtering. The legacy batch table uses a placeholder count of one to represent each record. The sample table leaves read totals blank. Never use FASTA placeholders to estimate abundance.

### Input checks

```sh
python -m vectreeid --demo --check
python -m vectreeid data/ITS2 --check
```

The check validates the table structure, calculates initial retention and checks whether necessary programs, files and writable directories are available. It does not execute external tools or verify the scientific suitability of a reference. It skips unused dependencies when no input survives filtering.

## How a label is chosen

For the biology behind the rules, see [phylogenetic placement](Phylogenetic-placement.md) and [the mosquito case study](Mosquitoes.md).

1. **DADA2 filtering.** Keep sequences marked as non-bimeras within the marker length interval. Compute each sample total and each sequence total independently on this table. Both totals must exceed their respective thresholds. An ASV must have positive counts in at least one retained sample.
2. **BLAST screening.** A candidate must exceed the artefact cutoff for both coverage and identity. The species flag requires at least one such candidate to exceed both stricter thresholds.
3. **BLAST-only assignment.** Rank passing candidates by descending coverage, descending identity and ascending E-value. For ties, report the deepest lineage entry shared by the tied IDs. An artefact-passing query with no species-level candidate keeps its diagnostic scores but fails the species threshold for a final BLAST-only call.
4. **Tree assignment.** For COX1 tree runs, artefact-passing queries undergo alignment and placement. The final label is the deepest shared lineage among descendant leaves of the retained placement edges. The BLAST species flag and monophyly check are diagnostic here. Neither is an extra gate on the placement call.
5. **Per-sample reporting.** Divide an ASV's retained count by the sample's total retained count. Apply the abundance filter to the unrounded fraction. Rank surviving ASVs by read count and preserve bimera-file order for equal counts. The highest-count ASV can be unassigned even if another ASV receives a label.

### Defaults inherited from the original script

| Option | Default and interpretation |
| --- | --- |
| `--min_length`, `--max_length` | DADA2 only. COX1 includes 400–499 bases and ITS2 includes 100–499. The upper bound is exclusive. |
| `--min_asv_readcount`, `--min_sample_readcount` | Each total must exceed 100. Exactly 100 fails. |
| `--artefact_cutoff` | Both match fractions must exceed 0.80. |
| `--min_coverage`, `--min_identity` | Coverage must exceed 0.95 and identity must exceed 0.97 for the species flag. |
| `--max_target_seq` | BLAST target limit of 150. |
| `--lwr_cutoff` | EPA-ng cumulative likelihood weight setting of 0.99. It controls which placements are retained. It does not give the probability of a species identification. |
| `--min_abundance_assignment` | Retained read fraction must exceed 0.10. The historical `percent_reads` column stores a fraction from 0 to 1. |
| `--max_haplotypes_per_sample` | Report one ASV by default. The detailed batch table contains one row per reported ASV. |

### Sample outcomes

[Follow a sample through its result files](Reading-results.md) or compare your demo with [the expected table](../examples/ITS2/expected.samples.tsv).

The **sample table** has one row per input ID. Read `reported_asvs` and `assigned_asvs` for the totals. The fields `top_asv`, `top_status`, `taxon_id`, `taxon_name` and `taxon_rank` describe the most abundant reported ASV. In a partially assigned sample, the top ASV may have no label. The HTML report counts a sample as labeled if at least one reported ASV has a label.

| Status | Meaning |
| --- | --- |
| `assigned` | Every reported ASV received a lineage, potentially above species. |
| `partial` | Some reported ASVs received labels. |
| `unassigned` | Several reported ASVs failed for different reasons. Inspect the batch table. |
| `no_reads` | The sample had no reads in the input. |
| `no_eligible_asvs` | None of its positive counts passed the length and bimera checks. |
| `sample_read_filter` | The sample total was at or below its threshold. |
| `asv_read_filter` | None of the remaining ASVs passed the sequence total threshold. |
| `abundance_filter` | No retained ASV exceeded the minimum fraction. |
| `no_hit` | The search returned no match for the reported ASV. |
| `artefact_filter` | Matches were present but none passed the initial screen. |
| `species_filter` | The BLAST-only result failed the stricter thresholds. |
| `missing_lineage` | A required reference ID was missing from the dictionary. |
| `no_shared_lineage` | The available lineages had no shared entry. |

For per-query evidence, use `.asv_assignment.results.tsv`. Match scores appear in `.blast.results.tsv`. Tree runs also produce `.tree.results.tsv` and `.epa-ng.results.tsv`. Use `.seqtab.summary.tsv` to connect retained samples and ASVs. The run summary is `.asv.summary.txt`.

## Existing workflows

The original filename remains an entry point. Keep the full folder together when updating. **Copying just the wrapper is insufficient.** It imports the adjacent `vectreeid/` package. The legacy `newick.py` in the upstream repository is unnecessary for this extension.

```sh
python taxon_assignment.master.py --amplicon ITS2 --bundled --name batch01 --dada2_directory data/ITS2 --working_directory results/batch01
```

Named input options retain the previous default output directory of the current working directory and the default batch name `Country_Batch0`. The short positional form takes its batch name from the file or directory and writes to `results/<name>/`. Use `--out` or `--working_directory` to choose a different location.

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

The program writes results to a staging directory before publishing them. On a failed rerun previous successful files can remain. Always check the exit status and use the latest successful `.run.json` for the list of outputs. Older files from another mode can still exist in a reused folder. Avoid concurrent jobs with the same output folder and batch name.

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

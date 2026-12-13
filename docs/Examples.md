# Examples

**Why do five of the eight samples have names?** Use the fictional sample IDs and counts in the [ITS2 demo](Getting-started.md) to find out. Run the commands from the project folder after installation.

A **read** is one observation of a DNA sequence. An **amplicon sequence variant** (ASV) is a distinct sequence inferred from reads of the same marker. Many reads can support one ASV, and a sample can contain several ASVs.

## 1. Find the three samples without labels

```sh
python -m vectreeid --demo
```

Open `results/demo/demo_ITS2.report.html` and search for `S05`. Read its outcome. Clear the search, then choose **Assigned**. Five rows remain. Switch back to **All outcomes** and compare S05, S06 and S07.

![The offline report filters eight rows by sample ID and assignment status.](report.gif)

[Still image](report.png) · [All eight rows](../examples/ITS2/expected.samples.tsv)

| Sample | Input reads | Outcome in the report | Why the sample has no label |
| --- | ---: | --- | --- |
| S05 | 38 | Below sample read cutoff | The sample needs more than 100 eligible reads under the default settings. |
| S06 | 384 | No ASVs passed length and bimera checks | All 384 reads belong to a sequence flagged as a bimera, a possible combination of two parent sequences. |
| S07 | 0 | No reads | The input table already had zero reads for this sample. |

**Why did S06 fail despite having more reads than S05?** The sample cutoff applies only to reads that pass the length and bimera checks. S06 started with 384 reads and had zero eligible reads. None of these three outcomes tells us which species were present.

## 2. Follow a second sequence in S04

The sample table has **one row per sample**. The batch table has **one row per reported ASV in each sample**. By default VecTreeID reports at most one ASV per sample. What changes if you allow two?

```sh
python -m vectreeid --demo --max_haplotypes_per_sample 2 --out results/two
```

Open `demo_ITS2.batch_assignment.results.tsv` in each folder below. Find `S04` in the `batch_name` column and compare `ASV_ReadCount`.

| Output folder | Read counts for S04 | Batch rows | Sample rows |
| --- | --- | ---: | ---: |
| `results/demo/` | 502 reads | 5 | 8 |
| `results/two/` | 502 and 145 reads | 7 | 8 |

S04 has 647 retained reads in both runs. Its leading ASV accounts for 502 of 647 reads (**77.6%**). The second accounts for 145 of 647 (**22.4%**). Both exceed the 10% threshold, so the reporting limit explains why you saw only one in the first run.

S08 also gains a second row. The batch table grows from five rows to seven, while the sample table still has eight IDs and five labeled samples. Two ASVs alone cannot establish that two species were present. Examine the [evidence for each label](Reading-results.md) separately.

## 3. List exclusions in Python

After the first example, paste this block into a Bash or Zsh terminal. It selects samples with zero assigned ASVs and prints the sample ID, input read count and status. It reads columns by name and keeps sample IDs as strings.

```sh
python - <<'PY'
import csv
with open("results/demo/demo_ITS2.samples.tsv", newline="") as table:
    for row in csv.DictReader(table, delimiter="\t"):
        if row["assigned_asvs"] == "0":
            print(row["sample_id"], row["input_reads"], row["status"])
PY
```

The three lines correspond to the three outcomes in the first example.

```text
S05 38 sample_read_filter
S06 384 no_eligible_asvs
S07 0 no_reads
```

For the example inputs, see [counts](../examples/ITS2/ITS2_seqtab.tsv) and [bimera flags](../examples/ITS2/ASVBimeras.txt). Next, [read a result](Reading-results.md).

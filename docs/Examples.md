# Examples

Run these from the project folder after [installation](Getting-started.md). The eight sample IDs and read counts are fictional. The previews show the current report design. An **amplicon sequence variant** (ASV) is a distinct sequence inferred from reads of the same marker. One sample can contain several ASVs.

## 1. Find the three samples without labels

```sh
python -m vectreeid --demo
```

Open `results/demo/demo_ITS2.report.html`. Search for `S05`, clear the search, then choose **Assigned**. Five rows remain. Switch back to **All outcomes**.

![The offline report filters eight rows by sample ID and assignment status.](report.gif)

[Still image](report.png) · [All eight rows](../examples/ITS2/expected.samples.tsv)

| ID | Input reads | What happened |
| --- | ---: | --- |
| S05 | 38 | Too few eligible reads to pass the sample threshold. |
| S06 | 384 | Its only sequence with reads was flagged as a bimera, a sequence assembled from two parents. |
| S07 | 0 | The input table contained no reads for this sample. |

S06 has more than ten times as many reads as S05 and still contributes no sequence to the search. The reason for exclusion matters as much as the read count.

## 2. Follow a second sequence in S04

```sh
python -m vectreeid --demo --max_haplotypes_per_sample 2 --out results/two
```

Compare the two `demo_ITS2.batch_assignment.results.tsv` files. Find S04 in the `batch_name` column.

| Output folder | Rows for S04 | Rows in the batch table | Rows in the sample table |
| --- | --- | ---: | ---: |
| `results/demo/` | 502 reads | 5 | 8 |
| `results/two/` | 502 and 145 reads | 7 | 8 |

S04 has 647 retained reads. Its second ASV accounts for 145 / 647, or **22.4%**. Both ASVs clear the 10% abundance threshold. The default report shows only the most abundant one. S08 also gains a row. Both runs still have five labeled samples.

Two sequences in a sample do not establish that two species were present. Read the [evidence for each label](Reading-results.md) separately.

## 3. List exclusions in Python

After the first example, paste this block into a Bash or Zsh terminal. It reads columns by name and preserves the sample IDs as strings.

```sh
python - <<'PY'
import csv
with open("results/demo/demo_ITS2.samples.tsv", newline="") as table:
    for row in csv.DictReader(table, delimiter="\t"):
        if row["assigned_asvs"] == "0":
            print(row["sample_id"], row["input_reads"], row["status"])
PY
```

```text
S05 38 sample_read_filter
S06 384 no_eligible_asvs
S07 0 no_reads
```

For the example inputs, see [counts](../examples/ITS2/ITS2_seqtab.tsv) and [bimera flags](../examples/ITS2/ASVBimeras.txt). Next, [read a result](Reading-results.md).

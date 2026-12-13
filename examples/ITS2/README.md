# ITS2 demonstration

From the project root in the activated environment, run the built-in example.

```sh
python -m vectreeid --demo --check
python -m vectreeid --demo
```

Compare `results/demo/demo_ITS2.samples.tsv` with the [expected sample table](expected.samples.tsv). Five of the eight IDs have labels. S05 falls below the sample threshold, S06 contains only an excluded sequence and S07 has no reads.

The four sequence columns come from the bundled ITS2 entries `Reference_11`, `Reference_14`, `Reference_17` and `Reference_22`. The IDs, counts and bimera flags are fictional. Matching catalog entries to themselves checks installation and file handling. Independent samples are needed to estimate identification accuracy.

[Try the examples](../../docs/Examples.md) · [Read a result](../../docs/Reading-results.md)

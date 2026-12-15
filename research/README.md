# COX1 results

**737 of 774 species calls matched the submitted name.** The experimental fallback assigned 67.66% of 1,144 records across 108 mosquito species. For the released tool, [download VecTreeID](https://github.com/JasonMohabir/VecTreeID/releases/download/v0.2.2/VecTreeID-0.2.2.zip) or [view a sample report](../docs/report.png).

| Method | Matches / calls | Precision | Coverage |
| --- | ---: | ---: | ---: |
| Gappa, original library | 695 / 732 | 94.95% | 63.99% |
| Gappa, expanded library | 714 / 751 | 95.07% | 65.65% |
| Information-weighted, expanded library | 425 / 464 | 91.59% | 40.56% |
| **Expanded Gappa with original fallback** | **737 / 774** | **95.22%** | **67.66%** |

The expanded library added **400 references** and increased mosquito species representation from **223 to 432**. When expanded Gappa withheld a name, the fallback checked the original library. Compared with original Gappa alone, it returned 42 more matching names with the same 37 disagreements. All 42 gains came from the first of two panels.

Precision measures agreement with submitted species IDs among calls. Coverage measures the share of records receiving a species call. A 99% precision claim did not hold up when related studies were grouped together.

[Results table](validation/report/combined.tsv) · [Species coverage](validation/report/support.tsv) · [Source checks](validation/report/stress.tsv) · [Full analysis](validation/README.md) · [Methods](METHODS.md)

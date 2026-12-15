# COX1 results

<p align="center">
  <a href="validation/report/combined.tsv">
    <picture>
      <source media="(max-width: 639px)" srcset="../docs/readme/benchmark-small.svg">
      <img src="../docs/readme/benchmark.svg" width="100%" alt="Experimental Gappa fallback. 737 species calls matched the submitted IDs, 37 disagreed and 370 records received no species call. View the full results table.">
    </picture>
  </a>
</p>

**95.22% precision · 67.66% coverage** across 1,144 records from 108 submitted mosquito species. The experimental fallback made 774 species calls, of which 737 matched the submitted name.

[Download the released tool](https://github.com/JasonMohabir/VecTreeID/releases/download/v0.2.2/VecTreeID-0.2.2.zip) · [View a sample report](../docs/report.png)

## What changed after publication?

[Lima-Cordón et al. (2025)](https://doi.org/10.1111/1755-0998.14088) already used EPA-ng to place COX1 sequences. The [original script](https://github.com/broadinstitute/VecTreeID/tree/b95c0bb698cd8af3980c3e9c9b62ada182c49173) reported the most specific name shared by the references under the retained placements. [v0.2.2](../docs/guide.md#what-changed) keeps the original reference files and adds input checks, parsing fixes and sample reports.

This experiment changes the reference library and the rule for naming a species. Gappa sums placement weight by species and requires at least 0.95 to issue a name. The information-weighted method compares short DNA words instead. **Every row below is experimental**, including Gappa with the original library.

| Method | Precision | Coverage |
| --- | ---: | ---: |
| Gappa, original library | 94.95%<br>695/732 | 63.99%<br>732/1,144 |
| Gappa, expanded library | 95.07%<br>714/751 | 65.65%<br>751/1,144 |
| Information-weighted, expanded library | 91.59%<br>425/464 | 40.56%<br>464/1,144 |
| **Expanded Gappa with original fallback** | **95.22%**<br>737/774 | **67.66%**<br>774/1,144 |

The expanded library added **400 references** and increased mosquito species representation from **223 to 432**. When expanded Gappa withheld a name, the fallback checked the original library. Compared with Gappa using only the original library, it returned 42 more matching names with the same 37 disagreements. All 42 gains came from the first of two panels.

The [paper’s 99.0%](../docs/Study-notes.md#which-counts-are-used-here) counted field mosquitoes assigned at any taxonomic level. This benchmark measures species calls on different records. Precision is the share of calls matching the submitted species ID. Coverage is the share of records receiving a species call. The [source checks](validation/report/stress.tsv) show why the results cannot establish 99% species precision.

[Results table](validation/report/combined.tsv) · [Species coverage](validation/report/support.tsv) · [Full analysis](validation/README.md) · [Methods](METHODS.md)

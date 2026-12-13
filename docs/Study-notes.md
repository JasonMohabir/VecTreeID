# Study notes and citation

**Which number should I cite?** For the field survey, use the counts in the article. For the country map, use the sample IDs in the supplementary workbook. For a software check, compare your results with the eight fictional demo samples.

## Which counts are used here?

The field counts in this guide follow the text of [Lima-Cordón et al. (2025), §§2.10 and 3.5](https://doi.org/10.1111/1755-0998.14088). The study covered Colombia, Guyana and Venezuela. The [sampling map](Biogeography.md) uses Table S1 for its country totals.

| Reported result | Who was counted? | What did the researchers find? |
| --- | --- | --- |
| 1,966 / 1,986 (99.0%) | All field mosquitoes | 1,966 received a name at some level. |
| 1,533 / 1,966 (78.0%) | Only the mosquitoes with a name | The researchers assigned 1,533 to the *Culex pipiens* complex. |
| 337 / 897 (37.6%) | Mosquitoes examined for vertebrate meals | 337 had detectable vertebrate DNA. |
| 72 / 549 (13.1%) | Mosquitoes examined for plant meals | 72 had detectable plant DNA. |

**Does 99% mean the species was right 99% of the time?** No. It measures how often the researchers could assign any name, including a group of species. To measure species accuracy, we would need independent identifications and a rule for how to score broader names.

### A note on the supplementary data

The three totals below come from different parts of the publication. They differ even before we group the mosquitoes by name.

| Source | Total | What the number describes |
| --- | ---: | --- |
| Article text and Figure 5 caption | 1,986 | Field specimens reported in the [results](Field-results.md) |
| [Figure 5A](study-figure-5.jpg) | 1,987 | Total printed in the inset |
| [Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12225702.1/MEN-25-e14088-s001.xlsx) | 1,988 | Distinct sample IDs in the worksheet `S1_table` after the two header rows |

The article reports 1,533 *Culex pipiens* complex and 210 *Anopheles darlingi* assignments. Counting exact matches to those names in column C of the workbook gives 1,519 and 211. The sources leave these differences unexplained. The [map notes](Biogeography.md#counting-mosquitoes-and-sample-ids) show how to repeat the workbook count.

The [marker table](Cytb-and-16S.md) uses detections stated in §3.5. The marker bars in [Figure 5C](study-figure-5.jpg) overlap across assays. Its rbcL subgroup labels total 70, while the caption and text report 72 plant-positive mosquitoes. [Plant count notes](Plant-DNA.md#reading-the-plant-counts) explain how these sources differ.

For the animal plates, §3.5 supplies the common names and Figure 5C supplies the broader categories. The [discussion of the southern pudu](Blood-meals.md#why-the-pudu-deserves-a-second-look) explains why a species name in the text may merit a more cautious interpretation.

## Study and software scope

| Source | What it covers |
| --- | --- |
| Published study | A multigene panel, comparisons across markers, mosquito assignments and ecological observations. See Table 2 and Figures 5–6. |
| [Original public repository](https://github.com/broadinstitute/VecTreeID/tree/b95c0bb698cd8af3980c3e9c9b62ada182c49173) | The starting implementation for this extension, written by Jason Travis Mohabir and Aina Zurita Martinez. |
| Extension 0.2.2 | Bundled COX1 placement and ITS2 similarity assignment, one marker per run. The paper's vertebrate and plant analyses are discussed here as published findings. |
| [Included demo](../examples/ITS2/README.md) | Invented counts with sequences drawn from the reference set. It checks software behavior. |
| [Read-length explorer](Amplicon-information.md#try-the-comparison) | Four invented labels on a 400-base fragment. The bits measure information under the stated assumptions. |

The paper's Table 2 and the [current command defaults](guide.md#defaults-inherited-from-the-original-script) differ. For example, the paper describes up to two ITS2 haplotypes, while this extension reports one by default. The length conventions also differ. Running the demo cannot reproduce the original field study.

## How to cite

Cite both the study and the extension version you used. Raquel Lima-Cordón, Jason Travis Mohabir and Mohini Sooklall share first authorship of the study.

**Study.** Lima-Cordón R, Mohabir JT, Sooklall M, et al. (2025). [A Short-Read Amplicon Sequencing Protocol and Bioinformatic Pipeline for Ecological Surveillance of Dipteran Disease Vectors](https://doi.org/10.1111/1755-0998.14088). *Molecular Ecology Resources* 25(6), e14088. [Open-access article](https://pmc.ncbi.nlm.nih.gov/articles/PMC12225702/) · [Supporting methods](https://pmc-oa-opendata.s3.amazonaws.com/PMC12225702.1/MEN-25-e14088-s002.docx).

**Software.** Mohabir, Jason T. (2026). [VecTreeID extension for COX1 and ITS2 barcode assignment, version 0.2.2](https://github.com/JasonMohabir/VecTreeID/releases/tag/v0.2.2). Record the version or commit, reference release and run settings alongside the [software citation](../CITATION.cff).

## How the figures were made

- [Figure 5](study-figure-5.jpg) and [Figure 6](study-figure-6.jpg) are unchanged images from [Lima-Cordón et al. (2025)](https://doi.org/10.1111/1755-0998.14088), reproduced under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- The [three simplified phylogenies](field-phylogenies.png) and the separate [mosquito](culex-tree.png), [blood-meal](gallus-tree.png) and [plant](passiflora-tree.png) panels adapt Figure 6 under the same license. Each retains four reference tips. The diamonds mark similarity hits. Branch lengths and placement weights are omitted.
- The [sampling map and mosquito tree](Biogeography.md#how-to-read-the-mosquito-tree) combine Natural Earth boundaries, a reduced view of the bundled COX1 reference tree and counts from Table S1. Those counts describe the collection.
- The [short-fragment illustration](Mosquitoes.md#what-a-short-fragment-can-miss), [placement animation](Phylogenetic-placement.md#read-the-tree) and [gene histories](Species-concepts.md#one-species-history-several-gene-histories) use invented examples. The fragment length and bases are illustrative. The animal and plant drawings are AI-generated.
- The terminal and report animations show the [eight-sample demo](Examples.md). The demo uses fictional counts.
- The [read-length animation](Amplicon-information.md#three-loci-with-the-same-length), [classification diagram](Information-limits.md#an-exact-limit-from-indistinguishable-labels) and [two-district comparison](Genomic-equity.md#when-the-average-hides-a-missing-district) illustrate mathematical examples. The field study did not measure these outcomes.

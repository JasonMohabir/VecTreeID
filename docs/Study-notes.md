# Study notes and citation

The VecTreeID study, the public software and the eight-sample demonstration answer different questions. This guide keeps the three sources separate.

## Which counts are used here?

The field counts in this guide follow the text of [Lima-Cordón et al. (2025), §§2.10 and 3.5](https://doi.org/10.1111/1755-0998.14088). The study covered Colombia, Guyana and Venezuela. The [sampling map](Biogeography.md) uses Table S1 for its country totals.

| Reported result | Denominator | Interpretation |
| --- | --- | --- |
| 1,966 / 1,986 (99.0%) | Field mosquitoes | A taxonomic label at some level. This measures assignment yield. |
| 1,533 / 1,966 (78.0%) | Mosquitoes with a label | Assigned to the *Culex pipiens* complex. |
| 337 / 897 (37.6%) | Mosquitoes examined for vertebrate meals | A blood-meal signal. |
| 72 / 549 (13.1%) | Mosquitoes examined for plant meals | A plant signal. |

**How many species calls were correct?** The 99% figure cannot answer that. Some labels resolve only to a group or higher rank. An accuracy study would require independent identities and a stated rule for scoring partial resolution.

### A note on the supplementary data

The article text and Figure 5 caption give 1,986 specimens. The inset in Figure 5A shows 1,987. The published [Table S1 workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12225702.1/MEN-25-e14088-s001.xlsx) contains 1,988 rows after the two header rows on `S1_table`. Counting exact strings in its third column gives 1,519 *Culex pipiens* complex entries and 211 *Anopheles darlingi* entries. The results text gives 1,533 and 210.

Rows and field specimens may represent different units. The workbook alone does not explain the difference or reconstruct the published categories. The selected groups in Figure 5A also do not exhaust the assigned specimens. Use the paper's counts when citing the paper and describe any independent regrouping explicitly.

The [marker table](Cytb-and-16S.md) uses detections stated in §3.5. The marker bars in [Figure 5C](study-figure-5.jpg) overlap across assays. Its rbcL subgroup labels total 70, while the caption and text report 72 plant-positive mosquitoes. [Plant count notes](Plant-DNA.md#reading-the-plant-counts) explain how these sources differ.

For the animal plates, §3.5 supplies the common names and Figure 5C supplies the broader categories. The [discussion of the southern pudu](Blood-meals.md#why-the-pudu-deserves-a-second-look) explains why a species name in the text may merit a more cautious interpretation.

## Study and software scope

| Source | What it covers |
| --- | --- |
| Published study | A multigene panel, comparisons across markers, mosquito assignments and ecological observations. See Table 2 and Figures 5–6. |
| [Original public repository](https://github.com/broadinstitute/VecTreeID/tree/b95c0bb698cd8af3980c3e9c9b62ada182c49173) | The starting implementation for this extension, written by Jason Travis Mohabir and Aina Zurita Martinez. |
| Extension 0.2.2 | Bundled COX1 placement and ITS2 similarity assignment, one marker per run. The paper's vertebrate and plant analyses are discussed here as published findings. |
| [Included demo](../examples/ITS2/README.md) | Invented counts with sequences drawn from the reference set. It checks software behavior. |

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

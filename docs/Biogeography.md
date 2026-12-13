# Biogeography of the field samples

**Where did the mosquitoes come from?** The survey covered Colombia, Venezuela and Guyana. In the study’s supplementary workbook, Table S1, **1,793 of 1,988 sample IDs (90.2%)** came from Guyana. That means the combined totals mostly reflect the collection from Guyana.

![Map and COX1 reference tree. Colombia has 120 sample IDs, Venezuela 75 and Guyana 1,793. The table below the map compares the counts for ten selected mosquito labels.](sampling-phylogeny.png)

[Open the map and tree](sampling-phylogeny.png) · [Map alone](sampling-map.png) · [Download Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12225702.1/MEN-25-e14088-s001.xlsx)

The inset locates the three countries within South America. The shaded areas mark countries that contributed samples. Table S1 gives no coordinates, so we cannot tell which parts of each country the team sampled.

## How to read the mosquito tree

1. **Follow the branches.** Find *Anopheles triannulatus* and *Anopheles marajoara*. Their branches meet at the same fork in this simplified tree. The tree shows how the selected COX1 reference sequences are related.
2. **Read across each row.** The three country columns count sample IDs with that exact species name in Table S1. Four IDs from Guyana carry the name *An. triannulatus*. Eight from Venezuela carry the name *An. marajoara*.

The two names sit together on the tree even though the records come from different countries. This reference tree cannot establish migration routes or the ancestry of individual field mosquitoes.

<details>
<summary>View all ten reference IDs and country counts</summary>

The diagram retains one tip per selected species from the [VecTreeID COX1 reference tree](https://github.com/JasonMohabir/VecTreeID/blob/7d27e8c6a635f18bca3e715401261673d6bbe0da/reference_databases/COX1.reference.resolved.nwk). For each name, the tip with the smallest numeric reference ID was kept. The diagram preserves branching order and omits branch lengths. Which tips are included can affect the pattern you see.

| Reference name | Tree tip | Colombia | Venezuela | Guyana |
| --- | --- | ---: | ---: | ---: |
| *Aedeomyia squamipennis* | `Reference_5474` | 0 | 0 | 1 |
| *Aedes aegypti* | `Reference_2632` | 0 | 0 | 8 |
| *Culex coronator* | `Reference_3417` | 0 | 0 | 2 |
| *Culex nigripalpus* | `Reference_3750` | 0 | 0 | 1 |
| *Coquillettidia nigricans* | `Reference_3787` | 0 | 0 | 27 |
| *Anopheles braziliensis* | `Reference_3438` | 0 | 0 | 4 |
| *Anopheles triannulatus* | `Reference_3386` | 0 | 0 | 4 |
| *Anopheles marajoara* | `Reference_2212` | 0 | 8 | 0 |
| *Anopheles darlingi* | `Reference_2333` | 117 | 50 | 44 |
| *Anopheles costai* | `Reference_2214` | 0 | 0 | 1 |

The ten names form a subset of the workbook. Higher-level labels such as the *Culex pipiens* complex are counted separately below.

</details>

## Which mosquitoes appear in each collection?

*Anopheles darlingi* appears in **all three collections**. In Colombia it accounts for nearly every sample ID. In Guyana it accounts for about one in forty.

Why does Guyana have **90.2%** on the map and **2.5%** in the *An. darlingi* column below? Each percentage answers a different question.

- **Map.** Of all 1,988 sample IDs, how many came from Guyana? 1,793 (90.2%).
- **Table.** Of Guyana’s 1,793 sample IDs, how many carried the name *An. darlingi*? 44 (2.5%).

| Country | Sample IDs | *Anopheles darlingi* | *Culex pipiens* complex |
| --- | ---: | ---: | ---: |
| Colombia | 120 | 117 (97.5%) | 0 (0%) |
| Venezuela | 75 | 50 (66.7%) | 0 (0%) |
| Guyana | 1,793 | 44 (2.5%) | 1,519 (84.7%) |

All 1,519 records labeled [*Culex pipiens* complex](Mosquitoes.md) came from Guyana. That is **84.7% of the Guyana collection** and **76.4% of the full workbook**. A zero in the last column means no sample in that collection received that exact label. The complex may still occur in Colombia and Venezuela.

## What can the map tell us about a species’ range?

Traps in different habitats or seasons can turn up different mosquitoes, even a short distance apart. Comparing abundance across countries would require information about the collection sites, dates and sampling effort. These records alone cannot establish the limits of a species’ range.

[How can a pooled total hide unequal access?](Genomic-equity.md#when-the-average-hides-a-missing-district) A fictional two-district example separates representation in a study from the return of usable results.

## A closer look at one record

Table S1 lists `mosquito-160` from Guyana as a member of the *Culex pipiens* complex. [Both blood-meal markers](Cytb-and-16S.md) detected human DNA, and the [plant marker](Plant-DNA.md) detected *Passiflora*, the passionflower genus. The record gives the country of collection. Exactly where the mosquito fed remains unknown.

## Counting mosquitoes and sample IDs

[Lima-Cordón et al. (2025)](https://doi.org/10.1111/1755-0998.14088) report **1,986 field mosquitoes**. The supplementary workbook contains **1,988 distinct sample IDs**. The sources leave that difference unexplained. The map and table follow the workbook, while the [field results](Field-results.md) follow the article. See the [study notes](Study-notes.md) for the counting details.

To reproduce the table, use the `S1_table` worksheet. Group the distinct IDs in column A by country in column B, including IDs without a taxonomic assignment. In column C, count exact matches to each label. For instance, the eight rows labeled `Culex pipiens molestus, subspecies` stay separate from `Culex pipiens complex`.

Country outlines come from [Natural Earth, Admin 0 Countries at 1:50m](https://www.naturalearthdata.com/downloads/50m-cultural-vectors/50m-admin-0-countries-2/).

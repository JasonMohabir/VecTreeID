# Biogeography of the field samples

**Where did the mosquitoes come from?** The survey covered Colombia, Venezuela and Guyana. Guyana contributed **90.2%** of the sample IDs in the supplementary table. That uneven sampling gives Guyana the greatest weight when we combine the three collections.

![Map of northern South America highlighting the countries of origin in Table S1. Colombia has 120 sample IDs, Venezuela 75 and Guyana 1,793.](sampling-map.png)

[Open the full-resolution map](sampling-map.png) · [Download Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12225702.1/MEN-25-e14088-s001.xlsx)

The inset locates the three countries within South America. Table S1 gives no coordinates, so the shading cannot tell us which parts of each country the team sampled.

## Which mosquitoes appear in each collection?

*Anopheles darlingi* appears in **all three collections**. In Colombia it accounts for nearly every sample ID. In Guyana it accounts for about one in forty.

The map gives each country’s share of the entire workbook. In the table below, each percentage is a share of **that country’s sample IDs**.

| Country | Sample IDs | *Anopheles darlingi* | *Culex pipiens* complex |
| --- | ---: | ---: | ---: |
| Colombia | 120 | 117 (97.5%) | 0 (0%) |
| Venezuela | 75 | 50 (66.7%) | 0 (0%) |
| Guyana | 1,793 | 44 (2.5%) | 1,519 (84.7%) |

All 1,519 records labeled [*Culex pipiens* complex](Mosquitoes.md) came from Guyana. Together they account for 76.4% of all IDs in Table S1. The two zeros mean that no sample in either collection received that exact label. The complex may still occur in both countries.

## What can the map tell us about a species’ range?

Traps in different habitats or seasons can turn up different mosquitoes, even a short distance apart. Comparing abundance across countries would require information about the collection sites, dates and sampling effort. These records alone cannot establish the limits of a species’ range.

## A closer look at one record

In Guyana, `mosquito-160` carried the *Culex pipiens* complex label. Both blood-meal markers detected human DNA, and the [plant marker](Plant-DNA.md) detected *Passiflora*, the passionflower genus. Those three signals connect a mosquito, a vertebrate and a plant in a single specimen. The precise feeding location remains unknown.

## Counting mosquitoes and sample IDs

[Lima-Cordón et al. (2025)](https://doi.org/10.1111/1755-0998.14088) report **1,986 field mosquitoes**. The supplementary workbook contains **1,988 distinct sample IDs**. The sources leave that difference unexplained. The map and table follow the workbook, while the [field results](Field-results.md) follow the article. See the [study notes](Study-notes.md) for the counting details.

To reproduce the table, use the `S1_table` worksheet. Group the distinct IDs in column A by country in column B, including IDs without a taxonomic assignment. In column C, count exact matches to each label. For instance, the eight rows labeled `Culex pipiens molestus, subspecies` stay separate from `Culex pipiens complex`.

Country outlines come from [Natural Earth, Admin 0 Countries at 1:50m](https://www.naturalearthdata.com/downloads/50m-cultural-vectors/50m-admin-0-countries-2/).

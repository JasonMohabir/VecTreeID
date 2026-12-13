# What cytb and 16S reveal about blood meals

In [Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12225702.1/MEN-25-e14088-s001.xlsx), specimen `385-1` is an *Anopheles darlingi* mosquito from Venezuela. Its cytb and 16S columns both say *Homo sapiens*. That is **one mosquito with two lines of evidence** for a human blood meal. The record leaves the number of meals unknown.

Each **marker** is a stretch of vertebrate mitochondrial DNA that helps identify the host. **cytb** encodes cytochrome b, a protein. **16S** encodes a ribosomal RNA. In this study, both markers frequently detected human DNA. Among the other hosts, cytb picked up chickens and 16S revealed dogs and a wider range of mammals.

## What each marker detected

![Blood-meal detections by mosquito group, host and marker. The counts from section 3.5 are detailed below.](host-markers.jpg)

[Section 3.5 of Lima-Cordón et al. (2025)](https://doi.org/10.1111/1755-0998.14088) gives the detections below. Each number counts detections of one host with one marker in the named mosquito group. Where the authors list a host without giving a count, we show the name alone.

### *Culex pipiens* complex

- **cytb** detected humans (138) and chickens (*Gallus*, 3).
- **16S** detected humans (100), dogs (*Canis*, 5), cattle (*Bos*), rats (*Rattus*), cats (*Felis*) and pigs (*Sus*).

### *Anopheles darlingi*

- **cytb** detected humans (49).
- **16S** detected humans (54), dogs (9), pigs (3), cattle (2), cats, deer (Cervidae) and a sheath-tailed bat (Emballonuridae).

## Why the counts differ in Figure 5C

Why does [Figure 5C](study-figure-5.jpg) show **81** for 16S in *Anopheles* when the list above gives **54**? The figure covers **all reported hosts** across the entire mosquito genus *Anopheles*. The list gives 54 detections of human DNA in just one mosquito species, *An. darlingi*. The same distinction applies to the cytb counts of 56 and 49.

| Mosquito group | cytb bar label | 16S bar label |
| --- | ---: | ---: |
| *Culex pipiens* complex | 142 | 109 |
| *Anopheles* species | 56 | 81 |
| Other mosquito taxa | 41 | 60 |

One difference remains unexplained. For cytb in the *Culex pipiens* complex, the text lists 138 human and 3 chicken detections. That adds up to 141. The figure shows 142. We preserve both published values.

**How many mosquitoes carried vertebrate DNA?** The [study reports](Study-notes.md) **337 of 897 mosquitoes examined (37.6%)**. Adding host or marker counts would count some specimens twice. Two rows in Table S1 show why.

- **One host in two columns.** Specimen `385-1` lists *Homo sapiens* for both cytb and 16S.
- **Two hosts in one column.** The cytb entry for `mosquito-474` from Guyana lists both *Gallus gallus* and *Homo sapiens*.

## How specific is the chicken identification?

![A cytb sequence matched Gallus gallus at 98% identity. The selected reference branches also include Gallus sonneratii. The reported identification was Gallus.](gallus-tree.png)

*Selected branches redrawn from [Lima-Cordón et al. (2025), Figure 6B](https://doi.org/10.1111/1755-0998.14088) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The diamond marks the closest sequence match. Placement weights are omitted. The illustration is AI-generated.*

In [Figure 6B](study-figure-6.jpg), the closest match to a cytb sequence was *Gallus gallus* at **98% sequence identity**. That means 98% of the aligned DNA bases agreed. To decide which name to report, the authors examined [where the sequence fit on the tree](Phylogenetic-placement.md). The evidence supported the genus *Gallus*. The species remained uncertain.

[Animals behind the blood-meal names](Blood-meals.md) · [Plant DNA and rbcL](Plant-DNA.md) · [All field results](Field-results.md)

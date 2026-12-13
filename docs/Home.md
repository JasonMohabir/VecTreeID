# VecTreeID

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="brand/vectreeid-dark.png">
  <img alt="VecTreeID" src="brand/vectreeid.png" width="317">
</picture>

## A field guide to DNA barcodes

[Download v0.2.2 (.zip)](https://github.com/JasonMohabir/VecTreeID/releases/download/v0.2.2/VecTreeID-0.2.2.zip) · [Quick start](Getting-started.md) · [Read a report](Reading-results.md) · [Field results](Field-results.md) · [Sampling map](Biogeography.md)

**What does a perfect match tell us?** It tells us that every aligned base agrees. To name a species, we also need to know whether that stretch of DNA separates it from its closest relatives.

![In an invented alignment, species A and B differ on either side of the sequenced fragment. Both match all eight sample bases.](fragment.gif)

[Still image](fragment.png) · *The sequences and fragment length are invented for illustration.*

In [Figure 6A of the study](Mosquitoes.md#read-figure-6a-from-right-to-left), the closest COX1 match was *Culex quinquefasciatus* at 100% identity. Several placements remained plausible. The researchers could identify **the *Culex pipiens* complex** while the species remained uncertain.

[Why amplicon length matters](Mosquitoes.md#what-a-short-fragment-can-miss) · [Compare the three field phylogenies](Phylogenetic-placement.md#three-barcodes-from-the-field)

## Read length, information and equity

- [What do 100 more bases per read tell us?](Amplicon-information.md) Compare iSeq 100 and MiSeq examples, then change the positions of informative sites in the offline explorer.
- [How much can any classifier learn?](Information-limits.md) Find the best possible accuracy when several labels share a sequence.
- [Who gets a usable result?](Genomic-equity.md) Compare sequencing options and examine how locally led surveillance can work in Guyana, Colombia and Venezuela.

## Use the software

The extension supports COX1 placement and ITS2 similarity searches, one marker per run. The demo uses fictional counts. The field study below covers additional markers.

1. [Install VecTreeID](Getting-started.md) and run the eight-sample demo.
2. [Try the examples](Examples.md) to explore missing labels and multiple sequences in one sample.
3. [Read a result](Reading-results.md) and trace a label back to its evidence.

[Technical reference](guide.md) · [Troubleshooting](guide.md#troubleshooting) · [Changes from upstream](guide.md#what-changed)

## Understand the biology

| Question | Guide |
| --- | --- |
| Why could a perfect match identify only a complex? | [Mosquito identification](Mosquitoes.md) |
| How does a sequence fit a tree? | [Phylogenetic placement](Phylogenetic-placement.md) |
| Why might two species share the same barcode? | [Species concepts and gene histories](Species-concepts.md) |

## Explore the field study

| Question | Guide |
| --- | --- |
| What did the authors find? | [Field results in one figure](Field-results.md) |
| Where did the samples come from? | [Sampling map and mosquito tree](Biogeography.md) |
| Which animals appeared in blood meals? | [Illustrated vertebrate guide](Blood-meals.md) |
| Why do chicken and dog detections differ? | [Blood meals by marker](Cytb-and-16S.md) |
| What can the plant marker tell us? | [Plant DNA and rbcL](Plant-DNA.md) |

[Study notes and citation](Study-notes.md) explain the counts and distinguish the published study from the software release.

# VecTreeID

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="brand/vectreeid-dark.png">
  <img alt="VecTreeID" src="brand/vectreeid.png" width="317">
</picture>

## A field guide to DNA barcodes

[Download v0.2.2 (.zip)](https://github.com/JasonMohabir/VecTreeID/releases/download/v0.2.2/VecTreeID-0.2.2.zip) · [Quick start](Getting-started.md) · [Read a report](Reading-results.md) · [Field results](Field-results.md) · [Sampling map](Biogeography.md)

**Can two species both match a sample perfectly?** A DNA **barcode** is a stretch of DNA used to identify an organism. In the animation, compare the sample with species A and B. Count only the eight green positions the sample covers.

![In an invented alignment, species A and B differ on either side of the sequenced fragment. Both match all eight sample bases.](fragment.gif)

[Still image](fragment.png) · *The sequences in this example are invented.*

**Both references match 8 of 8 positions.** The two red positions lie outside the sequenced region. A perfect match answers “Do the letters agree?” To identify a species, we also need to ask “Which other species could fit?”

In [the field study](Mosquitoes.md#read-figure-6a-from-right-to-left), a mosquito matched a *Culex quinquefasciatus* reference perfectly. Its DNA still fit several branches of the tree. The authors could identify a group of close relatives, **the *Culex pipiens* complex**. The study leaves open whether more bases would have identified that mosquito to species.

[Why amplicon length matters](Mosquitoes.md#what-a-short-fragment-can-miss) · [Compare the three field phylogenies](Phylogenetic-placement.md#three-barcodes-from-the-field)

## Read length, information and equity

1. [Which bases can we see?](Amplicon-information.md) Compare paired reads of 150 and 250 bases. In the [offline explorer](Amplicon-information.md#try-the-comparison), move one difference from the middle of a fragment to its end.
2. [Which names can we tell apart?](Information-limits.md) Find the best possible accuracy when four names give just two distinct observations. The proofs are optional.
3. [Who gets a usable result?](Genomic-equity.md) Compare two programs that return the same number of results. See why scientists in one district might receive none.

## Use the software

VecTreeID places **COX1** sequences on a reference tree or compares **ITS2** sequences with labeled references. Each run uses one of these two markers.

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

The survey in Guyana, Colombia and Venezuela also used three other markers to look for animal and plant DNA. The pages below explain the published findings. The software demo uses fictional counts.

| Question | Guide |
| --- | --- |
| What did the authors find? | [Field results in one figure](Field-results.md) |
| Where did the samples come from? | [Sampling map and mosquito tree](Biogeography.md) |
| Which animals appeared in blood meals? | [Illustrated vertebrate guide](Blood-meals.md) |
| Why do chicken and dog detections differ? | [Blood meals by marker](Cytb-and-16S.md) |
| What can the plant marker tell us? | [Plant DNA and rbcL](Plant-DNA.md) |

[Study notes and citation](Study-notes.md) explain the counts and distinguish the published study from the software release.

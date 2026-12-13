# Mosquitoes and ambiguous names

**Why did a 100% match yield a species complex?** Every aligned base of a field mosquito’s COX1 fragment matched a reference labeled *Culex quinquefasciatus*. Yet the sample sequence fit several branches carrying different names. The narrowest name the authors could support was **the *Culex pipiens* complex**.

## What a short fragment can miss

A **locus** is a region of the genome. An **amplicon** is the stretch of DNA copied for sequencing. When an amplicon covers only part of a gene, some differences between species may lie outside it.

![In an invented alignment, species A and B differ on either side of the sequenced fragment. Both match all eight sample bases.](fragment.gif)

[Still image](fragment.png) · *The sequences and fragment length are invented for illustration.*

Count the eight green positions. The sample matches both references at all eight, giving **8/8 = 100% identity** to each. The two red positions distinguish the references, but neither was sequenced in the sample. From the green positions alone, either species could explain the data.

**Which sites does the fragment cover?** A short fragment can be decisive if it includes a difference that reliably distinguishes the species. A longer fragment can still leave the question open if the species share that sequence. Even within the same gene, different regions can carry different amounts of information.

[Compare two read lengths](Amplicon-information.md) to see why a second read can matter more than a longer first read. [Calculate the limit on classification](Information-limits.md#an-exact-limit-from-indistinguishable-labels) when two names remain tied.

## What the Culex result means

The [published example](https://doi.org/10.1111/1755-0998.14088) shows a perfect top match and uncertainty across branches. The illustration above gives one way this can happen. The paper does not establish that fragment length alone caused this particular result or that every plausible reference was an exact match.

Closely related species can inherit the same sequence from a common ancestor or share it through gene flow. A reference collection can also lack a close relative. The [species concepts guide](Species-concepts.md) explains how those possibilities affect what a gene tree can tell us.

**Sequence identity** asks how many aligned positions agree with a particular reference. **Phylogenetic placement** asks which branches can account for the fragment. The 100% in Figure 6A answers the first question. It gives no probability that the species name is correct.

## Read Figure 6A from right to left

![Original Figure 6. A Culex top hit resolves to a complex, a chicken hit to the genus Gallus, and three plant matches to the genus Passiflora.](study-figure-6.jpg)

*Figure 6 from [Lima-Cordón et al. (2025)](https://doi.org/10.1111/1755-0998.14088), reproduced unchanged under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). [Open the figure](study-figure-6.jpg).*

1. **Start in the green box.** BLAST reports 100% identity across the alignment. This measures agreement between two strings over the region compared. Other species can carry the same sequence.
2. **Follow the green arrow.** It marks one top reference. Read the neighboring tips. Several carry different names within the *Culex pipiens* complex.
3. **Follow the purple circles.** Their sizes encode relative support for attaching the query to different branches. All those circles refer to one query sequence.
4. **Read the purple bar.** It spans the references used to summarize the placement. The supported shared label is **the *Culex pipiens* complex**. Calling this individual *C. quinquefasciatus* would add precision the marker did not establish.

## Three placements from the paper

[View the three simplified phylogenies together](Phylogenetic-placement.md#three-barcodes-from-the-field). Each diagram shows four reference tips alongside the name that the authors reported.

| Panel | Question | Similarity result | Placement summary |
| --- | --- | --- | --- |
| A · COX1 | Which mosquito? | *Culex quinquefasciatus*, 100% | *Culex pipiens* complex |
| B · cytb | Which vertebrate? | *Gallus gallus*, 98% | *Gallus*, genus |
| C · rbcL | Which plant? | Three *Passiflora* hits, 99% | *Passiflora*, genus |

In panel B, adding the word *gallus* would turn a genus claim into a species claim. Panel C has several competing top hits. In both cases the broader label preserves the agreement among the alternatives.

[Look up the cytb and 16S counts](Cytb-and-16S.md) · [Explore the rbcL plant labels](Plant-DNA.md)

## What was found in the field?

The authors studied mosquitoes from Colombia, Guyana and Venezuela. The three large categories shown below come from [§3.5 and Figure 5A](https://doi.org/10.1111/1755-0998.14088). The first combines closely related taxa. The next two are species labels.

![Selected assignments. Culex pipiens complex 1,533, Anopheles darlingi 210 and Aedes aegypti 8.](mosquitoes.jpg)

The [sampling map and country comparison](Biogeography.md) show how often the *Anopheles darlingi* label appears in each of the three collections.

The study also reports 17 other anophelines, including *Anopheles marajoara*, *A. costai*, *A. intermedius*, *A. konderi*, *A. nuneztovari* and *A. triannulatus*. These are the names used in the article. A drawing of a representative mosquito cannot resolve the differences between these taxa.

![Representatives of Aedeomyia, Coquillettidia, Mansonia and Culex, four genera in the study’s other mosquito records.](genera.jpg)

*Original AI-generated illustrations for this guide. The drawings represent groups, are not to scale and should not be used as identification keys. [Count and naming notes](Study-notes.md).*

## How to read two markers together

The study compared mitochondrial COX1 with nuclear ribosomal ITS2. A complex-level label at one marker and a member of that same complex at the other can be compatible. A disagreement between genera deserves closer examination of sample identity and reference labels. Different gene histories are another possible explanation. A disagreement by itself cannot identify a hybrid.

The extension reports one marker per run. Keep the two results side by side, including their ranks. For the Figure 6A case, a concise record would read *COX1 supported the Culex pipiens complex. Its best similarity match was C. quinquefasciatus at 100% identity.*

[Watch a placement](Phylogenetic-placement.md) · [Why species can share barcodes](Species-concepts.md) · [Explore the vertebrates](Blood-meals.md)

# Mosquitoes and ambiguous names

**Why did a 100% match yield a species complex?** Every aligned base of a mosquito's COX1 fragment matched a reference labeled *Culex quinquefasciatus*. The same fragment also fit several branches carrying different species names. Those species belong to a group of close relatives called **the *Culex pipiens* complex**. That was the most specific name the authors could support.

[See how two matches can both be perfect](#what-a-short-fragment-can-miss) · [Read the published figure](#read-figure-6a-from-right-to-left) · [Compare two markers](#how-to-read-two-markers-together)

## What a short fragment can miss

A **locus** is a region of the genome. An **amplicon** is the stretch of DNA copied from that region for sequencing. In this example, the sample covers just eight positions. Which species matches more of them?

![In an invented alignment, species A and B differ on either side of the sequenced fragment. Both match all eight sample bases.](fragment.gif)

[Still image](fragment.png) · *The sequences and fragment length are invented.*

Both references match all eight green positions. Each scores **8/8 = 100% identity**. The red positions show the only differences between the references. The sample has no observation at either position, so neither can break the tie.

A short fragment can settle the question if it includes a difference that reliably distinguishes the species. A longer fragment can leave the question open if the species share that sequence.

[Compare two read lengths](Amplicon-information.md) · [Calculate how often a forced choice would be correct](Information-limits.md#an-exact-limit-from-indistinguishable-labels)

## What the Culex result means

In the [published study](https://doi.org/10.1111/1755-0998.14088), the researchers asked two questions about the same COX1 fragment.

| Question | What the evidence showed |
| --- | --- |
| **Sequence identity.** How many aligned positions agree with the closest reference? | All of them. The top match was *Culex quinquefasciatus* at 100% identity. |
| **Phylogenetic placement.** Where could this sequence fit on the reference tree? | Several branches within the *Culex pipiens* complex remained plausible. |

The 100% applies to the bases compared. It gives no probability that the species name is correct.

The eight-base example illustrates one possible cause of ambiguity. The study leaves open whether a longer fragment would have resolved this mosquito or whether all plausible references matched perfectly. Close relatives can share a sequence through [common ancestry or gene flow](Species-concepts.md). The reference collection may also lack a close relative.

## Read Figure 6A from right to left

Focus on **panel A**, the top row. The green box and the purple circles summarize different kinds of evidence for one sample sequence.

![Original Figure 6. A Culex top hit resolves to a complex, a chicken hit to the genus Gallus, and three plant matches to the genus Passiflora.](study-figure-6.jpg)

*Figure 6 from [Lima-Cordón et al. (2025)](https://doi.org/10.1111/1755-0998.14088), reproduced unchanged under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). [Open the figure](study-figure-6.jpg).*

1. **Read the green box.** BLAST, the sequence similarity search, reports *Culex quinquefasciatus* at 100% identity.
2. **Follow the green arrow left.** It points to the matching reference at a tip of the tree. Read the neighboring tips. Some have different species names.
3. **Find the purple circles.** Each marks a possible branch for the same sample sequence. Larger circles indicate greater [relative support for a placement](Phylogenetic-placement.md#what-does-a-likelihood-weight-mean).
4. **Look back at the purple bar.** It spans the references used to summarize the placements. Read the label under “EPA Confidence Clade” on the right. The most specific name covering those alternatives is **the *Culex pipiens* complex**.

## Three placements from the paper

Now compare the green box and the final assignment in each panel. Each row describes a separate sequence.

| Panel | Question | Best sequence match | Name supported by placement |
| --- | --- | --- | --- |
| A · COX1 | Which mosquito? | *Culex quinquefasciatus*, 100% | *Culex pipiens* complex |
| B · cytb | Which vertebrate? | *Gallus gallus*, 98% | *Gallus*, genus |
| C · rbcL | Which plant? | Three *Passiflora* matches, 99% | *Passiflora*, genus |

In panel B, adding a second word changes the claim. *Gallus* names a genus. *Gallus gallus* names one species in it. In panel C, three references tie for the closest match. All three share the genus *Passiflora*.

[Compare the simplified trees](Phylogenetic-placement.md#three-barcodes-from-the-field) · [Read the cytb and 16S results](Cytb-and-16S.md) · [Explore the rbcL plant labels](Plant-DNA.md)

## What was found in the field?

Of the 1,966 mosquitoes that received a taxonomic label in Colombia, Guyana and Venezuela, **1,533 (78%)** were assigned to the *Culex pipiens* complex. The count leaves open which species within the complex were present. The other two labels shown below each name one species. The counts follow [§3.5 and Figure 5A](https://doi.org/10.1111/1755-0998.14088).

![Selected assignments. Culex pipiens complex 1,533, Anopheles darlingi 210 and Aedes aegypti 8.](mosquitoes.jpg)

The [sampling map and country comparison](Biogeography.md) show how often the *Anopheles darlingi* label appears in each collection.

The study also reports 17 other anophelines, including *Anopheles marajoara*, *A. costai*, *A. intermedius*, *A. konderi*, *A. nuneztovari* and *A. triannulatus*. These names follow the article.

![Representatives of Aedeomyia, Coquillettidia, Mansonia and Culex, four genera in the study’s other mosquito records.](genera.jpg)

*Original AI-generated illustrations for this guide. The drawings represent groups, are not to scale and should not be used as identification keys. [Count and naming notes](Study-notes.md).*

## How to read two markers together

The study compared two regions of DNA, mitochondrial COX1 and nuclear ribosomal ITS2. VecTreeID reports one marker per run. Keep both names and their ranks side by side.

- **One marker names a complex and the other names a species within it.** Both results can be consistent. The second gives a more specific answer.
- **The markers name different genera.** Check the sample identity and reference labels. The two genes may also have different histories. A disagreement alone cannot establish that a mosquito is a hybrid.

For Figure 6A, a concise record keeps the assignment and the supporting comparison together.

> COX1 placement supported the *Culex pipiens* complex. The closest sequence match was *C. quinquefasciatus* at 100% identity.

[Watch a placement](Phylogenetic-placement.md) · [Why species can share barcodes](Species-concepts.md) · [Explore the vertebrates](Blood-meals.md)

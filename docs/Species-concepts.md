# Species concepts

**If two mosquitoes share a DNA barcode, must they belong to the same species?** No. The barcode may miss the differences between them. Even when we can read the entire gene, its history can differ from the history of the populations that carry it.

## Can this fragment tell the species apart?

A **barcode** is a short stretch of DNA used for identification. Compare species A and B across the whole diagram. Now cover both ends. Can you tell them apart using only the green columns?

![The sample covers eight identical positions. Two differences between the reference sequences fall outside the fragment.](fragment.png)

*Invented sequences. [Watch the comparison](Mosquitoes.md#what-a-short-fragment-can-miss).*

Both differences fall outside the sample. A and B could be distinct species even though every base in the barcode matches both.

In the [published mosquito example](Mosquitoes.md#read-figure-6a-from-right-to-left), the best match was *Culex quinquefasciatus* at 100% identity. Several branches of the *Culex pipiens* complex remained plausible. [Figure 6A](study-figure-6.jpg) leaves open why the species remained uncertain.

## Three ways to ask the question

How do scientists decide where one species ends and another begins?

| Perspective | Question | Why the answer can be hard to interpret |
| --- | --- | --- |
| Biological species concept | Are the populations reproductively isolated? | Geographic separation may keep individuals from meeting. Some populations continue to exchange genes after they diverge. |
| Phylogenetic species concepts | Can we consistently distinguish the group by shared traits? In some definitions, does it form an exclusive branch of a tree? | Young species may still share ancestral variants. Conversely, populations of one species from different places can form distinct clusters. |
| General lineage concept | Are the populations evolving separately over time? | Different traits and genes can show evidence of separation at different times. |

[De Queiroz (2007)](https://doi.org/10.1080/10635150701701083) explains why consistent differences, exclusive ancestry and reproductive isolation can all be useful evidence even when they disagree.

## Why take a phylogenetic approach here?

A short sequence from a museum specimen tells us little about which populations interbreed. A reference tree lets us ask a question another scientist can check. **Which named lineages fit this sequence?** We can inspect the references, compare [alternative placements](Phylogenetic-placement.md#read-the-tree) and report the most specific name they share.

That task is **identification**. VecTreeID works with names already in the reference collection. **Species delimitation** asks where to draw the boundaries between species in the first place. A placement alone cannot establish those boundaries or test reproductive isolation.

## One species history, several gene histories

The **species tree** traces the history of populations. A **gene tree** traces copies of one gene through those populations. In the animation, read from the present at the bottom toward the past at the top. Which pair joins first in each tree?

![A and B are sister species. Their two gene copies enter the older population separately. The copy from A joins C first, giving a different gene tree.](lineages.gif)

[Still image](lineages.png) · *Hypothetical example of incomplete lineage sorting.*

1. **Follow the shaded populations.** A and B enter a shared ancestral population before either joins C. The species tree groups **A with B**.
2. **Follow the colored lines.** A dot marks a **coalescence**, the point where two gene copies trace back to the same ancestral copy. The copies from A and B pass through their shared ancestral population without meeting.
3. **Find the first dot.** All three copies have entered the older population. Here the copies from A and C meet first. The gene tree groups **A with C**.

This is **incomplete lineage sorting**. The two trees can disagree even without hybridization.

### How often would the trees disagree?

Consider a simple model with one sampled gene copy per species, no migration and random mating in the ancestral populations. A disagreement requires two events.

- **The copies from A and B stay separate** during their time alone in the A–B ancestral population. Call the length of this interval $t$, measured in coalescent units. In this model, the probability of staying separate is $e^{-t}$.
- **A different pair meets first** once all three copies are together. Each pair is equally likely. A with B agrees with the species tree. A with C and B with C disagree. That gives a conditional probability of $2/3$.

Multiplying these two probabilities gives the chance of a **discordant** gene tree, one that groups a different pair.

$$
P(\text{discordant gene tree}) = e^{-t} \times \frac{2}{3}
$$

When the interval is very short, all three pairs are nearly equally likely and about two thirds of gene trees disagree with the species tree. A longer interval gives A and B more time to meet first, so disagreement becomes less likely.

This probability describes how often different gene histories arise under the model. [Placement weights](Phylogenetic-placement.md#what-does-a-likelihood-weight-mean) compare branches for one observed sequence. [Degnan and Rosenberg (2009)](https://pubmed.ncbi.nlm.nih.gov/19307040/) review why gene trees and species trees can differ.

## A different route to the same pattern

Genes can also move across population boundaries through hybridization and subsequent reproduction. This process is called **introgression**.

In the *Culex pipiens* complex, [Dumas et al. (2013)](https://pubmed.ncbi.nlm.nih.gov/24006922/) found evidence consistent with mitochondrial transfer among members. COX1 is mitochondrial, so it can record a different history from much of the nuclear genome.

In African *Anopheles*, [Fontaine et al. (2015)](https://pubmed.ncbi.nlm.nih.gov/25431491/) found extensive introgression on the autosomes (the non-sex chromosomes). Much of the X chromosome had a different history.

**Return to the mosquito.** A shared barcode could reflect shared ancestry, gene flow or too few differences in the observed region. A missing reference could also limit identification. Neither study establishes which explanation applies to the mosquito in Figure 6A. The evidence supports the *Culex pipiens* complex and leaves the species open.

[Return to the Culex case](Mosquitoes.md) · [Read a placement](Phylogenetic-placement.md)

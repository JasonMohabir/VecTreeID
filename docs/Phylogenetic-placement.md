# Phylogenetic placement

A perfect match can leave several branches plausible. The [fragment you sequenced](Mosquitoes.md#what-a-short-fragment-can-miss) may contain no differences that reliably separate close relatives. Placement shows how the evidence is distributed across a reference tree.

## Three barcodes from the field

A mosquito sequence matched a *Culex quinquefasciatus* reference perfectly. A plant sequence matched **three** passionflower references equally well. In both cases, the tree helped the authors decide how precise a name the evidence could support.

![Three reference phylogenies. The COX1 top hit at 100% identity resolved to the Culex pipiens complex, the cytb hit at 98% to the genus Gallus and three rbcL hits at 99% to the genus Passiflora.](field-phylogenies.png)

[Open the full-resolution comparison](field-phylogenies.png) · [See placement weights in the published figure](study-figure-6.jpg)

**How to read the trees.** Each tip represents a named reference sequence. The red diamonds mark the closest sequence matches. The green labels give the authors’ assignments using the full reference trees. The percentages describe identity over the aligned sequence. They cannot tell us the probability that a species name is correct.

- **Mosquito.** Find the two tips labeled *Culex quinquefasciatus*. The lower one shares its nearest fork in this view with a *Culex pipiens* reference. The authors retained the [species complex](Mosquitoes.md).
- **Blood meal.** The closest chicken match shares the genus *Gallus* with *G. sonneratii*. [The blood-meal result](Cytb-and-16S.md#how-specific-is-the-chicken-identification) stops at that genus.
- **Plant.** Three red diamonds mark the tie. Each reference belongs to [*Passiflora*](Plant-DNA.md#can-we-name-the-flower), so the genus is clear even though the species remains open.

*Adapted from [Lima-Cordón et al. (2025), Figure 6A–C](https://doi.org/10.1111/1755-0998.14088) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Each tree retains four selected tips. The redraw omits branch lengths and placement weights. The three examples concern separate sequences. The illustrations are AI-generated.*

## Read the tree

![One query is tested on A and B. The two retained branches have relative weights of 0.58 and 0.42. Their shared taxonomic label is Complex AB.](placement.gif)

[Still image](placement.png) · *Invented example. The weights are for teaching.*

1. **Start at the tips.** A, B and C are named reference sequences. A and B belong to the same species complex. The node where their branches meet represents their common ancestor.
2. **Try the query on different branches.** The query is one unknown sequence. Placement evaluates alternative attachment points while leaving relationships among references fixed. Each point in the animation is a different hypothesis about that same query.
3. **Compare the fits.** Under the chosen model, attaching the query to A accounts for 0.58 of the relative weight and B accounts for 0.42. C contributes essentially none.
4. **Read both lineages.** Retaining A alone would discard substantial support for B. The most specific name covering both is Complex AB. That is the label to report.

## What does a likelihood weight mean?

For each candidate edge $e$, let $\ell_e$ be the log likelihood of the alignment with the query attached there. A likelihood weight ratio compares that fit to the alternatives in the evaluated set $E$.

$$
w_e = \frac{\exp(\ell_e - \ell_{\max})}{\sum_{j \in E} \exp(\ell_j - \ell_{\max})}
$$

Subtracting the largest log likelihood keeps the calculation numerically stable. Before filtering, the weights sum to one over the alternatives compared. A twofold difference in likelihood gives weights of two thirds and one third if there are only two alternatives.

These weights depend on the alignment, reference tree and model. If a close relative is missing, its branch never enters the denominator. A weight near one can coexist with an incomplete reference library. See [Matsen et al. on placement likelihoods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3098090/) and [Barbera et al. on EPA-ng](https://doi.org/10.1093/sysbio/syy054).

## How VecTreeID turns edges into a name

In bundled COX1 runs, EPA-ng returns a filtered set of placements. The bundled configuration requests cumulative weight 0.99 and caps the output at 50 placements. Filtering and the cap can leave less weight in the file. **0.99 is a retention setting. It gives no guarantee of 99% species accuracy.**

For each returned edge, VecTreeID collects the reference tips below that edge. An internal edge can contribute several tips even if it is the only retained placement. The program looks up their taxonomic lineages and reports the deepest entry they share. This is a taxonomic summary of the retained tips. The monophyly check is reported separately.

**Try changing the example.** Suppose A and B were two reference sequences from the *same* species. Would two plausible edges still force a complex-level result? No. If both descendant sets share the species name, the assignment can remain at species level.

[Read the paper's three examples](Mosquitoes.md#three-placements-from-the-paper) · [Why gene trees can disagree](Species-concepts.md) · [Output files](Reading-results.md)

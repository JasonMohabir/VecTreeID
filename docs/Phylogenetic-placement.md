# Phylogenetic placement

**Where could this sequence belong on the tree?** The sequence we want to identify is the **query**. We already have a tree showing how named reference sequences are related. Phylogenetic placement compares how well the query fits on different branches of that tree.

Start with [one query and two plausible branches](#read-the-tree). Then see [how VecTreeID chooses a name](#how-vectreeid-turns-edges-into-a-name) and [how to read the three field examples](#three-barcodes-from-the-field).

## Read the tree

In this invented example, species A and B belong to a group of closely related species called **Complex AB**. Species C falls outside that group. Watch the query move. Which name still fits at both positions?

![One query is tested on A and B. The two retained branches have relative weights of 0.58 and 0.42. Their shared taxonomic label is Complex AB.](placement.gif)

[Still image](placement.png) · *The tree and weights are hypothetical.*

1. **Find the tips on the right.** Each tip represents a reference sequence. Follow A and B to the left. The fork where their branches meet represents their most recent common ancestor.
2. **Follow the query.** Each position shows a possible attachment point for the same sequence. The relationships among the references stay fixed.
3. **Compare the weights.** Branch A fits best with a weight of 0.58. B also has substantial support at 0.42. C has almost none.
4. **Read the name that covers both placements.** Choosing species A would leave out the possibility of B. Keeping both leads to **Complex AB**.

## What does a likelihood weight mean?

A **likelihood** measures how well a proposed placement explains the aligned sequences under a model of evolution. To get each branch's **weight**, divide its likelihood by the sum of the likelihoods for all branches compared. Before filtering, the weights sum to one.

Suppose there are only two possible placements and the first has twice the likelihood of the second. Divide the total support into three equal parts. The first gets two thirds and the second gets one third.

### Reading the formula

An **edge** is a branch. Let $E$ be the set of edges compared, $\ell_e$ the log likelihood for edge $e$, and $\ell_{\max}$ the largest log likelihood in the set. The likelihood weight ratio for edge $e$ is

$$
w_e = \frac{\exp(\ell_e - \ell_{\max})}{\sum_{j \in E} \exp(\ell_j - \ell_{\max})}
$$

The numerator measures the fit of one edge relative to the best fit. The denominator adds those values across all edges compared. Subtracting the same maximum before exponentiation keeps the calculation numerically stable and leaves the ratios unchanged.

**What if a close relative is missing from the tree?** Its branch cannot receive any weight. Even a weight near one tells us only how the placement compares with the available alternatives under this alignment, tree and model. It gives no direct probability that a species name is correct.

[Placement likelihoods in Matsen et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC3098090/) · [EPA-ng in Barbera et al.](https://doi.org/10.1093/sysbio/syy054)

## How VecTreeID turns edges into a name

In a bundled COX1 analysis, two decisions determine the result.

1. **Which placements are kept?** The placement program EPA-ng aims to retain branches whose weights add up to 0.99, with a limit of 50 placements. Filtering and the limit can leave less weight in the output. The 0.99 setting says how much weight to keep. It cannot tell us how often a species call is correct.
2. **Which name covers the retained placements?** For each retained branch, VecTreeID follows the tree toward the tips and collects every reference it reaches. It looks up each reference's taxonomic lineage, the list of groups it belongs to, and reports the most specific name shared by all of them.

**Can one placement still leave two species plausible?** Yes. A single placement on the branch leading to both A and B would include both tips. If two tips represented different samples of the **same species**, even two placements could support that species name.

The separate **monophyly** check asks whether the collected tips include every descendant of their most recent common ancestor. [This check does not change the assignment](guide.md#how-a-label-is-chosen).

## Three barcodes from the field

In the published study, a [mosquito fragment](Mosquitoes.md#what-a-short-fragment-can-miss) matched a reference perfectly, while a plant fragment had three equally good matches. In each panel, compare the **red diamonds** marking the closest matches with the **green label** giving the authors' assignment.

![Three reference phylogenies. The COX1 top hit at 100% identity resolved to the Culex pipiens complex, the cytb hit at 98% to the genus Gallus and three rbcL hits at 99% to the genus Passiflora.](field-phylogenies.png)

[Open the full-resolution comparison](field-phylogenies.png) · [See placement weights in the published figure](study-figure-6.jpg)

The **percent identity** tells you what fraction of aligned bases agree with a reference. The authors used the full trees to assign names. The simplified drawings show selected tips and omit the placement weights.

- **Mosquito.** Find the two tips labeled *Culex quinquefasciatus*. Trace the lower one back to its first fork in this drawing. The other tip at that fork is labeled *Culex pipiens*. [Figure 6A](Mosquitoes.md#read-figure-6a-from-right-to-left) shows why the authors reported the *Culex pipiens* complex.
- **Blood meal.** The closest match was *Gallus gallus*, the chicken. Another reference, *G. sonneratii*, shares only the first part of that name. The [blood-meal assignment](Cytb-and-16S.md#how-specific-is-the-chicken-identification) stops at the genus *Gallus*.
- **Plant.** All three references marked with red diamonds belong to [*Passiflora*](Plant-DNA.md#can-we-name-the-flower). The authors could name the genus even though the species remained uncertain.

*Adapted from [Lima-Cordón et al. (2025), Figure 6A–C](https://doi.org/10.1111/1755-0998.14088) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Each tree shows four selected reference tips for a separate query. Branch lengths are omitted. The illustrations are AI-generated.*

[Compare the three results](Mosquitoes.md#three-placements-from-the-paper) · [Why gene trees can disagree](Species-concepts.md) · [Output files](Reading-results.md)

# Species concepts

**What would persuade you that two mosquitoes belong to different species?** A difference in appearance, a barrier to gene flow and a split in a genealogy each tell us something different. They need not appear at the same point in a population's history.

## Can this fragment tell the species apart?

Suppose two species differ at several sites in one gene. A short amplicon might fall entirely between those sites. Both species would then match the sequenced bases perfectly. This is a question about **which differences we observed**, even if the species boundaries themselves are clear.

![The sample covers eight identical positions. Two differences between the reference sequences fall outside the fragment.](fragment.png)

*Invented sequences. [Watch the comparison](Mosquitoes.md#what-a-short-fragment-can-miss) and see how it relates to the published mosquito result.*

In [Figure 6A](study-figure-6.jpg), the best match was *Culex quinquefasciatus* at 100% identity. The tree still supported several placements within the *Culex pipiens* complex. A more complete account also has to consider the history of that locus. Even an entire gene can have a genealogy that differs from the history of the species.

## Three ways to ask the question

| Perspective | Evidence to look for | Where interpretation gets difficult |
| --- | --- | --- |
| Biological species concept | Reproductive isolation between populations | Populations may be geographically separated, and some lineages exchange genes after they diverge. |
| Phylogenetic species concepts | A group that can be consistently diagnosed or, in some formulations, an exclusive branch of a genealogy | A young species may still share ancestral variants with its relatives. A geographically structured population may also form a distinctive cluster. |
| General lineage concept | Evidence that populations are evolving separately through time | Different traits and loci can reveal that separation at different times. |

[De Queiroz (2007)](https://doi.org/10.1080/10635150701701083) explains why diagnosability, monophyly and reproductive isolation can be useful evidence even when they disagree.

## Why take a phylogenetic approach here?

A museum specimen or a short sequence cannot tell us directly which populations interbreed. A reference tree lets us ask a narrower question that another researcher can check. **Which named lineages are consistent with this sequence?** We can inspect the reference tips, compare alternative placements and report the name they share.

That is a reason to use phylogenetic evidence for identification. Species delimitation asks a larger question about where independently evolving lineages begin and end. VecTreeID uses existing names. It does not establish new species boundaries or test reproductive isolation.

## One species history, several gene histories

![A and B are sister species. Their two gene copies enter the older population separately. The copy from A joins C first, giving a different gene tree.](lineages.gif)

[Still image](lineages.png) · *Hypothetical example of incomplete lineage sorting.*

Read upward, back in time. The shaded branches follow populations. The colored lines follow single copies of a gene. A dot marks a **coalescence**, the shared ancestral copy of two gene lineages.

A and B share a more recent population ancestor than either shares with C. Their copies have only a short time together before they enter the older population. If those copies remain distinct, any pair of the three lineages can meet first. In this example A and C do. **The gene tree differs from the species tree even without hybridization.**

For one sampled copy per species in a simple three-species coalescent model with no migration and a randomly mating ancestral population, let $t$ be the length of that short internal branch in coalescent units. The probability that A and B fail to coalesce on it is $e^{-t}$. Two of the three possible first pairs in the older population give a discordant tree.

$$
P(\text{discordant gene tree}) = \frac{2}{3} e^{-t}
$$

As $t$ approaches zero, the three possible trees become equally likely. This is a model prediction, separate from the placement weights for an individual sequence. [Degnan and Rosenberg (2009)](https://pubmed.ncbi.nlm.nih.gov/19307040/) review the distinction.

## A different route to the same pattern

**Introgression** occurs when hybridization and subsequent reproduction move genetic material across population boundaries. In the *Culex pipiens* complex, [Dumas et al. (2013)](https://pubmed.ncbi.nlm.nih.gov/24006922/) found evidence consistent with mitochondrial transfer among members. COX1 is mitochondrial. Its genealogy can therefore track a different history from much of the nuclear genome.

In a separate African *Anopheles* study, [Fontaine et al. (2015)](https://pubmed.ncbi.nlm.nih.gov/25431491/) showed extensive introgression across autosomes, with a different history on much of the X chromosome. Neither study diagnoses the cause of ambiguity in any particular VecTreeID specimen.

**A useful test of a claim.** If two mosquitoes share a barcode, could shared ancestry, gene flow, limited sequence variation or incomplete reference sampling explain it? Keep those possibilities open until independent evidence distinguishes them.

[Return to the Culex case](Mosquitoes.md) · [Read a placement](Phylogenetic-placement.md)

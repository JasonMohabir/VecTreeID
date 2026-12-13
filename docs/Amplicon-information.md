# Amplicon information

**What do 100 more bases per read tell us?** Imagine two candidates that match every base you can see. A single difference in the unread middle could separate them. If the middle is identical, reading all of it leaves you with the same two candidates.

[Try the explorer](#try-the-comparison) · [Compare three loci](#three-loci-with-the-same-length) · [Calculate the bits](#measuring-information-in-bits) · [Return to the field study](#what-happened-in-the-field-study)

## Which bases are visible?

A **locus** is a region of the genome. An **amplicon** is the DNA segment copied from that region. A **read** is the sequence observed from one end. With paired reads, the two observations come from opposite ends of the same fragment.

We compare two configurations, [iSeq 100 at 2 × 150 bp](https://www.illumina.com/systems/sequencing-platforms/iseq/specifications.html) and [MiSeq v2 at 2 × 250 bp](https://www.illumina.com/systems/sequencing-platforms/miseq/specifications.html). The number after × is the nominal length of **each** read. MiSeq supports several lengths, including 2 × 300 bp with v3 chemistry.

![The forward and reverse primer regions flank a target. Reads point inward from the two ends.](brand/social-preview.png)

*Amplicon structure, drawn schematically. The following examples count positions on an invented 400-base span. They assume the full read lengths are usable on that span, with known coordinates, no errors and no trimming. Real usable lengths can be shorter.*

![On a 400-base span, paired 150-base reads leave positions 151–250 unseen. Paired 250-base reads cover those positions twice.](read-spans.png)

| Observation | Positions seen, numbered from 1 | Distinct positions |
| --- | --- | ---: |
| One 150-base read | 1–150 | 150 |
| One 250-base read | 1–250 | 250 |
| iSeq 100, 2 × 150 | 1–150 and 251–400 | 300 |
| MiSeq v2, 2 × 250 | 1–250 and 151–400 | 400 |

**Why do 200 extra base calls reveal only 100 new positions?** Each longer read enters the same 100-base gap from a different side. The second observation can help confirm a noisy base. In this error-free model, seeing it twice supplies the same evidence about the label.

For a span of length *L* and two reads of length *r* ≤ *L*, the number of distinct positions is **min(*L*, 2*r*)**. The unread gap is **max(0, *L* − 2*r*)** and the overlap is **max(0, 2*r* − *L*)**. Joining two nonoverlapping reads in a file cannot recover the missing bases.

## Three loci with the same length

Each invented locus has four equally likely taxon labels and one fixed sequence per label. Only two sites vary. In the table, **AC** means A at the first site and C at the second, even when those sites are hundreds of bases apart.

| Example locus | Variable positions | Label 1 | Label 2 | Label 3 | Label 4 |
| --- | --- | --- | --- | --- | --- |
| Middle site | 80 and 200 | AC | AT | GC | GT |
| End site | 80 and 360 | AC | AT | GC | GT |
| Redundant site | 80 and 200 | AC | AC | GT | GT |

![Three examples with four equally likely labels. Longer pairs resolve the labels only when a previously unseen site separates them.](amplicon-bits.gif)

*Green shows covered positions. A filled diamond marks an observed variable site. An open diamond marks a missed site. Labels above the same underline have identical observations.*

**Middle site.** Suppose the true label is 1. The 2 × 150 reads reveal A at position 80 and miss position 200. Labels 1 and 2 match **300 of 300** observed positions. The 2 × 250 reads also reveal C at 200, leaving only label 1. The top identity stays at 100% even as the number of matching labels falls from two to one.

**End site.** Move the second difference to position 360. A single 250-base read from the left misses it. The shorter paired reads see both 80 and 360. Here, **two 150-base reads distinguish more labels than one 250-base read**. Extending both ends to 250 adds no further distinction.

**Redundant site.** Position 200 varies, but it separates exactly the same groups as position 80. Even the complete 400-base sequence leaves labels 1 and 2 identical, and labels 3 and 4 identical. Counting variable sites alone would miss this redundancy.

### Try the comparison

[Open the offline explorer file](amplicon-information.html). On GitHub, choose **Download raw file**, then open the saved HTML file in a browser. It runs locally with the four invented labels.

1. Leave **Middle site** selected and switch from 150 to 250. Watch the two groups split into four.
2. Choose **End site** and change **Both ends** to **Left**. Position 360 disappears.
3. Choose **Redundant site**. Observe that the labels stay paired even when you can see both sites.

## Measuring information in bits

Let *S* be the unknown label and *Y* the bases you observe, considering the two ends together. **Entropy** measures uncertainty before the observation. One bit is the uncertainty in a choice between two equally likely possibilities.

> **H(S) = −Σ<sub>s</sub> p(s) log₂ p(s)**

Four equally likely labels give **H(S) = log₂ 4 = 2 bits**. To calculate the uncertainty that remains, group labels with identical observations. Within each group, rescale their probabilities to sum to one. Average the group entropies using each group's probability.

> **H(S | Y) = Σ<sub>y</sub> p(y) H(S | Y = y)**
>
> **I(S; Y) = H(S) − H(S | Y)**

The second expression is **mutual information**, the average reduction in uncertainty about the label. At the middle-site locus with 2 × 150, seeing A leaves labels 1 and 2. Seeing G leaves 3 and 4. Either way, one fair two-way choice remains. The observation supplies **2 − 1 = 1 bit**.

| Information about the label | Left 150 | Left 250 | 2 × 150 | 2 × 250 | Gain from longer pairs |
| --- | ---: | ---: | ---: | ---: | ---: |
| Middle site | 1 bit | 2 bits | 1 bit | 2 bits | **1 bit** |
| End site | 1 bit | 1 bit | 2 bits | 2 bits | **0 bits** |
| Redundant site | 1 bit | 1 bit | 1 bit | 1 bit | **0 bits** |

### What does an extra base contribute?

Call the observations from the shorter pair *Y* and the newly visible positions *Z*. Because the longer observation includes the shorter one, the [chain rule for mutual information](https://web.stanford.edu/class/ee376a/files/2017-18/lecture_3.pdf#page=5) gives

> **ΔI = I(S; Y, Z) − I(S; Y) = I(S; Z | Y).**

In words, ask which labels the new bases can still separate **after** seeing the old ones. At the redundant locus, C and T at position 200 are equally frequent. The base has one bit of entropy on its own. Once site 80 is known, the base is predictable and adds **zero** bits.

### What if one label is more likely?

In the explorer, choose **Middle site**, **Both ends** and **Unequal**. Suppose the prior probabilities for labels 1–4 are 45%, 5%, 45% and 5%. Seeing A at site 80 leaves labels 1 and 2 with probabilities 90% and 10%. Seeing G gives the same proportions for 3 and 4.

> **H(S | Y) = −0.9 log₂ 0.9 − 0.1 log₂ 0.1 ≈ 0.469 bits.**

Seeing site 200 resolves the last choice in this model. Its gain is now **0.469 bits**, even though the coordinates and sequences stayed the same. The weights here are invented. Counts of records in a reference database need not represent taxon frequencies in the field.

## What happened in the field study?

[Lima-Cordón et al. (2025), §§2.3 and 2.5](https://doi.org/10.1111/1755-0998.14088) used **MiSeq 2 × 250 bp**. The authors reported overlapping reads for cytb, 16S and rbcL, and nonoverlapping reads for COX1 and ITS2. The 400-base illustration above is a separate thought experiment. The paper did not compare iSeq and MiSeq head to head.

In [Figure 6A](Mosquitoes.md#read-figure-6a-from-right-to-left), a COX1 fragment matched a *Culex quinquefasciatus* reference at 100% identity. Several placements remained plausible within the *Culex pipiens* complex. The study cannot tell us whether additional bases would have resolved that particular sample. Close relatives can share a sequence even across a fully observed locus.

**Percent identity** describes a particular alignment. **Information in bits** describes how well the observations distinguish labels on average under a specified model. **Placement weights** compare support for branches on a reference tree. VecTreeID does not report the illustrative bit values as confidence scores.

[Derive a limit on accuracy](Information-limits.md) · [Compare sequencing technologies](Genomic-equity.md#what-different-technologies-can-reveal) · [Study sources](Study-notes.md)

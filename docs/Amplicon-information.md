# Amplicon information

**Two candidates match every base you can see. Would a longer read tell them apart?** It depends on where they differ. In this example, keep your eye on position **200**. First ask whether you can see it. Then ask whether it tells you anything new.

[Compare three loci](#three-loci-with-the-same-length) · [Try the explorer](#try-the-comparison) · [Calculate the bits](#measuring-information-in-bits) · [Return to the field study](#what-happened-in-the-field-study)

## Which bases are visible?

A **locus** is a region of the genome. An **amplicon** is a stretch of DNA copied from that region. A **read** is a sequence of DNA letters, or bases, recorded by the sequencer. The two arrows below show **paired reads** starting at opposite ends of one fragment.

![The forward and reverse primer regions flank the target. The two read arrows point inward.](brand/social-preview.png)

Read **2 × 150** as “two reads of 150 bases each.” We compare [iSeq 100 at 2 × 150 bp](https://www.illumina.com/systems/sequencing-platforms/iseq/specifications.html) with [MiSeq v2 at 2 × 250 bp](https://www.illumina.com/systems/sequencing-platforms/miseq/specifications.html). These are two configurations. MiSeq also supports other lengths.

**Follow the arrows on the same 400-base fragment.** We number positions from 1 on the left to 400 on the right. This invented example assumes we know exactly where each read starts and every base is usable and correct.

![Paired 150-base reads miss positions 151–250. Paired 250-base reads cover those same positions twice.](read-spans.png)

| Reads | Positions seen from the left | Positions seen from the right | Different positions seen |
| --- | --- | --- | ---: |
| 2 × 150 | 1–150 | 251–400 | 300 |
| 2 × 250 | 1–250 | 151–400 | 400 |

The shorter reads leave a **gap** of 100 bases. The longer reads **overlap** by 100 bases. Position 200 goes from unseen to seen twice.

**Why do 200 extra base calls reveal only 100 new positions?** Both reads extend into the same middle stretch. Seeing a base twice can help check an uncertain reading. Here we assume perfect readings, so the second copy adds no information.

<details>
<summary>Calculate the gap or overlap for any fragment length</summary>

Let <i>L</i> be the fragment length and <i>r</i> the length of each read, with <i>r</i> ≤ <i>L</i>. The two reads together give 2<i>r</i> base calls.

- Distinct positions seen = min(<i>L</i>, 2<i>r</i>).
- Unread positions between the reads = max(0, <i>L</i> − 2<i>r</i>).
- Positions seen twice = max(0, 2<i>r</i> − <i>L</i>).

When 2<i>r</i> = <i>L</i>, the reads meet exactly. Joining reads in a file cannot recover unseen bases.

</details>

## Three loci with the same length

Imagine four possible species, labeled **1, 2, 3 and 4**. Each is equally likely. At each invented locus, each species has one fixed 400-base sequence. Only two positions, called **sites**, vary among them.

Start with the first row. **AC** means A at position 80 and C at position 200. All 398 other positions agree across the four labels.

| Example locus | Two sites | Label 1 | Label 2 | Label 3 | Label 4 |
| --- | --- | --- | --- | --- | --- |
| Middle site | 80 and 200 | AC | AT | GC | GT |
| End site | 80 and 360 | AC | AT | GC | GT |
| Redundant site | 80 and 200 | AC | AC | GT | GT |

**Middle site.** Suppose the sample comes from label 1. The shorter pair sees A at site 80. That rules out 3 and 4. Labels 1 and 2 both match **300 of 300** observed bases. The longer pair also sees C at site 200, which rules out 2. The best match stays at **100% identity** while the number of possible labels falls from two to one.

**End site.** Move the second difference to site 360. Can the shorter pair see it? Yes. The right read covers 251–400. Even a 250-base read from the left alone would miss it. Here, two short reads distinguish all four labels.

**Redundant site.** In the last row the second site is back at 200. Every A at 80 goes with C at 200. Every G goes with T. Knowing the first letter already tells you the second. Even the full fragment leaves 1 tied with 2 and 3 tied with 4.

Watch which labels share an underline. They look identical over the green positions. A filled diamond marks a site we can see. An open diamond marks one we miss.

![Longer reads split the two pairs only in the middle-site example. The end site is already visible and the redundant site repeats the first distinction.](amplicon-bits.gif)

### Try the comparison

[Open the explorer file on GitHub](amplicon-information.html), choose **Download raw file**, then open the saved HTML file in a browser. It works offline.

1. Start with **Middle site**, **Both ends** and **150**. Which letter would separate labels 1 and 2? Select **250** to check.
2. Switch to **End site**. Choose **Left**, then **Both ends**. Which read sees site 360?
3. Keep **Both ends** and select **Redundant site**. Why do two labels still match when all 400 positions are visible?

## Measuring information in bits

**One bit** resolves a choice between two equally likely possibilities. Four equally likely labels take two such choices. First, which pair? Then, which member of the pair?

At the middle-site locus, the shorter reads answer only the first question. The longer reads answer both. We can write that reasoning as a subtraction.

| Middle site | Uncertainty before reading | Average uncertainty left | Information gained |
| --- | ---: | ---: | ---: |
| 2 × 150 | 2 bits | 1 bit | **2 − 1 = 1 bit** |
| 2 × 250 | 2 bits | 0 bits | **2 − 0 = 2 bits** |

Let *S* be the true label and *R* the bases observed across the reads. **Entropy** *H(S)* measures the initial uncertainty. **Conditional entropy** *H(S | R)* measures how much uncertainty remains on average after seeing the reads. Read the vertical bar as “given.”

> **Information gained = initial uncertainty − average uncertainty left**
>
> **I(S; R) = H(S) − H(S | R)**

This average gain is called **mutual information**. Compare the two paired-read columns below. All three loci gain the same 100 positions when both reads get longer. Only the first gains a bit.

| Locus | Left 150 | Left 250 | 2 × 150 | 2 × 250 | Gain from longer pairs |
| --- | ---: | ---: | ---: | ---: | ---: |
| Middle site | 1 bit | 2 bits | 1 bit | 2 bits | **1 bit** |
| End site | 1 bit | 1 bit | 2 bits | 2 bits | **0 bits** |
| Redundant site | 1 bit | 1 bit | 1 bit | 1 bit | **0 bits** |

<details>
<summary>Calculate entropy from the label probabilities</summary>

Let <i>p(s)</i> be the probability of label <i>s</i> before seeing the reads. The symbol Σ means “sum over the possibilities.” Using base 2 gives bits.

> **H(S) = −Σ<sub>s</sub> p(s) log₂ p(s)**

Four equal probabilities give −4 × ¼ × log₂(¼) = 2 bits. For the shorter pair in the first row, half the samples show A and half show G at site 80. Each outcome leaves two equally likely labels, or 1 bit.

> **H(S | R) = Σ<sub>r</sub> p(r) H(S | R = r)**

For each possible observation <i>r</i>, use the probabilities of the labels that remain and weight their entropy by how often that observation occurs. Here the average is ½ × 1 + ½ × 1 = 1 bit.

</details>

### What does an extra base contribute?

Once we know the shorter reads *R*, how much more do the newly visible bases *Z* tell us about *S*? In this model the longer reads retain all the positions covered by the shorter ones. The [chain rule for mutual information](https://web.stanford.edu/class/ee376a/files/2017-18/lecture_3.pdf#page=5) gives

> **ΔI = I(S; R, Z) − I(S; R) = I(S; Z | R).**

At the redundant locus, C and T at position 200 are equally frequent. That letter has one bit of uncertainty on its own. Once you know site 80, you can predict it perfectly. Reading site 200 adds **zero bits**.

### What if one label is more likely?

In the explorer, choose **Middle site**, **Both ends**, **150** and **Unequal**. The **prior** is the probability of each label before reading any bases. Here we give labels 1–4 probabilities of 45%, 5%, 45% and 5%.

Seeing A at site 80 leaves labels 1 and 2. Their probabilities add up to 45% + 5% = 50%. Among samples with A, label 1 has probability 45/50 = **90%** and label 2 has 5/50 = **10%**. Seeing G gives the same split for labels 3 and 4.

> **H(S | R) = −0.9 log₂ 0.9 − 0.1 log₂ 0.1 ≈ 0.469 bits.**

Site 200 still resolves the final choice. This time it adds only **0.469 bits** because we were already more confident in one member of each pair. We invented these probabilities. The number of records for each species in a reference database may poorly reflect its frequency in the field.

## What happened in the field study?

[Lima-Cordón et al. (2025), §§2.3 and 2.5](https://doi.org/10.1111/1755-0998.14088) used **MiSeq 2 × 250 bp**. They reported overlapping reads for cytb, 16S and rbcL, and nonoverlapping reads for COX1 and ITS2. They did not compare iSeq and MiSeq head to head.

In [Figure 6A](Mosquitoes.md#read-figure-6a-from-right-to-left), a COX1 fragment matched a *Culex quinquefasciatus* reference perfectly. Several placements remained plausible within the *Culex pipiens* complex. The example above shows how a gap *could* leave species tied. The study leaves open whether more bases would have resolved that mosquito.

| Measure | Question it answers |
| --- | --- |
| Percent identity | What percentage of the aligned bases agree with this reference? |
| Placement weight | How much support does this branch receive relative to the alternatives? |
| Mutual information | On average, how much do the observations reduce uncertainty under our model? |

The bits in this lesson are teaching examples. VecTreeID does not report them as confidence scores.

[How accurate could a classifier be?](Information-limits.md) · [Compare sequencing technologies](Genomic-equity.md#what-different-technologies-can-reveal) · [Study sources](Study-notes.md)

# Information limits

**How often can a method be right if two species look identical in the reads?** Suppose you must choose one of four equally likely labels. You can see which pair the sample belongs to, but both members of that pair fit equally well. Even the best method will be right only half the time.

That 50% depends on the assumptions. We can see exactly which ones matter by changing them one at a time.

[Compare the reads](Amplicon-information.md) · [Why the reads set a limit](#the-data-processing-inequality) · [Return to the mosquito](#why-a-complex-can-be-the-right-answer)

## An exact limit from indistinguishable labels

In the [middle-site example](Amplicon-information.md#three-loci-with-the-same-length), the shorter pair of reads covers position 80 and misses 200. All the other visible positions agree across the four labels.

![An A leaves labels 1 and 2 tied. A G leaves labels 3 and 4 tied. Each choice has a one in two chance of being right.](limits.png)

Follow the upper path. If you see **A**, you can rule out 3 and 4. You still have to guess between 1 and 2. If you see **G**, the same problem arises with 3 and 4. Either way, your chance of getting the label right is **1 in 2**.

Now let a **classifier** be any rule that takes the reads and returns one label. Assume the labels are equally likely, each has one fixed sequence, and every read covers the same positions without errors.

> **Best possible accuracy = number of distinct observations ÷ number of labels = m/K.**

Here *m* = 2 observations (A or G) and *K* = 4 labels. The longer reads also reveal site 200. At the middle locus the four possible observations become AC, AT, GC and GT. Each belongs to a single label.

| Example locus | 2 × 150 | 2 × 250 | All 400 positions | Why? |
| --- | ---: | ---: | ---: | --- |
| Middle site | 2/4 | 4/4 | 4/4 | Site 200 breaks both ties. |
| End site | 4/4 | 4/4 | 4/4 | The short pair already sees site 360. |
| Redundant site | 2/4 | 2/4 | 2/4 | Both sites divide the labels into the same pairs. |

Each fraction gives the highest possible accuracy in this invented example. Measuring accuracy on real specimens requires independent evidence of their identities.

<details>
<summary>Proof for any number of equally likely labels</summary>

Group the labels that give identical reads. A group of <i>k</i> labels occurs with probability <i>k/K</i>. Within it, each label has probability <i>1/k</i>. The best possible contribution from this group to overall accuracy is therefore

> (k/K) × (1/k) = 1/K.

Summing over <i>m</i> groups gives <i>m/K</i>. Choosing any member of each group attains that accuracy. Randomly breaking ties cannot improve it.

</details>

**What if one label is more common?** In the [unequal example](Amplicon-information.md#what-if-one-label-is-more-likely), 90% of the samples with A belong to label 1 and 90% of those with G belong to label 3. Always choosing 1 for A and 3 for G gives 90% accuracy. The reads are the same. The improvement comes from knowing how common each label is. The rule misses every specimen from labels 2 and 4.

<details>
<summary>The general rule for unequal probabilities or noisy reads</summary>

Let <i>S</i> denote the true label and <i>R</i> the observation. For each possible observation <i>r</i>, pick the most probable label. Multiply its chance of being correct by the probability of seeing <i>r</i>, then add over observations. For discrete reads, this gives

> Best accuracy = Σ<sub>r</sub> max<sub>s</sub> P(S = s, R = r).
>
> Minimum error = 1 − best accuracy.

In the unequal example the two winning combinations are label 1 with A and label 3 with G. Each accounts for 45% of all samples, giving 45% + 45% = 90%.

</details>

## The data processing inequality

**Could better software recover a difference that the reads missed?** Follow the information from specimen to report.

| Stage | Symbol | What can be lost? |
| --- | --- | --- |
| True label | *S* | This is what we want to learn. |
| Full amplicon | *M* | Two species may share the whole stretch of DNA. |
| Reads | *R* | An informative position may be missed or misread. |
| Report | *T* | A summary may combine groups the reads could separate. |

Suppose that once we know the full sequence, the label tells us nothing more about how the instrument will read it. Suppose also that the report uses only the reads and a fixed reference set. These assumptions give a **Markov chain**.

> **S → M → R → T**

[Mutual information](Amplicon-information.md#measuring-information-in-bits) measures how much we learn about the label on average. Read the next line from left to right. The report can tell us at most as much as the reads, and the reads at most as much as the full sequence. The initial uncertainty is *H(S)*.

> **I(S; T) ≤ I(S; R) ≤ I(S; M) ≤ H(S).**

This is the [data processing inequality](https://web.stanford.edu/class/ee376a/files/2017-18/lecture_3.pdf#page=5). Better software can retain distinctions that a cruder summary discards. Adding collection location, morphology or a second marker gives the classifier new evidence and changes the comparison.

<details>
<summary>Proof using the chain rule</summary>

Consider what we learn from the reads and the report together. If we already have the reads, a report based only on those reads adds no information about the label. So <i>I(S; T | R) = 0</i>.

> I(S; R, T) = I(S; R) + I(S; T | R) = I(S; R).

Start with the report instead. The reads can add information because the report may have omitted a distinction.

> I(S; R, T) = I(S; T) + I(S; R | T) ≥ I(S; T).

Both lines describe the same quantity. Comparing them gives <i>I(S; T) ≤ I(S; R)</i>. Repeat the argument for the full sequence and the reads to get the next inequality. Information about a label cannot exceed its initial entropy.

</details>

## When only the uncertainty is known

Suppose we know there are four labels and one bit of uncertainty remains. We no longer know which labels tie. Can we still rule out a claim of 99% accuracy?

**Yes.** [Fano’s inequality](https://web.stanford.edu/class/ee376a/files/lecture_11.pdf#page=1) tells us that the error rate must be **at least 18.9%** in this case. That is a lower bound. Knowing exactly how the four labels formed two equal pairs let us prove a stronger result in the earlier example. The minimum error there was **50%**.

<details>
<summary>Where does 18.9% come from?</summary>

Let <i>p</i> be the error probability when predicting one of <i>K</i> labels from the reads. The binary entropy function <i>h₂(p)</i> measures the uncertainty of a yes-or-no outcome with probability <i>p</i> of “yes.”

> h₂(p) = −p log₂ p − (1 − p) log₂(1 − p)
>
> **H(S | R) ≤ h₂(p) + p log₂(K − 1)**

Imagine correcting a prediction. First say whether it was wrong. That costs at most <i>h₂(p)</i> bits on average. Only when it was wrong do you have to name one of the other <i>K − 1</i> labels. That happens with probability <i>p</i>, giving the second term.

Substitute <i>K</i> = 4 and <i>H(S | R)</i> = 1. The smallest solution to <i>h₂(p) + p log₂ 3 = 1</i> is about 0.1893. Smaller error rates would leave too little uncertainty to account for the observed bit.

</details>

## What changes when reads are noisy?

Consider two equally likely labels that differ at a single visible site. Suppose the instrument sometimes records the other label’s letter, with the same probability *ε* in both directions. At 50% error, either true label produces either letter equally often. Seeing the letter tells us nothing.

| Chance of reading the opposite letter | Information about the label |
| --- | ---: |
| 0% | 1.000 bits |
| 1% | 0.919 bits |
| 10% | 0.531 bits |
| 50% | 0.000 bits |

The observed letter has one bit of uncertainty. Even if we know the true label, the possibility of a reading error leaves *h₂(ε)* bits of uncertainty. Here *h₂* is the binary entropy function defined in the derivation above. Subtracting gives **I(S; R) = 1 − h₂(ε)** bits. The error rates here are hypothetical.

## Why a complex can be the right answer

Return to the upper path in the diagram. “Label 1 or 2” is always correct when we see A in that model. Choosing just one of them is correct half the time. **The two answers make claims at different levels of detail.**

In the [*Culex pipiens* example](Mosquitoes.md#what-the-culex-result-means), the authors reported a group of related species because several branches fit the sequence. The percentages above do not estimate the odds for that mosquito.

When comparing real reports, ask how often each method names a species, how often those names agree with independent identifications, and how often it reports a broader group or no result. Each question has a different denominator.

[Compare technology and access](Genomic-equity.md) · [Read a placement](Phylogenetic-placement.md) · [Interpret the report](Reading-results.md)

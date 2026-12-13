# Information limits

**Can a better classifier recover what the sequencer missed?** Suppose the only difference between two labels falls in a gap between reads. Every base you observed matches both. A faster search can find that tie sooner. Choosing a single species still requires evidence that distinguishes the two.

[Start with the 150 vs 250 comparison](Amplicon-information.md) · [See why access matters](Genomic-equity.md)

## The data processing inequality

Consider four variables for a randomly chosen specimen.

| Symbol | Meaning | Where uncertainty can enter |
| --- | --- | --- |
| *S* | True taxon label | Several taxa may be plausible before seeing a read. |
| *M* | Sequence of the full amplicon | Close relatives may share this sequence. |
| *R* | Observation from the technology | The read can miss a site or record it incorrectly. |
| *T* | Reported result | A summary can discard distinctions present in the observation. |

Suppose the observation depends on the specimen only through *M*, and the report uses only *R* and a fixed reference set. That gives the Markov chain **S → M → R → T**. The [data processing inequality](https://web.stanford.edu/class/ee376a/files/2017-18/lecture_3.pdf#page=5) implies

> **I(S; T) ≤ I(S; R) ≤ I(S; M) ≤ H(S).**

**Why it holds.** Knowing *R* makes *T* redundant for learning *S* under this model. Expand the same mutual information in two orders.

> I(S; R, T) = I(S; R) + I(S; T | R) = I(S; R)
>
> I(S; R, T) = I(S; T) + I(S; R | T) ≥ I(S; T)

The last term is nonnegative. The same argument applies one step earlier, from the full molecule to the reads.

A better method can preserve more of the information in *R*. If it also uses location, morphology or another marker, the input has changed. Include that extra evidence in the comparison. A classifier can learn that one label is common in a particular place without finding a single distinguishing base there.

## An exact limit from indistinguishable labels

Revisit the [middle-site example](Amplicon-information.md#three-loci-with-the-same-length). The shorter pair sees position 80 but misses 200. Labels 1 and 2 both show A. Labels 3 and 4 both show G.

![Four equally likely labels collapse to two observations. Each observation leaves two labels tied, so the best forced prediction succeeds half the time.](limits.png)

**Claim.** With *K* equally likely labels, one fixed sequence per label and error-free deterministic observations, suppose there are only *m* distinct observed sequences. The best possible accuracy when forced to name one label is **m/K**.

**Proof.** A group of *k* indistinguishable labels occurs with probability *k/K*. Within it the best single guess succeeds with probability *1/k*. The group's contribution is therefore *(k/K)(1/k) = 1/K*. Summing over *m* groups gives *m/K*. Randomly breaking a tie cannot improve that average.

| Locus in the example | Best accuracy at 2 × 150 | Best accuracy at 2 × 250 | Best accuracy with the entire 400 bases |
| --- | ---: | ---: | ---: |
| Middle site | 2/4 | 4/4 | 4/4 |
| End site | 4/4 | 4/4 | 4/4 |
| Redundant site | 2/4 | 2/4 | 2/4 |

These are model limits. None of the fractions measures an instrument's empirical accuracy. A continuous read can close a gap, but it cannot distinguish the two identical sequences at the redundant locus.

For discrete observations with arbitrary prior probabilities and noisy reads, the best rule chooses the most probable label for each observation. Its minimum error is **1 − Σ<sub>r</sub> max<sub>s</sub> P(S = s, R = r)**. With the [90:10 conditional split](Amplicon-information.md#what-if-one-label-is-more-likely), the same two observed groups allow 90% correct guesses. The improved guess rate comes from the prior.

## When only the uncertainty is known

[Fano's inequality](https://web.stanford.edu/class/ee376a/files/lecture_11.pdf#page=1) connects the remaining uncertainty to the probability *p* of a wrong single-label prediction among *K* possibilities.

> **H(S | R) ≤ h₂(p) + p log₂(K − 1)**
>
> h₂(p) = −p log₂ p − (1 − p) log₂(1 − p)

To specify the true label, first say whether the prediction was wrong. That costs at most *h₂(p)* bits on average. When it was wrong, at most *K − 1* alternatives remain. This gives the second term.

For four labels with one bit of uncertainty left, solve **h₂(p) + p log₂ 3 = 1** on the increasing branch. The smallest solution is about **0.1893**. The inequality rules out any forced classifier with less than 18.9% error. Knowing the precise two-pair structure gives the stronger, exact 50% error above.

## What changes when reads are noisy?

Take a single decisive site with two equally probable states. Suppose the observation switches to the opposite state with probability *ε*, symmetrically. Then **I(S; R) = 1 − h₂(ε)** bits. The observation has one bit of entropy, and *h₂(ε)* of that is uncertainty from the error process.

| Hypothetical flip probability | Information about the label |
| --- | ---: |
| 0% | 1.000 bits |
| 1% | 0.919 bits |
| 10% | 0.531 bits |
| 50% | 0.000 bits |

This binary example isolates measurement error. These values are invented and do not describe any named sequencer. In real reads, errors can depend on sequence context and repeated observations can be correlated.

## Why a complex can be the right answer

All the error bounds above assume that the method must name exactly one label. Reporting the [*Culex pipiens* complex](Mosquitoes.md#what-the-culex-result-means) makes a different claim. A broader label can retain the distinction that the data support while leaving the species unresolved.

For a real evaluation, report the fraction given species names, the error rate among those calls against independent labels, and how often the result stops at a complex, genus or higher rank. Keep missing results visible. A high success rate on the easiest cases can coexist with many unresolved specimens.

[Compare technology and access](Genomic-equity.md) · [Read a placement](Phylogenetic-placement.md) · [Interpret the report](Reading-results.md)

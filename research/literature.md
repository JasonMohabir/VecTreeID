# When does phylogenetic placement justify a species name?

**The key experiment is whether placement changes decisions for the better after accounting for a strong distance classifier.** A tree can reveal that several near matches cluster within a single taxon, or that alternatives span distant groups. It can also place a query confidently next to the only sampled member of a poorly represented group. Those outcomes need different decisions.

This review concerns classification of a single observed insect COI sequence, also called COX1. It distinguishes published evidence, mathematical consequences of explicit assumptions and proposed experiments. The proposed scores and tests below have no claim to field validation.

[Read the measured results](FINDINGS.md) · [Run the experiment](README.md)

## 1. What could any classifier recover?

Fix the reference collection $D$, including the label dictionary, and a population of queries. Let $S$ be true species, $X$ the observed characters and their observation mask, and $Z$ the placement output. Define $p_s(x)=P(S=s\mid X=x,D)$. If placement uses only $X,D$ and independent algorithmic randomness, then

$$
I(S;Z\mid D)\le I(S;X\mid D).
$$

The chain rule proves this immediately. Conditional on $X,D$, the placement adds zero information about $S$. Conditional on $Z,D$, the remaining information in $X$ is nonnegative. A tree may still improve on a *summary* of $X$, such as its nearest distance. With baseline features $B$, the reduction in optimal expected logarithmic loss from adding $Z$ is exactly $I(S;Z\mid B,D)$. This follows by subtracting the two conditional entropies. Measured gains from fitted models also reflect approximation and estimation error.

For a forced choice among all species under unit error loss, write $p_*=\max_s p_s$. Conditioning on the observation yields

$$
R(f)=\underbrace{\mathbb E[1-p_*]}_{\text{irreducible for this evidence}}
+\underbrace{\mathbb E[p_*-p_{f(X)}]}_{\text{decision regret}}.
$$

If names are restricted to represented species, replace the maximum by the maximum over that allowed list. Its resulting minimum risk includes the cost of excluding unavailable names. Two equally likely species with the same distribution of observable characters cannot be separated better than chance. A *single shared sequence* only establishes ambiguity for that observation. Its conditional odds still depend on prevalence and the sequence frequency within each species. [Atyame et al. (2011)](https://doi.org/10.1093/molbev/msr083) found shared mitochondrial haplotypes in the *Culex pipiens* complex. Their finding supplies a plausible mechanism for ambiguity without determining the cause in any specific VecTreeID sample.

For labelled records with normalized weights $a_i$, an empirical oracle can memorize the most heavily weighted label for each distinct observation,

$$
\widehat A_{\rm oracle}=\sum_x\max_s\sum_{i:X_i=x,\,S_i=s}a_i.
$$

Give each record weight $1/N$ for a catalogue average, or $1/(K n_s)$ to weight each of $K$ species equally when species $s$ has $n_s$ records. This is the best forced-choice agreement on those records under those weights. A catalogue containing one unique sequence per species scores perfectly even if it represents little population variation. The oracle gives no estimate of field accuracy. Group records on the *observable* characters at comparable sites. Different amounts of padding or missing data can otherwise manufacture uniqueness. Distinguish literal sequence collisions from pairwise compatibility under missingness. Compatibility need not be transitive.

## 2. How the tree becomes a label

[Lima-Cordón et al. (2025), §§2.4–2.5 and 3.5](https://doi.org/10.1111/1755-0998.14088) report a COX1 collection of 2,859 sequences across 1,325 taxa, a FastTree GTRCAT reference tree, placement and manual inspection of conflicts. Their 1,966 assignments among 1,986 field specimens include 1,533 *Culex pipiens* complex assignments. That measures yield across ranks in the field workflow. It cannot establish the incremental accuracy of COX1 placement over a distance classifier.

For query $x$, let $\ell_e$ denote the optimized log likelihood of an attachment on edge $e$ of a fixed reference tree, and $C$ the edges compared at the relevant scoring stage. The likelihood weight ratio is

$$
w_e=\frac{\exp(\ell_e-\max_{j\in C}\ell_j)}
{\sum_{j\in C}\exp(\ell_j-\max_{k\in C}\ell_k)}.
$$

[EPA-ng](https://doi.org/10.1093/sysbio/syy054) can use a heuristic to choose candidate edges before thorough optimization. The [jplace specification](https://doi.org/10.1371/journal.pone.0031009) distinguishes these likelihood weights from Bayesian posterior fields. Adding the same constant to every log likelihood leaves all weights unchanged. Consequently the weights alone cannot tell whether an alternative outside the model fits better. A concentrated placement can arise beside the closest sampled relative of an absent species. Many weak placements can also all support one name.

In [VecTreeID v0.2.2](https://github.com/JasonMohabir/VecTreeID/blob/v0.2.2/vectreeid/stages.py#L202-L260), EPA-ng receives a cumulative weight target and a 50-placement cap. The [default target is 0.99](https://github.com/JasonMohabir/VecTreeID/blob/v0.2.2/vectreeid/cli.py#L59). The parser takes all descendant leaves of the reported edges and returns the deepest shared taxonomic entry. Monophyly and summed weight are recorded. The [assignment step](https://github.com/JasonMohabir/VecTreeID/blob/v0.2.2/vectreeid/results.py#L45-L56) uses the shared taxon for tree mode. Three restrictions follow.

* **A cumulative edge cutoff can change the rank without changing aggregate taxon support.** In a hypothetical sorted list, A receives .991 and B receives .009. A alone reaches .99. Split A into .985 and .006, leaving B at .009. A and B now enter the retained prefix. The shared label broadens despite identical total weight per taxon. This is a mathematical sensitivity example. It says nothing about how frequently this occurs in real data.
* **An internal edge has two sides.** Under a stationary reversible model, shifting the root while preserving unrooted distances leaves the likelihood unchanged by [Felsenstein’s pulley principle](https://doi.org/10.1007/BF01734359). On a split $\{A_1,A_2\}\mid\{B_1,B_2\}$, the side called descendants can change. A biological rooting could justify an orientation. An arbitrary display root cannot supply that evidence.
* **A retained set can be incomplete.** Check exported weight totals, truncation flags and software normalization against unrestricted output on a diagnostic subset. A sum near one after normalization cannot establish that all plausible edges were scored. Keep candidate search, output filtering and taxonomic aggregation as separate experimental factors.

### A root-independent comparison

Let $z_e$ be the attachment point and $d_T$ the path length on the unrooted reference. For species $s$ represented by tips $R_s$, define

$$
d_{es}=\min_{i\in R_s}d_T(z_e,i), \qquad
q_s=\sum_{e\in E}\tilde w_e\,
\frac{\exp(-d_{es}/h)}{\sum_{t}\exp(-d_{et}/h)},\quad h>0 .
$$

Here $E$ denotes exported edges and $\tilde w_e$ is each weight divided by the retained total. This matches the implementation in [geometry.py](placement/geometry.py). This **proposed proximity score** uses one distance per represented species. At fixed positions and branch lengths, reversing an edge and transforming its attachment coordinate preserves every distance. Splitting an edge's weight among identical attachment points also preserves the score. The minimum avoids duplicate votes at coincident tips, though denser sampling still changes nearest distances, topology and edge weights. The formula allocates all included weight to represented species, so it requires a separate missing-species decision. Use a training-only scale $h$, compare with equal voting among the nearest tied species, and retain the leading absolute distance as a separate feature. Treat unlabelled tips and excluded mass explicitly. Avoid assigning them to an arbitrary named neighbour.

Compare this score with [SATIVA’s rank-wise evidence aggregation](https://doi.org/10.1093/nar/gkw396) and the existing shared-lineage rule on identical placements. Record the weighted pendant length and [pplacer’s normalized expected distance between placement locations](https://doi.org/10.1186/1471-2105-11-538),

$$
\mathrm{EDPL}=\frac{\sum_{e,f}\tilde w_e\tilde w_f d_T(z_e,z_f)}{L_T},
\quad \tilde w_e=w_e\big/\sum_{j\in E}w_j ,
$$

where $L_T>0$ is total tree length. This conditional calculation requires positive retained mass. Report the unscaled numerator as well since reference size changes the denominator. Low EDPL measures local concentration. It cannot detect an absent sister species by itself.

First test changes of root on the **same point placements**. Then hold topology fixed and compare existing lengths with lengths refitted under the placement model. [FastTree 2](https://doi.org/10.1371/journal.pone.0009490) discusses effects of rate approximation on branch lengths. The published GTRCAT description and the extension’s GTR+Γ placement call motivate this check. They do not establish the precise history of a bundled tree. Finally compare unconstrained trees, trees constrained only at independently supported higher ranks, and training-only resampled trees. Recompute placements for these comparisons. Separate name changes, rank changes and error changes. Stability is only useful together with correctness.

## 3. What to borrow from existing classifiers

Two recent results are particularly relevant. [Orsholm et al. (2026), §§2.2 and 3.1–3.4](https://doi.org/10.1111/2041-210X.70358) evaluated arthropod COI across Finnish and German collections. Their EPA-ng workflow used Gappa and several backbone constraints. It performed strongly on COI, yet among approaches with a stopping rule it had the highest COI overclassification under their recommended-threshold comparison. They also distinguished forced decisions from optional predictions. VecTreeID uses a different translation of placements to names. [Fujisawa and Imai (2026)](https://doi.org/10.1002/ece3.73112) found missing-species detection more vulnerable than identification of represented insects to reduced observations and noise. Neither study establishes the best policy for this collection.

| Source | Component worth testing | Limitation in this setting |
|---|---|---|
| [Porter et al. (2014)](https://doi.org/10.1111/1755-0998.12240) and [Porter and Hajibabaei (2018)](https://doi.org/10.1038/s41598-018-22505-4) | Use a smoothed naïve Bayes classifier on short word counts as a fast insect COI baseline. Fit vocabulary and smoothing on training folds. Exclude words spanning unobserved sites. | Overlapping words are dependent. Raw score margins and bootstrap frequencies need validation at each rank. A simplified baseline is not an RDP reproduction. |
| [Murali et al. (2018), IDTAXA](https://doi.org/10.1186/s40168-018-0521-5) | Weight matches by how discriminating a word is across taxa. Track the amount of matching evidence alongside the winning proportion. | The original work evaluated microbial markers. A weighting experiment alone cannot claim IDTAXA performance. |
| [Somervuo et al. (2016)](https://doi.org/10.1093/bioinformatics/btw346) and [2017, PROTAX](https://doi.org/10.1111/2041-210X.12721) | Include an unrepresented child at each taxonomic decision. Simulate missing branches during fitting. Use distances, gaps and placement features as candidate predictors. Multiply conditional probabilities along a path. | An unsequenced named species and an unlisted taxon require different evidence. Their relative frequencies depend on sampling and cannot be learned from a deduplicated library alone. |
| [Zito, Rigon and Dunson (2023), BayesANT](https://doi.org/10.1111/2041-210X.14009) | Compare a prior for new children under each parent with an explicit fixed novelty prior. For a Pitman–Yor model the new-child probability is $(\theta+dK)/(\theta+n)$ given $n>0$ observations and $K$ children, with discount $0\le d<1$ and $\theta>0$. | Reference multiplicity reflects collection effort and curation. Fitting the prior to unique haplotypes changes its meaning. A sensitivity study of the prior leaves the full sequence model untested. |

The [original curation description](https://doi.org/10.1111/1755-0998.14088) includes within-taxon deduplication and manual review of divergent records. This helps remove obvious errors but may also suppress rare valid variants. Preserve source accession, study, specimen, locality where available, taxonomic history and every exclusion reason. Retain contradictory labels for review. A tree disagreeing with an annotation could reflect biological discordance, sparse sampling or a bad label. Automatically deleting all disagreements would favour that same tree in evaluation. [Bergsten et al. (2012)](https://doi.org/10.1093/sysbio/sys037) showed that geographic scope changed observed within- and between-species distances in beetles. A geographic split tests a different problem from randomly hiding reference records.

## 4. Separate correct names, wrong names and restraint

Let $U$ mean the true species is absent from the training reference. Let $A$ be the event that a represented species is named. For one fixed policy define

$$
c=P(A\mid U^c),\quad b=P(A,\text{wrong}\mid U^c),
\quad f=P(A\mid U),\quad \pi=P(U).
$$

Each species call on an absent species is wrong under this action set. Known-species error among calls is $b/c$ when $c>0$. Overall coverage, error among calls and correct species names per query are

$$
C_\pi=(1-\pi)c+\pi f,\qquad
R_\pi=\frac{(1-\pi)b+\pi f}{C_\pi},\qquad
Y_\pi=(1-\pi)(c-b).
$$

Leave $R_\pi$ undefined at zero coverage. For a target error $\alpha$ and $c,f>0$, the largest admissible missing-species fraction, when $\alpha c\ge b$ and $0\le\alpha<1$, is

$$
\pi_{\max}=\frac{\alpha c-b}{\alpha c-b+(1-\alpha)f}.
$$

This follows by solving $R_\pi\le\alpha$. If $\alpha c<b$, even a fully represented population fails the target. When $f=0$ and $c>0$, the conditional error stays $b/c$ while yield falls with $\pi$. Use this as a **sensitivity curve**, conditional on stable within-group performance. The mix of simulated folds supplies no field estimate of $\pi$. A changed mix of difficult relatives or locations can change $b,c,f$ as well. [Lipton et al. (2018)](https://proceedings.mlr.press/v80/lipton18a.html) discuss the class-conditional stability required for label-shift corrections.

**A limit on detecting missing species.** Let $P_K$ and $P_U$ denote the distributions of observable evidence for represented and absent species under the same frozen reference. Total variation is the maximum probability difference over all events. Applying this definition to the event of naming a represented species gives

$$
c-f\le \operatorname{TV}(P_K,P_U).
$$

Hence if the observable distributions coincide, any rule that names 80% of represented queries also names 80% of absent queries. This holds even when all represented species can be distinguished from one another. It explains how strong closed-set performance can coexist with undetectable novelty. Estimating total variation from a sparse catalogue of distinct sequences is a separate problem. Treat the inequality as a limit, not as an estimate of attainable field performance.

For equal costs of wrong names, zero loss for a correct name and cost $a$ for withholding one, [Chow’s rejection rule](https://doi.org/10.1109/TIT.1970.1054406) selects a species only if its full probability is at least $1-a$. For a candidate generated by a frozen classifier, estimate

$$
P(\text{candidate correct}\mid F)
= [1-P(U\mid F)]P(\text{candidate correct}\mid U^c,F),
$$

where $F$ contains only evidence available at prediction time. This factorization avoids conflating missing species with ambiguity among represented ones. For a broader taxon $t$, an explicit alternative loss is $1-P(S\in t\mid F)+\lambda_t$, with a prespecified penalty $\lambda_t$ for lost resolution. Include probability for unrepresented species *inside* that taxon. A single global unknown score cannot provide that allocation. When costs are unspecified, publish separate rank-specific trade-offs. Keep insufficient evidence, explicit novelty and a justified broader taxon as distinct outcomes.

### Falsifiable comparisons

1. **Does the tree add evidence?** Select the nearest species by mismatch rate on common callable positions, retain all cross-species ties, and describe it with distance, gap to the closest different species, coverage and reference support. Compare that candidate's correctness model with and without placement features on exactly the same queries. For the separate task of changing the prediction, count rescues, newly introduced errors, correct calls lost and wrong calls avoided. An agreement rule can avoid errors while losing many good calls.
2. **Does aggregation matter more than the tree?** Hold the placements fixed and vary only aggregation. Test whether the root-independent score eliminates orientation changes and improves correct yield at matched risk. Then vary branch lengths, topology and search independently. A lower flip rate alone does not establish better labels.
3. **Does explicit novelty improve decisions?** Hold out entire species, separating those with and without a represented genus. Compare a pure distance cutoff, an explicit absent-species model and rank-wise prediction. Require fewer false species names at matched represented-species yield. Compare masked, perturbed and unmodified observations within query. Record any extra false novelty among represented taxa.
4. **Do gains survive reference changes?** Repeat on matched queries under balanced reference sampling, sparse congeners, contradictory labels retained and a held-out study or locality where provenance permits. Keep the test labels fixed. Independently verified specimens are necessary to interpret disagreement as biological error.

Build all learned reference assets inside each outer training split, including trees, distance summaries, vocabulary and calibration features. Generate calibration predictions through inner splits that reproduce both missing-species and unseen-haplotype conditions. A species needs at least one remaining reference to count as represented. Keep the same specimen and its duplicate records together. A paired stress test can hide the same query’s conspecific references in a second arm to isolate the effect of removal. With disjoint query populations, describe each conditional result and avoid a causal claim about removal.

Choose thresholds on development data and lock them before testing. Report the [risk–coverage trade-off](https://jmlr.org/papers/v11/el-yaniv10a.html), denominators, paired changes, species-weighted and query-weighted results. Assess predicted probabilities by reliability plots with counts, Brier loss and logarithmic loss using [proper scoring rules](https://doi.org/10.1198/016214506000001437). Check novelty and candidate correctness separately. [Temperature scaling](https://proceedings.mlr.press/v70/guo17a.html) offers a low-parameter comparator for logits. It cannot create a missing outcome or rescue a wrong ranking.

Keep repeated splits together by original unit when estimating paired uncertainty. Report repeat-specific outcomes. A cluster bootstrap over species describes variation across those sampled groups, conditional on the fitted models. It cannot account for all training variation. Selecting the best observed threshold across many curves invalidates a simple nominal risk guarantee. A separate representative calibration sample and an explicit multiple-testing procedure, such as [Learn then Test](https://arxiv.org/abs/2110.01052), are needed for that stronger claim under its assumptions.

**Decision criterion.** A persuasive improvement delivers more correct species names per query at a specified error tolerance while limiting false names on missing species. It should persist under plausible reference and sampling changes. If the gain appears only at higher ranks, report it there. If the tree adds little after conditioning on distance, its remaining value may be the ability to explain conflicts and identify records for review.

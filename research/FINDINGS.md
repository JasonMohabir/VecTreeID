# What phylogenetic placement adds to VecTreeID

**Research decision · 15 December 2026**

Retain the release as a baseline. Advance two candidates for independent evaluation, Gappa with a species support cutoff and the information-weighted word classifier. Keep the fitted synthesis experimental. It curtailed false species calls by withholding many correct ones, particularly when an observed barcode differed from every reference. The best investment supported by this experiment is adjudicated reference coverage, with a regression test each time a close relative enters the library.

[Theory and literature](literature.md) · [Code and reproduction](METHODS.md) · [Primary predictions](evidence/placement/report/predictions.tsv) · [Transfer predictions](evidence/placement/transfer/predictions.tsv)

## 1. The problem has two separate limits

**A species may be missing.** Relative likelihood weights compare attachments to a tree that has already been supplied. They cannot measure how well an omitted taxon would fit. When omitted and represented species generate indistinguishable observations, a rule that names most represented queries must also name most omitted ones. The [total variation argument](literature.md) makes this precise.

**Several species may share an observation.** Among the 685 mosquito records with binomial labels, 38 have one of 10 conflicting 451-base patterns. Even memorizing the most frequent label for every pattern would force at least 15 disagreements, giving a ceiling of 97.81% for forced, equally record-weighted agreement on this catalog. With all 641 columns the minimum is nine. Equal weighting by species changes the 451-base ceiling to 99.19%. A selective rule can attain higher precision by reporting fewer names. None of these catalog calculations estimates field accuracy. [Mask audit](evidence/catalog/masks.tsv) and [empirical limits](evidence/placement/report/bounds.tsv)

## 2. What the library can substantiate

The [original paper](https://doi.org/10.1111/1755-0998.14088) describes taxon-specific deduplication and manual review. It reports 2,859 COX1 records across 1,325 taxa. The pinned release contains 2,849 records, 1,315 header taxon IDs and 1,307 distinct species ancestors. Every COX1 alignment label has the same multiplicity in the tree. The ITS2 archive has 11,608 records and 3,262 header taxon IDs, matching the paper's totals. The version difference for COX1 remains unresolved. It would be inappropriate to identify ten specific exclusions from counts alone.

Within mosquitoes, 128 of the 223 COX1 species have one record. The ITS2 catalog has 741 mosquito species IDs, with 141 represented in both catalogs. Only 133 shared IDs pass a simple binomial-name screen. A shared ID cannot establish a paired specimen. The [record inventory](evidence/catalog/records.tsv) preserves raw header labels, species ancestors, digests and review flags. There are six COX1 name discrepancies against the bundled lineage names. Source accession, voucher, locality, judgment history and reasons for manual exclusions cannot be recovered from the pinned inputs. [Coverage](evidence/catalog/coverage.tsv) · [Overlap](evidence/catalog/overlap.tsv) · [Flags](evidence/catalog/quality.tsv)

In a pilot we added one public accession per 191 previously absent species, preferring voucher metadata. We evaluated only other accessions. Among 104 queries from newly represented species the distance and placement rule recovered 72 correct calls, made nine wrong ones and withheld 23. Among 76 with no exact 451-base match in the expanded library, 52 were correct. On 165 already represented queries, correct calls fell from 119 to 106. The total gain across 269 records was **59 additional correct names and seven fewer wrong names**. The distance check alone gave the same species decisions. Only 17 added-species queries had a recorded country different from their anchor and only one had a demonstrably different project. This was an accession-disjoint pilot. Preserve the original library until labels and geographic independence can be reviewed. [Expansion results](evidence/placement/addition_scores.tsv)

One reason to keep conflicts visible is that [PQ585799](https://www.ebi.ac.uk/ena/browser/view/PQ585799) and [PQ585801](https://www.ebi.ac.uk/ena/browser/view/PQ585801) have different submitted genera but identical 15,580-base strings after circular rotation. The [rotation check](evidence/placement/rotation_audit.tsv) identifies the discrepancy. It does not identify which label, if either, is correct.

## 3. What was compared

The [release](https://github.com/JasonMohabir/VecTreeID/tree/v0.2.2) is tested using its own CLI. Tree and BLAST are its separate species outputs. Agreement requires the same nonempty species ID from both. All species comparisons below enforce the same binomial-name screen. The screen is syntactic. A taxonomic synonym or an incorrect submission can count as a mismatch.

The research method projects the first 227 and last 224 reference columns. It uses EPA-ng with pre-masking disabled, a cumulative weight target of 0.9999 and a cap of 6,000 placements. This cap exceeds the number of edges here. Heuristic search can still exclude alternatives. The release uses its original alignment and placement settings. Comparing the full workflows changes several factors at once. Comparisons between downstream research rules hold the new placements fixed.

| Method | Implementation in this branch |
|---|---|
| Guard | Unique nearest species, mismatches at most 3% of observed positions, extra mismatches to the next species at least twice the larger of one and the nearest mismatch count, retained mass at least 0.9998, and at least 0.95 mass nearest that taxon on the unrooted tree. |
| Gappa 0.95 | Actual [Gappa assign](https://github.com/lczech/gappa/blob/master/doc/md/assign.md) with its default consensus and distal weighting. One unique node at the species level must reach 0.95 accumulated likelihood weight. This cutoff is a study choice. |
| Proximity | Soft assignment from unrooted path distances at three bandwidths. [Expected distance between placement locations](evidence/placement/geometry.tsv) measures spread on the tree. |
| Word models | [Wang et al.](https://doi.org/10.1128/AEM.00062-07) word-presence naïve Bayes, a resampled version and a [SINTAX-inspired](https://doi.org/10.1101/074161) resampled word match. [IDTAXA](https://doi.org/10.1186/s40168-018-0521-5) motivated weighting by discrimination and penalizing unmatched evidence. These are independent Python adaptations. |
| Bayesian novelty | Two levels of [BayesANT-inspired](https://doi.org/10.1111/2041-210X.14009) Pitman–Yor predictive weights with aligned categorical likelihoods, including new species within known genera and a new genus. The priors are fixed. Correlated sites can make the scores overconfident. |
| Open | Inspired by [PROTAX](https://doi.org/10.1093/bioinformatics/btw346). A regularized multinomial model describes the candidate, another represented species inside or outside its genus, and an absent species inside or outside that genus. It uses a temperature fitted to species-grouped validation logits. |
| Synthesis | A separate regularized logistic model combines distances, branch geometry, placement strength, the six classifier decisions and the estimated missing mass from the Bayesian comparator. Each vote can agree, disagree or defer. An unsupported species can fall back to the open model's genus. |

The open and Bayesian models implement selected published ideas. Results describe this code, with no claim that they reproduce the original software. No outside classifier was trained on evaluation labels. Development used 4,238 eligible examples from nonmosquito families, including repeated source records in different challenges. The 30 fold-specific trees separate development from mosquito evaluation. For threshold choice we grouped development predictions by true species in five folds. The synthesis cutoff of 0.843 maximized correct represented calls subject to two development constraints, at most 5% error among represented calls and at most 5% calls on missing species. These were **selection criteria**, with no out-of-sample guarantee.

## 4. Two panels tell different stories

The first panel reuses an exploratory dataset. From [ENA](https://www.ebi.ac.uk/ena/browser/home), the original screen covered Culicidae records of 13,500–19,000 bases. We selected mitochondrial descriptions, excluded unverified descriptions and required binomial labels. For 2025–2026 through December 15, accession hashes limited sampling to five per species. Of 464 selections, three had ambiguous bases and one lacked a qualified interval. Consistent orientation and projection across qualifying hits were required. See the [selection code](placement/external.py) and [accession audit](evidence/placement/external/panel_audit.tsv). The screen can favor records similar to the reference.

For a second test we froze the fitted assets and cutoffs, excluded the first panel's species IDs and nonempty project IDs, then used 2017–2024 submissions, preferring a voucher and breaking ties by accession hash. We kept one record per eligible species. Two of 120 were ambiguous. The [118 remaining records](evidence/placement/transfer/panel_audit.tsv) have different species IDs from the first panel. Missing project IDs are permitted. Older accessions could have informed the original library. Eighty match a library observation exactly. This tests transfer to a different set of labels. It cannot establish specimen independence.

Each cell gives **correct / wrong on represented species / calls on absent species**. The third count is always an error under this scoring convention. Withheld calls carry no error and reduce yield.

| Species rule | Recent, 165 represented and 295 absent | Older, 88 represented and 30 absent |
|---|---:|---:|
| Release tree | 134 / 6 / 78 | 78 / 1 / 10 |
| Release BLAST | 136 / 7 / 38 | 82 / 1 / 6 |
| Release agreement | 127 / 5 / 30 | 78 / 1 / 4 |
| Guard | 119 / 6 / 23 | 74 / 1 / 4 |
| Gappa 0.95 | 85 / 1 / 8 | 76 / 1 / 3 |
| Information-weighted words | 122 / 6 / 32 | 67 / 0 / 2 |
| Resampled naïve Bayes | 144 / 13 / 62 | 76 / 4 / 8 |
| Bayesian novelty | 148 / 13 / 63 | 74 / 3 / 12 |
| Open at 0.95 | 8 / 1 / 0 | 0 / 0 / 0 |
| Synthesis | 46 / 1 / 1 | 35 / 1 / 2 |

[Complete recent results](evidence/placement/report/species.tsv) · [Older results](evidence/placement/transfer/species.tsv) · [Frozen model digests](evidence/placement/transfer/frozen.tsv)

**The synthesis over-relies on exact matches.** Restrict the recent panel to observations absent from the library and only 3 of 107 represented queries receive a correct synthesis call. On the older subset it gets 0 of 10, while issuing two names among 28 missing-species queries. The information-weighted rule gets 9 of 10 with one false call among 28, and Gappa gets 6 of 10 with two. Ten represented queries are too few to select a winner.

**Does placement add information beyond distances?** In the recent panel the guard made exactly the same species calls as its distance-only counterpart. The open model with placement improved the candidate Brier score from 0.1095 to 0.1029 and the missing-species Brier score from 0.1142 to 0.1075. Lower is better. At 82 represented calls, however, the distance-based open ranking made two represented errors and seven absent-species calls. With placement it made three and nine. On the internal test withholding entire 451-base patterns, at 275 represented calls the corresponding errors fell from four and 59 to two and 54. The apparent benefit depends on the test population. These matched thresholds were computed for description only. [Scoring](evidence/placement/report/calibration.tsv) · [Matched decisions](evidence/placement/report/matched.tsv)

**Genus is a more promising decision.** Projecting each open decision to genus yielded 214 matches among 216 calls from 460 records and 100 among 100 calls from 118 older records. In five additional fits removing entire mosquito genera, both open variants withheld all 685 queries. The simpler guarded genus rule issued 91 names. The open distance-only model also did well, with 220 matches among 223 recent calls. Genus comparisons use submitted name prefixes, so divergent naming conventions can count as errors. [Genus results](evidence/placement/report/genus.tsv) · [Genus transfer](evidence/placement/transfer/genus.tsv)

## 5. Stability and uncertainty

Changing EPA from GTR+Γ to JC, refitting branch lengths on the original topology with RAxML-NG, and refitting a FastTree topology each left the guard's species decisions unchanged. The open genus decisions changed on 12, 50 and seven queries respectively. Reducing the library to a single tip per species cost the guard 11 correct species calls. Under three random 5% reference annotation permutations, represented wrong calls changed from six to 18, seven and eight. Adding three random substitutions per query reduced correct guard calls from 119 to 106. These are artificial stresses. The label perturbations reuse fixed placements and the density experiment also changes the tree. [Paired perturbations](evidence/placement/report/perturbations.tsv)

Recent synthesis precision was 46/48, or 95.8%. Even under optimistic independent sampling, the one-sided 95% upper bound for a missing-species call rate of 1/295 is 1.60%. On the older panel the observed rate is 2/30. A 99% precision and 1% false-call objective remains unverified. The [binomial endpoints](evidence/placement/report/uncertainty.tsv) are diagnostic only. [Paired bootstrap estimates](evidence/placement/report/paired.tsv) resample species 5,000 times conditional on the models. They do not capture reference or study uncertainty. [Prevalence scenarios](evidence/placement/report/prevalence.tsv) assume fixed conditional error rates. Changing the taxonomic mix may violate that assumption.

## 6. What the second marker can establish

The [archived S1 workbook](../assignment_results/S1_Field_Sample_Assessment_Table.xlsx) contains 1,987 nonempty distinct sample IDs. The publication gives 1,986 specimens. We retained every nonempty row and flag the discrepancy. The archive contains 1,966 single joint taxon assignments, of which only 247 are literal species-rank calls. We counted 1,525 explicit Culex pipiens complex labels in that column, versus 1,533 in the paper. Resolving the difference requires the original sample crosswalk. Among 78 rows where both markers give one species ID, 67 agree and 11 disagree. All 67 agreements match the archived joint species ID. A strict rule demanding both would withhold 180 other archived species calls. Their correctness remains unknown. [Counts](evidence/paired/rates.tsv) · [Cross-tabulation](evidence/paired/cross.tsv)

The weighted fusion implementation commits evidence only to supported nodes and ancestors, uses the minimum support across markers and explicitly retains unknown mass. It passed fictional tests covering conflict and missing data. The workbook lacks the disjoint marker probabilities and independent identities needed to validate this decision rule on specimens.

## 7. Release decision

Keep the five research policies opt-in. Batch partitioning changed no reported names, ranks, reasons or projected signatures for the guard, open and synthesis policies on the 460 public and 228 archived field queries. A few scores differed at floating-point precision. [Batch audit](evidence/placement/report/invariance.tsv)

Before changing the release, obtain a voucher-linked panel with independently adjudicated names, hold out whole studies and regions, and agree on error costs and minimum coverage. Preserve source accessions, voucher links, original identifications, taxonomic revisions and exclusion decisions for each new reference. Compare the two leading candidates against BLAST, the release tree and their agreement on the same held-out queries. Measure rank-specific errors under missing species and missing genera, including the cost of newly displaced correct calls. Independent paired specimens are required for a claim that ITS2 improves COX1 identification.

### Reproduction check

A fresh computational rebuild regenerated the fold trees, models and comparison tables. Preparation initially omitted generation of the portable labels. Regenerating them in a separate clean directory produced identical label, sequence and metadata files. The corrected preparation step now writes them before fitting. The transfer and standalone policy checks ran as separate stages. The [rebuild comparison](evidence/placement/report/reproduction.tsv) found no categorical or count changes in 2,937 primary and internal predictions or 118 transfer records. Scores varied by up to 0.00000113. The fitted threshold choices were unchanged. These results establish repeatability for these data and tools, with no assertion of byte-identical fitting across platforms.

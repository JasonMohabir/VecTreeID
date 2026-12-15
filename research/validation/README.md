# Can a larger VecTreeID library deliver 99% precision at the same coverage?

**The expanded library helped. The evidence falls short of 99% precision at the original call rate.** Across 1,144 public mosquito COX1 accessions, expanded Gappa followed by original Gappa on deferral returned 42 additional correct names with the same 37 disagreements. The gain came entirely from the first panel. Keep this fallback as a research candidate for a new blinded comparison.

All computation ran on thingtwo. This study measures agreement with submitted taxon IDs. The release lacks complete specimen provenance, and one laboratory can contribute to multiple studies. These figures describe the selected archive panels. Independent specimen identification and field performance remain open questions.

## Both panels together

| Library and species decision | Correct / called | Precision | Coverage |
|---|---:|---:|---:|
| Original, Gappa | 695 / 732 | 94.95% | 63.99% |
| Expanded, Gappa | 714 / 751 | 95.07% | 65.65% |
| Original, information-weighted | 435 / 474 | 91.77% | 41.43% |
| Expanded, information-weighted | 425 / 464 | 91.59% | 40.56% |
| Expanded, require agreement | 406 / 443 | 91.65% | 38.72% |
| Expanded, calibrated separation | 381 / 385 | 98.96% | 33.65% |
| Expanded, calibrated information | 37 / 37 | 100% | 3.23% |
| Expanded Gappa with original fallback | 737 / 774 | **95.22%** | **67.66%** |

The comparison includes 108 submitted species across 111 inferred source groups and only 432 distinct observed patterns. Coverage is the fraction receiving a species call. Precision is the fraction of those calls matching the submitted ID. At 774 calls, at most seven can disagree for 99% precision. That leaves a gap of 30 errors. With each species given equal total weight, fallback reaches 98.48% precision at 69.10% coverage. Weighting changes the estimand. [Combined scores](report/combined.tsv) and [paired estimates](report/combined_pairs.tsv) give denominators and uncertainty by species and source.

The strict novelty subset excludes any pattern seen in the original library or prior accession panels. For the second panel we also exclude matches to the first screen. On these 149 records, original Gappa returned 33/45 correct and expanded Gappa returned 65/77. That increases the correct calls by 32 with the same 12 errors. Expanded Gappa precision was 84.42% at 51.68% coverage. The information method returned 54/67. Reference expansion has substantial value even though recognition of unfamiliar observations is still difficult.

## How a result above 99% broke down

Across both panels, 36 of the 37 Gappa disagreements concern records submitted as *Aedes albopictus* in four Malaysian series. The original and expanded classifiers share those disagreements. A [2023 dissertation, pp. 106–107](https://vigg.ru/fileadmin/user_upload/Dissertatsionnyy_sovet/Kandidatskie_dissertatsii/2023/Bega/Dissertacija_Bega__1_.pdf#page=106) flagged anomalous clustering for 27 accessions in the first panel. These collapse to nine observed patterns. We explored deferring a fallback call when its pattern matches a flagged pattern and its proposed name conflicts with the published accession's submitted name. The rule can only withhold an existing call.

| Which accessions can supply a review flag? | Correct / called | Precision | Coverage |
|---|---:|---:|---:|
| All, including the query itself | 730 / 732 | 99.73% | 63.99% |
| Exclude the query accession | 730 / 736 | 99.18% | 64.34% |
| Exclude the query's source group | 730 / 739 | 98.78% | 64.60% |
| Also group the four related Malaysian series together | 730 / 767 | 95.18% | 67.05% |

The first row reuses some evaluation labels. The second allows near duplicates from the same source. Even the third is just two errors away from 99%, but it depends on related studies supplying flags. Allowing one mismatch in the third analysis gives 720/726, or 99.17% at 63.46% coverage, six fewer calls than the original. That gain disappears in the fourth analysis. These are retrospective stress tests designed after reviewing errors. **The review list is excluded from the callable default methods.** See [review decisions](report/review_decisions.tsv), [provenance checks](report/provenance.tsv) and [distance sensitivity](report/stress.tsv).

The four series comprise KY982334–KY982366, MF148249–MF148303, KP896550–KP896575 and KR061437–KR061456. A conservative sensitivity analysis groups these because of overlapping author names, study descriptions and matching patterns. [The 2015 study](https://pubmed.ncbi.nlm.nih.gov/26675451/) and [a related 2018 study](https://pubmed.ncbi.nlm.nih.gov/33601751/) provide context. The deposited titles use different spellings of the marker. Author-pair overlap is a heuristic and can miss variant spellings or merge namesakes. We have no basis to assume that these specimens are identical or that the classifiers are right. No submitted label was changed.

## Second holdout

We fixed the original methods and the fallback candidate before scoring 327 further records. All 327 passed the original source screen against the 4,589 earlier accessions. Fourteen inferred groups contributed 41 species and 136 observed patterns. The largest group supplies 141 records. All 41 species were represented in the expanded library. This panel alone cannot assess errors on absent species.

| Rule | Correct / called | Precision | Coverage |
|---|---:|---:|---:|
| Original Gappa | 191 / 202 | 94.55% | 61.77% |
| Expanded Gappa | 189 / 200 | 94.50% | 61.16% |
| Expanded information | 86 / 97 | 88.66% | 29.66% |
| Expanded calibrated separation | 130 / 132 | 98.48% | 40.37% |
| Expanded Gappa with original fallback | 191 / 202 | 94.55% | 61.77% |

The fallback recovered the two correct calls lost after refitting with new references. Ten of the eleven Gappa disagreements share patterns with the literature flags from the first panel. Applying that review rule retrospectively gives 191/192, or 99.48% precision, while reducing coverage to 58.72%. [Second test results](confirmation/scores.tsv) and [case-level calls](confirmation/cases.tsv) preserve all records.

## First holdout

Of 4,005 newly screened accessions, 2,384 lacked an acceptable projection and 13 contained ambiguities. Of 1,608 eligible records, 550 had links to the earlier collection and 241 lacked an informative source key. The other **817** came from **97 inferred source groups, 82 submitted species and 33 countries**. The same 817 records were used for every row below. An incorrect name counts against precision even if the true species is missing from that library. Coverage is calls divided by 817. All percentages are pooled.

| Library and rule | Correct / called | Errors | Precision | Coverage |
|---|---:|---:|---:|---:|
| Original, Gappa | 504 / 530 | 26 | 95.09% | 64.87% |
| Same references, refitted tree, Gappa | 480 / 506 | 26 | 94.86% | 61.93% |
| Voucher-supported additions, Gappa | 484 / 510 | 26 | 94.90% | 62.42% |
| Expanded, Gappa | 525 / 551 | 26 | **95.28%** | **67.44%** |
| Original, information-weighted | 343 / 370 | 27 | 92.70% | 45.29% |
| Expanded, information-weighted | 339 / 367 | 28 | 92.37% | 44.92% |
| Expanded, require agreement | 323 / 349 | 26 | 92.55% | 42.72% |
| Expanded, calibrated separation | 251 / 253 | 2 | 99.21% | 30.97% |
| Expanded, calibrated information | 27 / 27 | 0 | 100% | 3.30% |

The expanded Gappa rule gained 42 correct decisions and lost 21. At its 551 calls, the 99% target permits five mistakes. It would need 21 fewer errors at that call count. The observed change from the original was +0.19 percentage points of precision and +2.57 points of coverage. Paired resampling of 82 species, 2,000 draws, gave 95% intervals of −0.25 to +0.79 and −4.22 to +13.37 points respectively. Both include zero. The new library represents 69 of 82 test species, up from 56. Both expanded methods deferred on all 42 records from the 13 remaining species, which came from just five source groups.

The confidence thresholds do different things. Gappa uses the species row's accumulated likelihood weight from [Gappa assign](https://github.com/lczech/gappa/blob/master/doc/md/assign.md) at 0.95 after EPA-ng placement. The [information comparator](https://github.com/JasonMohabir/VecTreeID/blob/research/open-set-placement/research/placement/information.py) uses one fixed representative per species, weighted forward 8-mers and 100 resamples, with both overlap and bootstrap support at least 0.60. It adapts principles from [Murali et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6085705/) and omits DECIPHER's hierarchical training and descent. Neither score is a probability of correctness. Each comparator ran independently. All default calls were checked against the earlier implementations.

For separation, require a unique nearest species within 13 mismatches, supported by at least one default method. Let d1 and d2 be the distances to that species and its nearest competitor. The default gap is (d2 − d1) / max(d1, 1) ≥ 2. On 550 novel-pattern and 685 absent-species examples from the earlier study, we chose the highest coverage cutoff attaining 99% observed precision for each score separately. The two designs can share records. The [frozen cutoffs](report/frozen.json) were 21 for separation and 0.984586 for information. Neither Gappa nor agreement qualified. The separation rule's first-holdout one-sided 95% binomial lower bound is 97.53% even before accounting for dependence.

As an exploratory comparison, use expanded Gappa first and fall back to original Gappa on deferral. This returned 546 correct names in 572 calls (95.45% precision, 70.01% coverage). Requiring unique nearest-species corroboration at the default gap for the fallback gave 543/569. These policies were devised after seeing the first results. [Threshold sweeps](report/limits.tsv) also use the evaluation outcomes and are descriptive only. With a floor of 530 calls, the best observed single expanded Gappa cutoff yielded 543/569. No Gappa cutoff alone attained 99% here.

## What the source records reveal

- **Novel observations.** Of the 817, 675 repeat an observed 451-base pattern in the expanded reference. Among 142 lacking any match in the original or prior panels, Gappa returned 65/77 correct (84.42% precision, 54.23% coverage). The information method returned 53/66 (80.30%, 46.48%). The calibrated separation rule returned 13/15. On one record per submitted species and observed pattern, Gappa returned 251/259 across 353 cases. Giving each species equal total weight on the original 817 gives expanded Gappa 97.81% precision at 61.96% coverage. Neither weighting scheme removes all dependence.
- **Source effects.** Two Malaysian accession series account for 25 of 26 expanded Gappa errors. [Bega's 2023 dissertation, pp. 106–107](https://vigg.ru/fileadmin/user_upload/Dissertatsionnyy_sovet/Kandidatskie_dissertatsii/2023/Bega/Dissertacija_Bega__1_.pdf#page=106) independently describes unusual clustering among 27 accessions in this panel. They include 21 disagreements and six agreements. Omitting the whole published list gives 519/524 (99.05%) at 66.33% coverage among 790 remaining records. Original Gappa also reaches 99.01% on that subset. We found this publication while investigating errors. Removing those records changes the denominator and cannot validate a deployment policy. No labels were changed. Omitting just one inferred source at a time gave 94.69–97.78% precision.
- **Withheld positions.** For all 26 Gappa disagreements, nearest-species matching in the unused central 190 bases uniquely agreed with Gappa. Those positions are linked to the flanks, use the same references, and participated in coordinate screening. This is supporting evidence for review, with no independent species adjudication. See [the review queue](report/review.tsv). Some alternative names even differ from those suggested by the dissertation.
- **Independent identification evidence.** [The Ugandan study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5902950/) reports separate ribosomal identification for the group containing MG753657–MG753770. Gappa called 61/114 and agreed on all 61. Information deferred on all 114. In contrast, [Hanemaaijer et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6489993/) report three species in a series deposited under a single species label in our archive snapshot. Their study describes 70 specimens, while the accession interval contains 71 entries. The apparent 41/41 Gappa agreements there cannot establish species resolution. Omitting both that series and the Bega flags yields 478/483 (98.96%) for expanded Gappa.
- **Voucher support.** On 55 voucher-tagged holdout records, Gappa called 26 and information called 25, all in agreement. Only eight groups contributed. [The Brazilian study](https://doi.org/10.1590/0074-02760250125) provides morphological support and deposit identifiers matching PV662101, PV662102, PV662104 and PV662106. All 14 eligible records from its six species lacked species coverage in the library. Both methods deferred throughout. Those omissions deserve priority in a subsequent independently sourced update.

## What is possible from these observations?

Seven of 345 distinct observed patterns carry multiple submitted species on the first holdout. They account for 134 records. Any deterministic rule that sees only the 451 bases has to return the same decision for every member of a pattern. For a pattern of size m let c be its largest count for an allowed species. Start with D[0] = 0 and unreachable counts elsewhere. For each pattern, update in descending k by taking the larger of D[k] and D[k−m] + c when the latter is reachable. The resulting D[k] is the most matches possible with exactly k calls, assuming access to every answer.

Even with all submitted names available, forced naming tops out at 792/817. With the expanded names it tops out at 750/817. With deferral, an oracle restricted to the expanded names can attain 99% at up to 708/817 calls. This [empirical ceiling](report/ceilings.tsv) leaves room for improvement at 530 calls. An oracle uses truth labels, so this calculation supplies no usable rule for choosing those calls.

## Curation and source tracking

We retrieved public accessions through the [European Nucleotide Archive](https://ena-docs.readthedocs.io/en/latest/retrieval/programmatic-access/advanced-search.html). The [initial manifest](selected.tsv) includes 584 prior accessions for reference development and 4,005 reserved for testing. [The second manifest](reserve_hits.tsv) contains candidates found by scanning 32,589 remaining records with binomial labels. Searches were limited by length and annotation text. Short records from other regions of COX1 are often unusable here. This is a snapshot of matching submissions, with no claim of exhaustive species sampling.

The new libraries use **only the 584 earlier accessions** and the pinned release. We recovered 578 exact 641-column sequences from the corresponding archive versions and checked them against the previous SHA-256 digests. We retained one instance per species and sequence, giving priority to voucher support. The [ledger](report/curation.tsv) accounts for every candidate.

| Decision | Records |
|---|---:|
| Retained | 491 |
| Repeated within species | 54 |
| Same complete interval under different species IDs | 30 |
| Conflicting label on the same whole record after rotation | 2 |
| Internal coding stop needing review | 1 |
| Ambiguous or insufficient interval | 6 |

Of the 491 retained records, 91 linked to an existing identical sequence under the same ID. The expanded library adds the other 400, including 202 with a voucher field and one supported by the archive statement in [Foster et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5717642/). The other 197 additions lack that level of support. Voucher fields and collection statements indicate traceability. None of the specimens was re-examined for this analysis. The backed library uses just the 203 supported additions. A separate traceable control uses the 491 retained records on their own and scores 507/581 with Gappa and 516/610 with information on the first panel. Its narrower taxonomic sampling makes it a poor replacement for the complete library.

| Reference | Sequences | Mosquito species IDs | Ambiguous observed patterns across all taxa |
|---|---:|---:|---:|
| Release or refit | 2,849 | 223 | 47 |
| Supported additions | 3,052 | 324 | 49 |
| All retained additions | 3,249 | 432 | 52 |
| Accession-only control | 491 | 351 | 4 |

The release contains nonmosquito outgroups. The totals above keep all original entries in the expanded libraries. [Species support](report/support.tsv) shows 162 of the 209 new species have only one reference. [Cross-species collisions](report/conflicts.tsv) identify cases where the ends cannot distinguish labels. Missing coverage and conflicts are separate problems. Additional specimens help assess variation, but another copy of an identical barcode cannot resolve a shared pattern. The highest priorities are independent verification of the conflicting records and unrelated, voucher-backed examples of the 13 missing species. Preserve both evaluation panels for future comparisons.

For the source screen, we joined records transitively on project, publication ID, normalized title, linked publication, specimen voucher or sample. The primary panel requires a source key beyond a voucher or sample and no detected link to the earlier collection. For the second test we treated all 4,589 first-screen accessions as prior sources, including rejected records. Some titles denote unpublished submissions, some identifiers are missing, and distinct series can come from the same laboratory. The release lacks complete specimen provenance. **The table label `independent` means no detected source overlap with the earlier ENA panels.** It does not certify specimen independence from the release.

Projection used up to five release alignments, minimum 550 ungapped positions and 75% identity, agreeing on a complete 641-column interval. Scoring used only positions 1–227 and 418–641. The 190 interior positions were masked before EPA-ng and excluded from word matching. Recorded FASTA starts and ends are one-based inclusive. The new trees used FastTree with GTR, fixed resolution of multifurcations and an unrooted output. EPA-ng used GTR+G, no pre-masking, a cumulative retention threshold of 0.9999 and a maximum of 6,000 placements. All comparisons condition on successful coordinate projection. Instrument noise, mixtures and incomplete end reads remain untested.

## Reproduce the comparisons

The reference package contains five libraries, their trees, taxon maps, masked queries, jplace files, raw Gappa assignments, continuous scores, fixed calls and checksums. The default is the expanded library. Install the dependencies in the research branch's [environment specification](https://github.com/JasonMohabir/VecTreeID/blob/research/open-set-placement/research/environment.yml) or the package's environment.yml. Use a clean directory for each run. The commands below assume a shell in the extracted package root and the same scientific environment on PATH.

```bash
sha256sum -c SHA256SUMS
bash validation/apply.sh --bundle . --arm extended --layout aligned \
  --query queries.fa --out test-expanded
bash validation/apply.sh --bundle . --arm fallback --layout aligned \
  --query confirmation/queries.fa --out test-fallback
```

Use `calls.tsv` in the output directory. A blank ID denotes deferral. The single-library output includes Gappa, information, agreement and separation. Columns ending in `_id` or `_score` are candidate evidence before thresholding. The fallback output preserves the contributing library for each call. Its two subdirectories contain the individual runs. The original, refit, voucher-supported, expanded and accession-only arm names are `release`, `refit`, `backed`, `extended` and `traceable`. The label `release` uses original references and tree with the study's taxon map and decision rules.

FASTA IDs must be unique with letters, digits, periods, underscores or hyphens. Use `aligned` for 641 reference columns in reference orientation, or `ends` for the concatenated 451 observed positions. Both require complete A/C/G/T calls at the ends. This interface assumes projected insect barcodes. It does not trim or align raw reads.

To rebuild the libraries from archived accessions, use the [Git research branch](https://github.com/JasonMohabir/VecTreeID/tree/research/open-set-placement) and run from the repository root. The branch includes the previous audit digests required by the rebuild. An optional absolute `ENA_ARCHIVE` points to the cached EMBL batches. Leave it unset to download them. Changes to ENA annotation, sequence versions or tool output can trigger a mismatch. Investigate these before updating a frozen manifest.

```bash
PYTHONPATH=research/placement:research/validation python -m unittest \
  test_accuracy test_confidence test_validation
bash research/validation/run.sh /path/to/new-study
```

The driver uses the two fixed accession manifests and saved thresholds. [Acquisition](https://github.com/JasonMohabir/VecTreeID/blob/research/open-set-placement/research/validation/acquire.py) and [the second screen](https://github.com/JasonMohabir/VecTreeID/blob/research/open-set-placement/research/validation/remainder.py) document discovery for a future update. The package's screen directory records the entire second search pool, versioned hashes, overlap lengths and projection decisions. To refit the historical thresholds from the preceding full study, run [scores.py](https://github.com/JasonMohabir/VecTreeID/blob/research/open-set-placement/research/validation/scores.py) with `--study` pointing to that study's placement directory and `--repo` to the checkout, from a separate directory containing an empty report folder. Use the same PYTHONPATH as for the tests, with absolute paths.

For audit, inspect [the accession ledger](report/sources.tsv), [projection and source flags](report/panel.tsv), [paired changes](report/paired.tsv), [full panel scores](report/scores.tsv), [leave-one-source-out estimates](report/influence.tsv) and [library digests](report/library.tsv). Unknown or empty denominators are left blank. The [mixture analysis](report/mixture.tsv) varies a hypothetical prevalence of absent species using first-panel conditional rates. It supplies no estimate of field prevalence.

## Decision for the next validation

Retain the original and expanded Gappa calls together for each query. Reserve the information comparator for diagnostics. The two methods share all 37 expanded Gappa errors in the pooled agreement analysis. Requiring agreement would discard many correct names. Prioritize an independently identified panel from unrelated collections with unique specimens, deliberate missing-species challenges and unfamiliar observed patterns. Lock both library versions, the source split, thresholds, intended population and coverage comparison before opening the new labels. Success requires credible evidence for both precision and coverage on that same panel. No existing result warrants a 99% field-performance claim.

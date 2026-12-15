# When can VecTreeID name a species?

An insect barcode can attach confidently beside a close relative even when its species is absent from the library. This branch asks how often each decision rule makes that mistake and how many correct names it loses by withholding calls. It leaves the released VecTreeID command and reference data unchanged.

**Start with the [findings and recommendations](FINDINGS.md).** See the [literature and derivations](literature.md), [primary comparison](evidence/placement/report/species.tsv) and [frozen transfer test](evidence/placement/transfer/species.tsv). Download the [placement explorer](evidence/placement/explorer.html) and open it locally to inspect the 460 public queries, alternative edges and neighboring tips. It works offline. GitHub displays the HTML source.

## Reference expansion and independent testing

The [follow-up study](validation/README.md) tests EPA-ng with Gappa and the information-weighted comparator on two further accession panels. It adds 400 nonredundant sequences and 209 mosquito species IDs to an experimental library. See the [1,144-record comparison](validation/report/combined.tsv) and [source dependence checks](validation/report/stress.tsv) before choosing a cutoff.

## What is here

| Phase | Implementation | Evidence |
|---|---|---|
| 1. Identifiability | [Empirical ceilings](placement/boundaries.py) and [decision theory](literature.md) | [Masked and full observations](evidence/placement/report/bounds.tsv) |
| 2. Library audit | [Reference inventory](catalog.py), [reference expansion](placement/augment.py) | [Catalog](evidence/catalog/manifest.json), [expansion](evidence/placement/addition_scores.tsv) |
| 3. Placement | [Both sides of each edge](placement/engine.py), [expected placement distance](placement/geometry.py), [Gappa](placement/gappa.sh) | [Geometry](evidence/placement/geometry.tsv), [perturbations](evidence/placement/report/perturbations.tsv) |
| 4. Open-set decisions | [Five possible outcomes](placement/decision.py), [combined classifier](placement/synthesis.py) | [Calibration](evidence/placement/report/calibration.tsv), [prior sensitivity](evidence/placement/report/sensitivity.tsv) |
| 5. Comparisons | [Study](placement/benchmark.py), [transfer](placement/transfer.py), [matched decisions](placement/frontier.py) | [Predictions](evidence/placement/report/predictions.tsv), [transfer predictions](evidence/placement/transfer/predictions.tsv) |
| 6. Multiple markers | [Archived hard calls](paired.py), [conservative agreement](fusion.py) | [Sample counts](evidence/paired/rates.tsv), [fictional examples](demo/results.tsv) |
| 7. Reproducible software | [Command](placement/place.py), [offline viewer](placement/explore.py), [study driver](study.sh) | [Run manifest](evidence/placement/final_synthesis/run.json), [batch checks](evidence/placement/report/invariance.tsv) |

## Run from the repository root

For a computational Linux environment, [environment.yml](environment.yml) gives the requested packages. The experiments used existing environments with command-line executables on PATH. Python was 3.11.14 with NumPy 2.4.2, SciPy 1.17.0, Biopython 1.85, ETE 3.1.3, pandas 3.0.0 and scikit-learn 1.8.0. Tools included EPA-ng 0.3.8, Gappa 0.9.0, BLAST+ 2.17.0, MAFFT 7.526, FastTree 2.2.0 double precision and RAxML-NG 2.0.3. The YAML describes dependencies and has no platform lock.

```sh
python research/catalog.py --repo . --out my-catalog
python research/paired.py --repo . --out my-pairs
python -m unittest discover -s research
python -m unittest discover -s research/placement
```

Two placement tests require generated data and run at the end of the full study. The catalog, hard-call audit and fusion commands need only the Python standard library. The remaining study uses the scientific environment above.

### Inspect a COX1 decision

Use prefiltered, correctly oriented records and a fresh output directory. These commands are for research and do not replace sample quality control. Query identifiers must be unique simple FASTA IDs. The command verifies the reference alignment and tree digests before placement.

```sh
python research/placement/place.py --repo . --layout aligned --query queries.fa \
  --policy synthesis --threads 2 --out my-run
python research/placement/explore.py --jplace my-run/epa/epa_result.jplace \
  --decisions my-run/calls.tsv --out my-run/viewer.html
```

* `aligned` requires 641 reference columns. Only 1–227 and 418–641 are observed. `ends` requires those 451 bases already projected and concatenated. `fragments` uses MAFFT, checks that every reference projects back unchanged, then masks the middle. Other COI intervals are outside the model.
* Strict runs require all 451 observations. The guard alone supports `--min-observed 440` through 450 for sensitivity analysis. Incomplete coordinates produce a deferral. If all queries fail, there is no jplace to explore.
* Read `decision`, `reported`, `reported_species_id` and `reason` first. The nearest candidate can disagree with the chosen policy. Its scores describe the candidate only. Identical masked observations share a hashed placement ID and retain separate input rows.
* `guard` is the research command's default distance and placement check. `gappa95` and `information` expose the two standalone species comparators. Each can defer. `open` chooses species, genus or deferral using the five-outcome model. `synthesis` uses the combined classifier for species, then the open model for genus. All policies generate placement diagnostics. Gappa is required by `gappa95` and `synthesis`.
* `--prior` is an assumed missing-species prevalence, initially 0.5. `--threshold` is the open model cutoff, initially 0.95. For synthesis these affect the genus fallback and diagnostic probabilities. The species cutoff is frozen in [synthesis.json](placement/synthesis.json). No score is a field guarantee.

### Rebuild the study

```sh
bash research/study.sh /path/to/new-study
```

Choose a new directory outside the checkout. The driver needs Bash, the dependencies above, a network connection to ENA unless cached, several GB of scratch space and capacity for up to nine workers with two threads each. Set `PY` to an absolute interpreter path if needed. The driver copies its inputs, validates the library, rebuilds fold-specific trees and fits the models. It checks the retrieved intervals against the two archived accession audits. Changes in ENA records stop a comparison until the input version has been reconciled. The archived models and tables in the checkout stay untouched.

The two panels have separate input lists in [external](placement/external) and [transfer](placement/transfer). Optional absolute directories `VECTREE_ENA_CACHE` and `VECTREE_TRANSFER_CACHE` point to previously fetched part files in their original list order. The second test uses the new study's refitted assets. Compare its digests with the [original freeze](evidence/placement/transfer/frozen.tsv) before claiming an exact model replication.

Look in the new study's `placement/report`, `placement/transfer` and `placement/synthesis.html`. For deployment-independent verification of the archived evidence use `python research/check_evidence.py`. The study fits experimental models on nonmosquito families and tests mosquitoes. Taxonomic, geographic and laboratory transport all require further evaluation.

### Check agreement between two markers

```sh
python research/fusion.py --taxonomy research/demo/taxonomy.tsv \
  --evidence research/demo/evidence.tsv --out my-demo.tsv
```

The demo is fictional. Replace it only with specimen-linked distributions over disjoint alternatives, using common taxon IDs and explicit unknown mass per marker. The algorithm reports the deepest rank supported by both, flags incompatible majority clades and defers on missing evidence. The archived field workbook contains hard calls. Its agreement counts cannot train or validate this weighted rule.

To compare a completed study with these archived results, run `python research/compare_runs.py /path/to/new-study --out comparison.tsv`. The comparison distinguishes numerical changes from changes in reported decisions. The [recorded refit](evidence/placement/report/reproduction.tsv) used the same reference build and cached ENA inputs.

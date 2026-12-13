# Getting started

**A successful demo shows all eight sample IDs. Five receive a name.** The other three rows explain why VecTreeID could not assign a name. You can [preview the eight rows](../examples/ITS2/expected.samples.tsv) before installing anything.

The demo uses four sequences from the included ITS2 reference catalog. The sample IDs, read counts and exclusion flags are fictional. Looking up sequences already in the catalog checks the installation. Measuring identification accuracy requires independent specimens with known identities.

## Get the files

You need [Conda](https://docs.conda.io/projects/conda/en/stable/user-guide/install/index.html) and a macOS or Linux terminal. Choose one way to get VecTreeID. You can download the ZIP below or [clone the repository](#clone-the-repository).

**Download the [0.2.2 ZIP](https://github.com/JasonMohabir/VecTreeID/releases/download/v0.2.2/VecTreeID-0.2.2.zip)**, extract it and open the `VecTreeID` folder in your terminal. Keep the package, examples and databases together.

The ZIP includes the references, tests, example and documentation from the release. The [online field guide](Home.md) includes newer lessons and the [interactive explorer](Amplicon-information.md#try-the-comparison).

To verify the download, save [SHA256SUMS](https://github.com/JasonMohabir/VecTreeID/releases/download/v0.2.2/SHA256SUMS) beside the ZIP and run `shasum -a 256 -c SHA256SUMS` in that folder. The result should end in `OK`.

### Clone the repository

If you extracted the ZIP, go directly to [Install once](#install-once).

```sh
git clone https://github.com/JasonMohabir/VecTreeID.git
cd VecTreeID
```

## Install once

Run these commands from the folder that contains `TaxonomyAssignmentPipeline.yml`. The first command downloads the dependencies and can take a few minutes.

```sh
conda env create -f TaxonomyAssignmentPipeline.yml
conda activate VecTreeID
python -m vectreeid --version
```

The version command should print `VecTreeID extension 0.2.2` for the published ZIP. Each time you open a new terminal, return to the project folder and run `conda activate VecTreeID` again.

## Check and run

The first command checks the input and available tools without running a search. The second runs the search and saves the report.

```sh
python -m vectreeid --demo --check
python -m vectreeid --demo
```

![Terminal transcript of the ITS2 demo. Five of eight samples receive at least one assignment. The last two lines give the sample table and report paths.](demo.gif)

**Why are there three sequences but five samples?** The check counts distinct sequences and samples separately. In the demo, three of the four sequences pass the filters. Five samples contain at least one of those sequences and pass the sample filters. Several samples can contain the same sequence.

### Check your report

* Open `results/demo/demo_ITS2.report.html` in a browser. The report runs offline. Look for **5 of 8 samples assigned (62.5%)**.
* Compare `results/demo/demo_ITS2.samples.tsv` to the [expected eight rows](../examples/ITS2/expected.samples.tsv).
* Keep the results folder together so the report links continue to work.

If your counts differ or the check fails, start with [troubleshooting](guide.md#troubleshooting). Otherwise, [find out why three samples have no name](Examples.md), [trace a name back to a reference](Reading-results.md) or [check the format of your own input](guide.md#input-contract).

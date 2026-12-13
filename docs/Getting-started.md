# Getting started

The demo uses fictional sample counts and four sequences from the bundled ITS2 catalog. It checks that the software works on your machine. Measuring identification accuracy requires independent specimens with known identities.

## Get the files

Install [Conda](https://docs.conda.io/projects/conda/en/stable/user-guide/install/index.html). Use a macOS or Linux terminal. Download the [0.2.2 ZIP](https://github.com/JasonMohabir/VecTreeID/releases/download/v0.2.2/VecTreeID-0.2.2.zip), extract it and open the `VecTreeID` folder in your terminal. Keep the package, examples and databases together.

The ZIP includes the [field guide](Home.md), references, tests and an example. To verify the download, save [SHA256SUMS](https://github.com/JasonMohabir/VecTreeID/releases/download/v0.2.2/SHA256SUMS) beside the ZIP and run `shasum -a 256 -c SHA256SUMS` in that folder. The result should end in `OK`.

### Clone the repository

If you already extracted the ZIP, skip this step.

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

In a new terminal, return to the project folder and run `conda activate VecTreeID` again. The published ZIP should print `VecTreeID extension 0.2.2`.

## Check and run

```sh
python -m vectreeid --demo --check
python -m vectreeid --demo
```

![Terminal transcript of the ITS2 demo. Five of eight samples receive at least one assignment. The last two lines give the sample table and report paths.](demo.gif)

The first command checks the inputs and available tools. It should report three retained sequences and five retained samples. The second runs the search and saves results.

* Open `results/demo/demo_ITS2.report.html` in a browser. No server or upload is required.
* Compare `results/demo/demo_ITS2.samples.tsv` to the [expected eight rows](../examples/ITS2/expected.samples.tsv).
* Keep the results folder together so the report links continue to work.

If the check fails, start with [troubleshooting](guide.md#troubleshooting). If the counts match, try the [examples](Examples.md) or [bring your own input](guide.md#input-contract).

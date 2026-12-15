"""Verify the direct Gappa and information policies against both measured panels."""

import subprocess
import sys
from pathlib import Path

from engine import table


def main():
    for folder in ["external", "transfer"]:
        predictions = (
            Path("report") if folder == "external" else Path("transfer")
        ) / "predictions.tsv"
        expected = {
            r["query"]: r for r in table(predictions) if r.get("arm", "ENA") == "ENA"
        }
        for method in ["gappa95", "information"]:
            out = Path("policy_check") / folder / method
            subprocess.run(
                [
                    sys.executable,
                    "place.py",
                    "--repo",
                    "..",
                    "--layout",
                    "aligned",
                    "--query",
                    folder + "/complete.fa",
                    "--policy",
                    method,
                    "--out",
                    str(out),
                ],
                check=True,
            )
            actual = {
                r["query"]: r["reported_species_id"] for r in table(out / "calls.tsv")
            }
            assert actual == {k: r[method] for k, r in expected.items()}, (
                method,
                folder,
            )
            print(method, folder, len(actual), "decision matches")


if __name__ == "__main__":
    main()

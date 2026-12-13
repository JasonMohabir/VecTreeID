"""End-user behavior for the new entry point, audit files and failure handling."""

import contextlib
import csv
import hashlib
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from vectreeid import ROOT
from vectreeid.cli import arguments, main
from vectreeid.pipeline import publish
from vectreeid.results import batch_assignment, sample_results
import pandas as pd


class ExtensionTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.out = Path(temp.name) / "output"
        self.example = ROOT / "examples" / "ITS2"

    def test_detect_marker_and_default_output(self):
        args = arguments([str(self.example)])
        self.assertTrue(args.bundled)
        self.assertEqual(args.amplicon, "ITS2")
        self.assertEqual(args.working_directory, Path("results/ITS2"))
        self.assertTrue(args.blast_only)

    def test_no_silent_fallback(self):
        self.out.mkdir()
        for marker in ("ITS2", "COX1"):
            (self.out / f"{marker}_seqtab.tsv").touch()
        for params in [[str(self.out)], ["--demo", "--run_tree"],
                       ["--bundled", "--amplicon", "COX1", "--blast_only", "--run_msa"],
                       [str(self.example / "ITS2_seqtab.tsv")], ["--demo", "--threads", "0"]]:
            with self.subTest(params=params), self.assertRaises(SystemExit) as exc, contextlib.redirect_stderr(io.StringIO()):
                arguments(params)
            self.assertEqual(exc.exception.code, 2)

    def test_preflight_has_no_writes(self):
        with contextlib.redirect_stdout(io.StringIO()) as stdout, patch("subprocess.run") as execute:
            main(["--demo", "--check", "--out", str(self.out)])
        execute.assert_not_called()
        self.assertIn("5 of 8", stdout.getvalue())
        self.assertFalse(self.out.exists())

    def test_two_asv_example_preserves_sample_count(self):
        with contextlib.redirect_stdout(io.StringIO()):
            main(["--demo", "--max_haplotypes_per_sample", "2", "--out", str(self.out)])
        with (self.out / "demo_ITS2.samples.tsv").open() as stream:
            samples = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(len(samples), 8)
        self.assertEqual(sum(int(row["assigned_asvs"]) > 0 for row in samples), 5)
        with (self.out / "demo_ITS2.batch_assignment.results.tsv").open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(len(rows), 7)
        for sample, expected in {"S04": [502, 145], "S08": [470, 154]}.items():
            reads = [int(row["ASV_ReadCount"]) for row in rows if row["batch_name"] == sample]
            self.assertEqual(reads, expected)

    def test_demo_outputs_and_manifest(self):
        with contextlib.redirect_stdout(io.StringIO()):
            main(["--demo", "--out", str(self.out)])
        with (self.out / "demo_ITS2.samples.tsv").open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        with (self.example / "expected.samples.tsv").open() as stream:
            expected = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(rows, expected)
        self.assertEqual(len(rows), 8)
        self.assertEqual(sum(r["status"] == "assigned" for r in rows), 5)
        self.assertEqual([r["status"] for r in rows[4:7]], ["sample_read_filter", "no_eligible_asvs", "no_reads"])
        self.assertEqual(rows[0]["taxon_id"], "112268")
        manifest = json.loads((self.out / "demo_ITS2.run.json").read_text())
        for name, checksum in manifest["output_sha256"].items():
            self.assertEqual(hashlib.sha256((self.out / name).read_bytes()).hexdigest(), checksum)
        self.assertIn("demo_ITS2.report.html", manifest["output_sha256"])

    def test_report_escapes_ids_and_preserves_filtered_samples(self):
        f = self.out.parent / "input"
        f.mkdir()
        (f / "ASVBimeras.txt").write_text("sequence\tbimera\nXXX\tFALSE\n")
        (f / "ITS2_seqtab.tsv").write_text("id\tXXX\n<script>abc</script>\t120\n")
        with contextlib.redirect_stdout(io.StringIO()):
            main([str(f), "--out", str(self.out)])
        html = (self.out / "input_ITS2.report.html").read_text()
        self.assertIn("&lt;script&gt;abc&lt;/script&gt;", html)
        self.assertNotIn("<script>abc", html)
        self.assertIn("No ASVs passed length", html)

    def test_failed_publication_restores_prior_success(self):
        self.out.mkdir()
        prefix = self.out / "temp" / "run"
        prefix.parent.mkdir()
        (self.out / "run.a").write_text("previous")
        (self.out / "run.b").mkdir()
        for key in ("a", "b"):
            (prefix.parent / f"run.{key}").write_text("replace")
        with self.assertRaises(ValueError):
            publish(prefix, self.out)
        self.assertEqual((self.out / "run.a").read_text(), "previous")

    def test_fraction_and_rank_before_rounding(self):
        args = arguments(["--demo"])
        summary = pd.DataFrame({"PassedArtefactFilter": [True, True],
                                "PassedSpeciesAssignmentThreshold": [True, True],
                                "BLAST_TopHit_LCR": [("1", "A", "species", 1), ("2", "B", "species", 1)]},
                               index=["first", "second"])
        records = [("X", "first", 1000), ("X", "second", 1001),
                   ("Y", "first", 1001), ("Y", "second", 8999)]
        batch = batch_assignment(records, summary, args, self.out, set(summary.index))
        self.assertEqual(batch.asv_ix.tolist(), ["second", "second"])
        args.max_haplotypes_per_sample = 2
        batch = batch_assignment(records, summary, args, self.out, set(summary.index))
        self.assertEqual(batch.asv_ix.tolist(), ["second", "first", "second", "first"])
        self.assertAlmostEqual(batch.percent_reads.iloc[-1], 0.1001)
        batch.loc[0, "status"] = "no_hit"
        audit = list(sample_results([{"sample_id": "X", "status": "retained"}], batch))
        self.assertEqual(audit[0]["status"], "partial")

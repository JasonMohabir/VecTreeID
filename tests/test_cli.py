"""Exercise file handling and summaries with invented records and cached tool output."""
import contextlib
import csv
import io
import json
from pathlib import Path
import pickle
import runpy
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

SCRIPT = Path(__file__).resolve().parents[1] / "taxon_assignment.master.py"
SEQ = "X" * 60
QUERY = "ASV_16S_demo_1"
LEAF = "Reference_1|42|Example"
HIT = f"{QUERY}\tReference_1|('42',\t60\t60\t0\t0\t1\t60\t1\t60\t0\t60\tplus\t{SEQ}\n"


class CliTests(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory(prefix="test vec ")
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)
        self.counts = self.root / "16S_seqtab.tsv"
        self.counts.write_text(f"sample\t{SEQ}\n0007\t120\nNA\t130\n")
        (self.root / "ASVBimeras.txt").write_text(f"sequence\tbimera\n{SEQ}\tFalse\n")
        self.tax = self.root / "test.pkl"
        self.tax.write_bytes(pickle.dumps({"42": [("42", "Example", "species", 1)]}))
        self.blast = self.root / "demo_16S.blastn"
        self.blast.write_text(HIT)
        self.epa = self.root / "epa_result.jplace"
        self.data = {"tree": f"({LEAF}:0.1{{0}},other|43|Other:0.1{{1}});",
                     "fields": ["edge_num", "like_weight_ratio"],
                     "placements": [{"n": [QUERY], "p": [[0, 1.0]]}]}
        self.epa.write_text(json.dumps(self.data))

    def cli(self, *args):
        argv = [str(SCRIPT), "--amplicon", "16S", "--name", "demo",
                "--dada2_directory", str(self.root), "--working_directory", str(self.root),
                "--taxonomy_dictionary_path", str(self.tax), *args]
        self.err = io.StringIO()
        with patch.object(sys, "argv", argv), contextlib.redirect_stdout(io.StringIO()), \
                contextlib.redirect_stderr(self.err):
            runpy.run_path(str(SCRIPT), run_name="__main__")

    def rows(self, kind="batch_assignment"):
        with (self.root / f"demo_16S.{kind}.results.tsv").open() as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    def test_sample_ids_and_hit(self):
        self.cli("--blast_only")
        rows = self.rows()
        self.assertEqual([r["batch_name"] for r in rows], ["0007", "NA"])
        self.assertEqual([r["ASV_ReadCount"] for r in rows], ["120", "130"])
        self.assertIn("Example", rows[0]["TaxonomyAssignment"])

    def test_cached_tree_without_msa_or_external_commands(self):
        import ete3  # Allow dependency startup before guarding external commands.
        with patch("subprocess.run", side_effect=AssertionError("unexpected command")):
            self.cli()
        self.assertIn("Example", self.rows()[0]["TreeAssignment_Placements"])
        self.assertIn(LEAF, self.rows("tree")[0]["EPA_PlacementLeaves"])

    def test_no_hits(self):
        self.blast.write_text("# 0 hits found\n")
        self.epa.unlink()
        self.cli()
        self.assertEqual(self.rows()[0]["TaxonomyAssignment"], "Failed Artefact Filter")
        self.assertEqual(self.rows("blast"), [])

    def test_no_retained_samples(self):
        self.cli("--blast_only", "--min_sample_readcount", "999")
        self.assertEqual(self.rows(), [])
        self.assertEqual(self.rows("asv_assignment"), [])

    def test_no_abundant_records(self):
        self.cli("--blast_only", "--min_abundance_assignment", "1.0")
        self.assertEqual(self.rows(), [])

    def test_failed_tool_never_uses_old_results(self):
        with patch("subprocess.run", side_effect=subprocess.CalledProcessError(1, ["blastn"])) as run:
            with self.assertRaises(SystemExit):
                self.cli("--blast_only", "--run_blast", "--reference_database", "db with spaces")
            self.assertIn("blastn", self.err.getvalue())
            self.assertIn("db with spaces", run.call_args.args[0])
            self.assertTrue(run.call_args.kwargs["check"])
            self.assertFalse(run.call_args.kwargs.get("shell"))
        self.assertFalse((self.root / "demo_16S.batch_assignment.results.tsv").exists())

    def test_duplicate_sample_ids(self):
        self.counts.write_text(f"sample\t{SEQ}\na\t120\na\t130\n")
        with self.assertRaises(SystemExit):
            self.cli("--blast_only")
        self.assertIn("duplicate", self.err.getvalue().lower())

    def test_missing_cache(self):
        self.blast.unlink()
        with self.assertRaises(SystemExit):
            self.cli("--blast_only")
        self.assertIn("--run_blast", self.err.getvalue())

    def test_wrong_tree_cache(self):
        self.data["placements"][0]["n"] = ["another_batch"]
        self.epa.write_text(json.dumps(self.data))
        with self.assertRaises(SystemExit):
            self.cli()
        self.assertIn("query", self.err.getvalue().lower())

    def test_bad_cutoff(self):
        with self.assertRaises(SystemExit):
            self.cli("--min_identity", "1.1")
        self.assertIn("min_identity", self.err.getvalue())

    def test_unknown_edge(self):
        self.data["placements"][0]["p"][0][0] = 99
        self.epa.write_text(json.dumps(self.data))
        with self.assertRaises(SystemExit):
            self.cli()
        self.assertIn("edge", self.err.getvalue().lower())

    def test_no_eligible_lengths(self):
        with patch("subprocess.run", side_effect=AssertionError("unexpected command")):
            self.cli("--min_length", "61", "--run_blast", "--reference_database", "db")
        self.assertEqual(self.rows(), [])
        self.assertIn("No ASVs passed quality filters", (self.root / "demo_16S.asv.summary.txt").read_text())

    def test_r_implicit_sample_column(self):
        self.counts.write_text(f"{SEQ}\n007\t130\n")
        self.cli("--blast_only")
        self.assertEqual(self.rows()[0]["batch_name"], "007")

    def test_no_records_in_count_table(self):
        self.counts.write_text(f"sample\t{SEQ}\n")
        self.cli()
        self.assertEqual(self.rows(), [])

    def test_missing_dictionary_entry(self):
        self.tax.write_bytes(pickle.dumps({}))
        self.cli("--blast_only")
        self.assertEqual(self.rows()[0]["TaxonomyAssignment"], "No taxonomy dictionary match")

    def test_tied_hits_use_common_lineage(self):
        root = ("1", "Group", "family", 1)
        self.tax.write_bytes(pickle.dumps({key: [root, (key, item, "species", 2)]
                                          for key, item in [("42", "A"), ("43", "B")]}))
        self.blast.write_text(HIT + HIT.replace("Reference_1|('42',", "Other|43|B"))
        self.cli("--blast_only")
        self.assertIn("Group", self.rows()[0]["TaxonomyAssignment"])

    def test_species_filter_applies_to_chosen_hit(self):
        # A lower-identity record with greater coverage must not win after failing the threshold.
        self.blast.write_text(HIT.replace("60\t60", "55\t60") + HIT.replace(
            "Reference_1|('42',", "Other|43|B").replace("60\t60", "59\t59").replace(SEQ, SEQ[1:]))
        self.tax.write_bytes(pickle.dumps({"43": [("43", "B", "species", 2)]}))
        self.cli("--blast_only")
        self.assertIn("'43'", self.rows()[0]["TaxonomyAssignment"])

    def test_blank_sample(self):
        self.counts.write_text(f"sample\t{SEQ}\n\t131\n")
        with self.assertRaises(SystemExit):
            self.cli("--blast_only")
        self.assertIn("blank", self.err.getvalue().lower())

    def test_missing_bimera_flag(self):
        (self.root / "ASVBimeras.txt").write_text(f"sequence\tbimera\n{SEQ}\t?\n")
        with self.assertRaises(SystemExit):
            self.cli("--blast_only")
        self.assertIn("bimera", self.err.getvalue())

    def test_mismatched_cached_sequences(self):
        (self.root / "demo_16S_AllASVs.fas").write_text(f">{QUERY}\nOTHER\n")
        with self.assertRaises(SystemExit):
            self.cli("--blast_only")
        self.assertIn("--run_blast", self.err.getvalue())

    def test_incomplete_search_output_is_an_error(self):
        self.blast.write_text(f"# Query: {QUERY}\n" + HIT)
        with self.assertRaises(SystemExit):
            self.cli("--blast_only")
        self.assertIn("Incomplete BLAST", self.err.getvalue())

    def test_failed_rerun_preserves_prior_results(self):
        self.cli("--blast_only")
        saved = (self.root / "demo_16S.run.json").read_bytes()
        calls = self.rows()
        self.blast.write_text("# 0 hits found\n")
        with self.assertRaises(SystemExit):
            self.cli("--blast_only")
        self.assertIn("--run_blast", self.err.getvalue())
        self.assertEqual((self.root / "demo_16S.run.json").read_bytes(), saved)
        self.assertEqual(self.rows(), calls)

    def test_cache_reuse_keeps_record(self):
        for _ in range(3):
            self.cli()
            record = json.loads((self.root / "demo_16S.run.json").read_text())
            self.assertEqual(set(record["reused_sha256"]), {"demo_16S.blastn", "epa_result.jplace"})

    def test_separate_no_hit_status(self):
        self.blast.write_text("# 0 hits found\n")
        self.cli("--blast_only")
        self.assertEqual(self.rows()[0]["status"], "no_hit")

    def test_empty_results_keep_all_samples(self):
        self.cli("--blast_only", "--min_sample_readcount", "999")
        with (self.root / "demo_16S.samples.tsv").open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual([r["sample_id"] for r in rows], ["0007", "NA"])
        self.assertEqual([r["status"] for r in rows], ["sample_read_filter"] * 2)

    def test_saved_matches_require_same_query_content(self):
        self.cli("--blast_only")
        new = "Y" * len(SEQ)
        self.counts.write_text(f"sample\t{new}\n0007\t120\nNA\t130\n")
        (self.root / "ASVBimeras.txt").write_text(f"sequence\tbimera\n{new}\tFalse\n")
        with self.assertRaises(SystemExit):
            self.cli("--blast_only")
        self.assertIn("--run_blast", self.err.getvalue())
        self.assertEqual(self.rows("asv_assignment")[0]["ASVSeq"], SEQ)

    def test_changed_counts_can_reuse_identical_queries(self):
        self.cli("--blast_only")
        self.counts.write_text(f"sample\t{SEQ}\nA\t177\n")
        self.cli("--blast_only")
        self.assertEqual(self.rows()[0]["ASV_ReadCount"], "177")

    def test_changed_placement_queries_rejected(self):
        self.cli()
        path = self.root / "demo_16S.run.json"
        record = json.loads(path.read_text())
        record["query_sha256"]["placement"] = "f" * 64
        path.write_text(json.dumps(record))
        with self.assertRaises(SystemExit):
            self.cli()
        self.assertIn("--run_tree", self.err.getvalue())

    def test_reference_is_never_overwritten(self):
        original = self.tax.read_bytes()
        self.tax = self.root / "demo_16S.samples.tsv"
        self.tax.write_bytes(original)
        with self.assertRaises(SystemExit):
            self.cli("--blast_only")
        self.assertIn("--out", self.err.getvalue())
        self.assertEqual(self.tax.read_bytes(), original)

    def test_malformed_manifest_is_an_actionable_error(self):
        path = self.root / "demo_16S.run.json"
        for invalid in ["[]", "{", '{"parameters":[],"output_sha256":{}}', '{"reused_sha256":null}']:
            path.write_text(invalid)
            with self.subTest(invalid=invalid), self.assertRaises(SystemExit):
                self.cli("--blast_only")
            self.assertIn(path.name, self.err.getvalue())
            self.assertIn("--run_blast", self.err.getvalue())

    def test_input_hashes_preserved_with_duplicate_basenames(self):
        folder = self.root / "references"
        folder.mkdir()
        self.tax = folder / self.counts.name
        self.tax.write_bytes(pickle.dumps({"42": [("42", "Example", "species", 1)]}))
        self.cli("--blast_only")
        record = json.loads((self.root / "demo_16S.run.json").read_text())
        self.assertEqual(len(set(record["input_sha256"].values())), 3)

    def test_check_rejects_stale_query(self):
        self.cli("--blast_only")
        other = "Y" * len(SEQ)
        self.counts.write_text(f"sample\t{other}\nsample_1\t200\n")
        (self.root / "ASVBimeras.txt").write_text(f"sequence\tbimera\n{other}\tFalse\n")
        with self.assertRaises(SystemExit):
            self.cli("--blast_only", "--check")
        self.assertIn("Queries changed", self.err.getvalue())

    def test_previous_version_requires_unchanged_inputs(self):
        self.cli("--blast_only")
        path = self.root / "demo_16S.run.json"
        old = json.loads(path.read_text())
        del old["query_sha256"]
        path.write_text(json.dumps(old))
        self.cli("--blast_only")
        path.write_text(json.dumps(old))
        self.counts.write_text(f"sample\t{SEQ}\nsample_1\t201\n")
        with self.assertRaises(SystemExit):
            self.cli("--blast_only")
        self.assertIn("--run_blast", self.err.getvalue())

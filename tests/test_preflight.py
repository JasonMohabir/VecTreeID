"""Resource discovery for --check, without any tools or scientific data."""

from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import zipfile

from vectreeid.preflight import LINEAGE, check


class PreflightTests(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)
        self.args = SimpleNamespace(
            amplicon="ITS2", name="demo", bundled=True, input_fasta=None,
            working_directory=self.root / "future" / "results", temp_dir=self.root / "tmp",
            run_blast=True, run_tree=False, run_msa=False, blast_only=True)
        self.batch = SimpleNamespace(sequences={"key": "placeholder"}, notes=["Sample summary"])
        self.which = self.enterContext(patch("vectreeid.preflight.shutil.which", return_value="/bin/tool"))
        self.spec = self.enterContext(patch("vectreeid.preflight.find_spec", return_value=True))

    def run_check(self):
        return "\n".join(check(self.args, self.batch, self.root))

    def test_bundled_check_never_creates_output_or_runs_tools(self):
        (self.root / "ITS2.reference.fasta").write_text("placeholder")
        with zipfile.ZipFile(self.root / "taxonomy.zip", "w") as archive:
            archive.writestr(LINEAGE, "placeholder")
        with patch("subprocess.run", side_effect=AssertionError("unexpected command")):
            self.assertIn("Sample summary", self.run_check())
        self.assertEqual([c.args[0] for c in self.which.call_args_list], ["blastn", "makeblastdb"])
        self.assertFalse(self.args.working_directory.parent.exists())
        self.assertFalse(self.args.temp_dir.exists())

    def test_aggregate_problems(self):
        self.args.amplicon = "COX1"
        self.args.blast_only = False
        self.args.run_msa = self.args.run_tree = True
        self.args.reference_tree = self.root / "missing.nwk"
        self.which.return_value = self.spec.return_value = None
        self.args.temp_dir.write_text("file")
        with zipfile.ZipFile(self.root / "taxonomy.zip", "w") as archive:
            archive.writestr("wrong", "placeholder")
        with self.assertRaises(ValueError) as error:
            self.run_check()
        for text in ("--temp_dir", "COX1.reference.msa", "missing.nwk", LINEAGE,
                     "ete3", "mafft", "epa-ng", "blastn", "makeblastdb"):
            self.assertIn(text, str(error.exception))

    def test_empty_input_skips_tools_and_references(self):
        self.batch.sequences.clear()
        self.assertIn("empty tables", self.run_check())
        self.which.assert_not_called()

    def test_output_parent_is_a_file(self):
        self.args.working_directory.parent.write_text("file")
        with self.assertRaisesRegex(ValueError, "--working_directory"):
            self.run_check()

    def test_custom_database_layouts(self):
        self.args.bundled = False
        self.args.taxonomy_dictionary_path = self.root / "dictionary"
        self.args.taxonomy_dictionary_path.write_bytes(b"placeholder")
        for style, suffixes in [("direct", ["nhr", "nin", "nsq"]),
                                ("multi", ["00.nhr", "00.nin", "00.nsq"]), ("alias", ["nal"])]:
            with self.subTest(style=style):
                db = self.args.reference_database = self.root / f"db.{style}"
                with self.assertRaisesRegex(ValueError, "--reference_database"):
                    self.run_check()
                for suffix in suffixes:
                    Path(f"{db}.{suffix}").write_text("placeholder")
                self.assertIn(str(db), self.run_check())

    def test_cached_only_uses_required_files(self):
        self.args.bundled = self.args.run_blast = self.args.blast_only = False
        self.args.working_directory = self.root
        self.args.amplicon = "COX1"
        self.args.taxonomy_dictionary_path = self.root / "dictionary"
        cache = self.root / "demo_COX1.blastn"
        cache.write_text("# No hits\n")
        self.assertIn("No cached hits", self.run_check())
        cache.write_text("row\n")
        self.args.taxonomy_dictionary_path.write_text("placeholder")
        with self.assertRaisesRegex(ValueError, "--run_tree"):
            self.run_check()
        (self.root / "epa_result.jplace").write_text("legacy")
        self.assertIn("/epa_result.jplace", self.run_check())
        (self.root / "demo_COX1.epa_result.jplace").write_text("new")
        self.assertIn("/demo_COX1.epa_result.jplace", self.run_check())
        self.which.assert_not_called()

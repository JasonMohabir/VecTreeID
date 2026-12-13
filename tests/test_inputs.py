"""Input integrity, filter boundaries and per-sample accounting."""

from contextlib import redirect_stderr
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

from vectreeid.cli import arguments
from vectreeid.inputs import read_counts


class InputTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        self.args = SimpleNamespace(input_fasta=None, dada2_directory=root, name="demo",
                                    amplicon="test", min_length=3, max_length=5,
                                    min_asv_readcount=100, min_sample_readcount=100)
        self.table = root / "test_seqtab.tsv"
        self.flags = root / "ASVBimeras.txt"
        self.flags.write_text("sequence\tbimera\nXXX\tF\nYYYY\tFALSE\n")
        self.table.write_text("sample\tXXX\n007\t120\n")

    def test_all_sample_headings_and_record_order(self):
        for heading in ("sample\t", "\t", ""):
            with self.subTest(heading=heading):
                self.table.write_text(f'{heading}yyyy\txxx\n"NA"\t100\t110\n"007"\t130\t0\n')
                batch = read_counts(self.args)
                self.assertEqual(list(batch.sequences.values()), ["XXX", "YYYY"])
                self.assertEqual(batch.records, [("NA", "ASV_test_demo_1", 110),
                                                 ("NA", "ASV_test_demo_2", 100),
                                                 ("007", "ASV_test_demo_2", 130)])

    def test_filter_status_and_totals(self):
        self.flags.write_text("sequence\tbimera\nXXX\t0\nYYY\tF\nMMM\tFalse\nTTT\t1\nXXXXX\tF\n")
        self.table.write_text("sample\tXXX\tYYY\tMMM\tTTT\tXXXXX\n"
                              "zero\t0\t0\t0\t0\t0\n"
                              "ineligible\t0\t0\t0\t10\t50\n"
                              "low_sample\t100\t0\t0\t0\t0\n"
                              "low_asvs\t0\t100\t40\t0\t0\n"
                              "kept\t120\t0\t10\t10\t0\n")
        batch = read_counts(self.args)
        self.assertEqual([(s["sample_id"], s["input_reads"], s["retained_reads"], s["status"])
                          for s in batch.samples],
                         [("zero", 0, 0, "no_reads"), ("ineligible", 60, 0, "no_eligible_asvs"),
                          ("low_sample", 100, 0, "sample_read_filter"),
                          ("low_asvs", 140, 0, "asv_read_filter"), ("kept", 140, 120, "retained")])
        self.assertEqual(batch.records, [("kept", "ASV_test_demo_1", 120)])

    def test_independent_thresholds_and_implicit_flag_row_names(self):
        self.flags.write_text("sequence\tbimera\n1\tXXX\tF\n2\tYYYY\tF\n")
        self.table.write_text("sample\tXXX\tYYYY\na\t75\t0\nb\t75\t50\n")
        self.assertEqual(read_counts(self.args).records, [("b", "ASV_test_demo_1", 75)])

    def test_empty_table(self):
        self.table.write_text("sample\tXXX\n")
        batch = read_counts(self.args)
        self.assertEqual(batch.samples, [])
        self.assertEqual(batch.sequences, {})

    def test_sample_only_table_preserves_ids(self):
        for heading in ("sample", "Sample ID", "Sample tag", '""'):
            with self.subTest(heading=heading):
                self.table.write_text(f"{heading}\n001\nsite 2\n")
                batch = read_counts(self.args)
                self.assertEqual([r["sample_id"] for r in batch.samples], ["001", "site 2"])
                self.assertEqual([r["status"] for r in batch.samples], ["no_reads", "no_reads"])

    def test_wrong_delimiter_is_not_a_zero_read_sample(self):
        for sep in (",", " ", ";"):
            with self.subTest(sep=sep), self.assertRaisesRegex(ValueError, "seqtab.*tabs"):
                self.table.write_text(f"sample{sep}XXX\n001{sep}650\n")
                read_counts(self.args)

    def test_malformed_sequences_even_when_both_tables_agree(self):
        for heading, column in (("sample\t", 2), ("", 1)):
            with self.subTest(heading=heading), self.assertRaisesRegex(ValueError, f"seqtab.*column {column}"):
                self.flags.write_text("sequence\tbimera\nX?X\tFALSE\n")
                self.table.write_text(f"{heading}X?X\n001\t650\n")
                read_counts(self.args)

    def test_wrong_column_counts(self):
        for table in ("sample\tXXX\nA\t100\t110\n", "XXX\tYYYY\nA\t100\n",
                      "sample\tXXX\nA\t120\nB\n", "sample\tXXX\nA\t120\nB\t1\t2\n"):
            with self.subTest(table=table), self.assertRaisesRegex(ValueError, "seqtab"):
                self.table.write_text(table)
                read_counts(self.args)

    def test_invalid_samples_and_counts(self):
        for row in ("a\t1", " \t2", "b\t-2", "b\t1.5", "b\t1e3", "b\t", "b\tNaN"):
            with self.subTest(row=row), self.assertRaisesRegex(ValueError, "line 3"):
                self.table.write_text(f"sample\tXXX\na\t120\n{row}\n")
                read_counts(self.args)

    def test_incomplete_or_invalid_flags(self):
        for rows in ("YYY\tF", "XXX\t?","XXX\tT\nxxx\tF", "XXX\t0\t1"):
            with self.subTest(rows=rows), self.assertRaisesRegex(ValueError, "ASVBimeras"):
                self.flags.write_text(f"sequence\tbimera\n{rows}\n")
                read_counts(self.args)

    def test_fasta_without_measured_counts(self):
        self.args.input_fasta = self.table
        self.table.write_text(">one note\nxx\nx\n>002\nXX\n")
        batch = read_counts(self.args)
        self.assertEqual(batch.sequences, {"one": "XXX", "002": "XX"})
        self.assertEqual(batch.records, [("one", "one", 1), ("002", "002", 1)])
        self.assertEqual(batch.samples, [dict(sample_id=k, input_reads=None, retained_reads=None,
                                              status="retained") for k in ("one", "002")])

    def test_fasta_warns_only_for_explicit_count_options(self):
        base = ["--amplicon", "ITS2", "--input_fasta", str(self.table)]
        with redirect_stderr(StringIO()) as warnings:
            defaults = arguments(base)
            custom = arguments(["--demo", "--min_sample_readcount", "0"])
        self.assertEqual(warnings.getvalue(), "")
        self.assertEqual((defaults.min_asv_readcount, defaults.min_sample_readcount), (100, 100))
        self.assertEqual(custom.min_sample_readcount, 0)
        with redirect_stderr(StringIO()) as warnings:
            arguments(base + ["--min_asv_readcount", "100", "--min_sample_readcount", "0"])
        self.assertEqual(len(warnings.getvalue().splitlines()), 1)
        self.assertIn("--min_sample_readcount", warnings.getvalue())
        self.assertIn("--min_asv_readcount", warnings.getvalue())
        with redirect_stderr(StringIO()) as warnings:
            arguments(base + ["--min_asv_readcount", "500"])
        self.assertNotIn("--min_sample_readcount", warnings.getvalue())

    def test_malformed_fasta(self):
        self.args.input_fasta = self.table
        for text in ("", "XXX\n>A\nXXX", ">A\n>B\nXXX", "> \nXXX", ">A\nX3", ">A\nX\n>A note\nX"):
            with self.subTest(text=text), self.assertRaisesRegex(ValueError, "FASTA"):
                self.table.write_text(text)
                read_counts(self.args)

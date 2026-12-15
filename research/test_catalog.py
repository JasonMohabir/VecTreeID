import io
import pickle
import unittest

from catalog import Plain, parse, signature, taxonomy_fields


class CatalogTests(unittest.TestCase):
    def test_normalized_ids(self):
        self.assertEqual(
            parse("Reference_1|2|Alpha-beta"), ("Reference_1", "2", "Alpha-beta", "")
        )
        self.assertEqual(
            parse("Reference_2|('3', 'Alpha', 'genus', 2)"),
            ("Reference_2", "3", "Alpha", "genus"),
        )
        with self.assertRaises(ValueError):
            parse("Reference_1|missing|Alpha")

    def test_lineage(self):
        lineage = [
            ("1", "Alpha", "genus", 2),
            ("2", "Alpha beta", "species", 3),
            ("3", "Alpha beta gamma", "subspecies", 4),
        ]
        row, flags = taxonomy_fields("3", "Alpha-beta-gamma", "subspecies", lineage)
        self.assertEqual(row["species_id"], "2")
        self.assertEqual(flags, [])
        _, flags = taxonomy_fields("4", "Alpha-delta", "species", [])
        self.assertIn("missing_lineage", flags)

    def test_restricted_reader(self):
        obj = {"a": [("x", 1)]}
        self.assertEqual(Plain(io.BytesIO(pickle.dumps(obj))).load(), obj)
        with self.assertRaises(pickle.UnpicklingError):
            Plain(io.BytesIO(pickle.dumps(str))).load()

    def test_mask(self):
        self.assertEqual(signature("ACGTAA", (2, 2)), "ACAA")

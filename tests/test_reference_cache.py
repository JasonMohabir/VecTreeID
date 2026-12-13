"""Tiny synthetic reference bundles exercise cache behavior without real data."""

import json
from pathlib import Path
import pickle
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from zipfile import ZipFile

from vectreeid.preflight import LINEAGE
from vectreeid.reference_cache import bundled_lineages
from vectreeid.stages import lcr


class ReferenceCacheTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.refs = Path(tmp.name)
        self.cache = self.refs / "cache"
        self.root = ("1", "Group", "family", 1)
        self.taxonomy = {i: [self.root, (i, f"Item {i}", "species", 2)] for i in ["02", "3", "4"]}
        self.write_archive()
        self.msa = self.refs / "COX1.reference.msa"
        self.msa.write_text(">A|02|Example\nXXX\n>B|02|Duplicate\nXXX\n")
        self.fa = self.refs / "ITS2.reference.fasta"
        self.fa.write_text(">C|('3', 'Example name', 'species', 2)\nXXX\n>D|5|Missing\nXXX\n")

    def write_archive(self):
        with ZipFile(self.refs / "taxonomy.zip", "w") as archive:
            archive.writestr(LINEAGE, pickle.dumps(self.taxonomy))

    def test_no_cache_returns_all_lineages(self):
        self.assertEqual(bundled_lineages(self.refs, None), self.taxonomy)
        self.assertFalse(self.cache.exists())

    def test_reuse_preserves_ties_and_missing_ids(self):
        initial = bundled_lineages(self.refs, self.cache)
        self.assertEqual(initial, {k: self.taxonomy[k] for k in ("02", "3")})
        with patch("vectreeid.stages.LineageReader", side_effect=AssertionError("unexpected reload")):
            cached = bundled_lineages(self.refs, self.cache)
        self.assertEqual(cached, initial)
        self.assertEqual(lcr({"02", "3"}, cached), self.root)
        self.assertEqual(lcr({"02", "5"}, cached), "No taxonomy dictionary match")

    def test_source_changes_invalidate_cache(self):
        bundled_lineages(self.refs, self.cache)
        self.fa.write_text(">C|4|Other\nXXX\n")
        self.assertEqual(set(bundled_lineages(self.refs, self.cache)), {"02", "4"})
        self.msa.unlink()
        self.assertEqual(set(bundled_lineages(self.refs, self.cache)), {"4"})
        self.taxonomy["4"].append(("6", "Detail", "test", 3))
        self.write_archive()
        self.assertEqual(bundled_lineages(self.refs, self.cache), {"4": self.taxonomy["4"]})

    def test_rebuild_corrupt_and_edited_data(self):
        initial = bundled_lineages(self.refs, self.cache)
        path, = self.cache.glob("*.json")
        for bad in ("{", path.read_text().replace("Item 3", "Broken")):
            path.write_text(bad)
            self.assertEqual(bundled_lineages(self.refs, self.cache), initial)
            self.assertEqual(json.loads(path.read_text())["lineages"]["3"][-1][1], "Item 3")

    def test_interrupted_write_leaves_no_partial_file(self):
        with patch.object(Path, "replace", side_effect=OSError("interrupted")):
            with self.assertRaisesRegex(OSError, "interrupted"):
                bundled_lineages(self.refs, self.cache)
        self.assertEqual(list(self.cache.iterdir()), [])

import unittest

import numpy as np

from design import mask
from engine import (
    P,
    annotate,
    fa,
    merged,
    predict,
    table,
    tree_messages,
    unique,
)


class Cases(unittest.TestCase):
    def test_reverse_edge(self):
        ids = {"a": "s1", "b": "s1", "c": "s2", "d": "s3"}
        a = tree_messages("((a:0.03{0},b:0.04{1}):0.6{2},c:0.01{3},d:0.05{4});", ids)
        b = tree_messages("((c:0.01{3},d:0.05{4}):0.6{2},a:0.03{0},b:0.04{1});", ids)
        same = dict(like_weight_ratio=1.0, pendant_length=0.002)
        for x in [0, 0.2, 0.29, 0.4, 0.6]:
            v = annotate(a[2], dict(same, distal_length=x))
            w = annotate(b[2], dict(same, distal_length=0.6 - x))
            self.assertEqual(v[0], w[0])
            self.assertEqual(v[1:3], w[1:3][::-1])
            np.testing.assert_allclose(v[3:], w[3:], atol=1e-9)

    def test_ties(self):
        self.assertEqual(unique(merged(([(0, "a")], 0.2), ([(0, "b")], 0.2))), "")
        self.assertEqual(unique(merged(([(0, "a")], 0.2), ([(0, "a")], 0.2))), "a")

    def test_decisions(self):
        row = dict(
            nearest="a",
            candidate="Genus example",
            genus="Genus",
            d1=2,
            d2=7,
            gap=5,
            observed=451,
            total=0.99999,
            support=0.96,
            genus_gap=5,
            genus_support=0.96,
        )
        self.assertEqual(predict(dict(row), {})["decision"], "species")
        self.assertEqual(predict(dict(row, nearest=""), {})["decision"], "genus")
        self.assertEqual(predict(dict(row, gap=1), {})["decision"], "genus")
        self.assertEqual(predict(dict(row, total=0.98), {})["decision"], "defer")
        self.assertEqual(predict(dict(row, support=0.93), {})["decision"], "genus")

    def test_messages(self):
        with self.assertRaises(ValueError):
            tree_messages("(a:0.2{0},b:0.2{1},c:0.2{2});", {"a": "1", "b": "2"})

    def test_missing(self):
        self.assertEqual(len(mask("A" * 641)), 641)
        self.assertEqual(mask("A" * 641).count("N"), 190)

    def test_public_lengths(self):
        if not P("external/complete.fa").exists():
            self.skipTest("External panel unavailable")
        for s in fa("external/complete.fa").values():
            self.assertEqual(len(s), 641)

    def test_all_queries(self):
        if not P("replay/public0/calls.tsv").exists():
            self.skipTest("Run replay.py first")
        for d, tag, n in [
            ("replay", "field", 228),
            ("replay", "public", 460),
            ("partial", "field", 228),
        ]:
            if not P(d).exists():
                continue
            rows = table(P(d) / (tag + "_invariance.tsv"))
            self.assertEqual(len(rows), n)
            self.assertFalse(any(int(r["label_change"]) for r in rows))


if __name__ == "__main__":
    unittest.main()

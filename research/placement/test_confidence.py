"""Synthetic checks for continuity, unresolved calls and frozen cutoffs."""

import random
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import confidence as c
import information
import numpy as np
from scipy.sparse import csr_matrix
from synthesis import gappa_calls


def thresholded(pairs, cutoff):
    return {
        k: label if label and score >= cutoff else ""
        for k, (label, score) in pairs.items()
    }


class ConfidenceTests(unittest.TestCase):
    def test_gappa_absolute_masses(self):
        text = """name\ttaxopath\taLWR
only_ancestor\tL;F;G\t1
low\tL;F;G\t1
low\tL;F;G;01\t0.53
low\tL;F;G;02\t0.10
tied\tL;F;G;01\t0.4
tied\tL;F;G;02\t0.4
pass\tL;F;G;02\t0.95
repeat\tL;F;G;03\t0.97
repeat\tL;F;G;03\t0.91
conflict\tL;F;G;01\t0.96
conflict\tL;F;G;02\t0.98
"""
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "per_query.tsv"
            path.write_text(text)
            pairs = c.gappa_scores(path)
            old = {q: d["gappa95"] for q, d in gappa_calls(path).items()}
        self.assertEqual(thresholded(pairs, 0.95), old)
        self.assertEqual(pairs["low"], ("01", 0.53))
        self.assertEqual(pairs["repeat"], ("03", 0.91))
        self.assertEqual(pairs["pass"], ("02", 0.95))
        for q in ("only_ancestor", "tied", "conflict"):
            self.assertEqual(pairs[q], ("", 0.0))

    def test_information_preserves_calls_and_order_independence(self):
        a = "".join(random.Random(11).choices("AC", k=641))
        b = "".join(random.Random(12).choices("GT", k=641))
        refs, labels = {"x": a, "y": b}, {"x": "01", "y": "02"}
        queries = {
            "A": a,
            "B": b,
            "masked": a[:227] + "N" * 190 + a[-224:],
            "N": "N" * 641,
        }
        for n in (60, 190, 227, 450, 540):
            queries[str(n)] = a[:n] + b[n:]
        pairs = c.information_scores(refs, queries, labels)
        old = information.compare(refs, queries, labels)
        self.assertEqual(
            thresholded(pairs, 0.60), {k: r["information"] for k, r in old.items()}
        )
        self.assertEqual(pairs["A"], pairs["masked"])
        self.assertEqual(pairs["N"], ("", 0.0))
        self.assertEqual(pairs["A"][0], "01")
        self.assertTrue(all(0 <= v <= 1 for _, v in pairs.values()))
        self.assertEqual(
            pairs,
            c.information_scores(refs, dict(reversed(list(queries.items()))), labels),
        )

    def test_minimum_of_full_and_bootstrap_support(self):
        words = np.arange(100)
        weights = np.ones(100)
        draws = np.random.default_rng(9).integers(
            100, size=(100, information.DRAW_SIZE)
        )
        for first, second in [(22, 0), (80, 0), (100, 98), (100, 100)]:
            # First and second classes cover nested prefixes of query words.
            refs = csr_matrix(np.column_stack((words < first, words < second)))
            pair = c._information_score(words, 9, ["X", "Y"], refs, weights)
            matches = (draws < first).sum(axis=1)
            wins = matches > (draws < second).sum(axis=1)
            expected = min(first / 100, matches[wins].sum() / draws.size)
            self.assertAlmostEqual(pair[1], expected)
            self.assertEqual(pair[0], "X" if expected else "")
            frozen = information._call(words, 9, ["X", "Y"], refs, weights)
            self.assertEqual(pair[0] if pair[1] >= 0.60 else "", frozen)


if __name__ == "__main__":
    unittest.main()

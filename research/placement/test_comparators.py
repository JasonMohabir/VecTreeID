"""Unit tests using fictional sequences, no reference library required."""

import math
import random
import unittest

import numpy as np

import comparators as c


def artificial(seed, alphabet="ACGT"):
    return "".join(random.Random(seed).choices(alphabet, k=641))


class ComparatorTests(unittest.TestCase):
    def setUp(self):
        self.a = artificial(76, "AC")
        self.b = artificial(19, "GT")
        self.ref = {"r1": self.a, "r2": self.b}
        self.labels = {"r1": "01", "r2": "02"}

    def test_mask_never_bridges_windows_or_missing_sites(self):
        for hidden in ("N", "G", "A"):
            sequence = "A" * 227 + hidden * 190 + "C" * 224
            self.assertEqual(list(c._words(sequence)), [0, 21845])
        self.assertEqual(len(c._words(("A" * 7 + "N" + "C" * 7).ljust(641, "-"))), 0)
        self.assertEqual(list(c._words("t" * 641)), [65535])

    def test_perfect_separation_and_invariance(self):
        q = {"alpha": self.a, "beta": self.b}
        original = c.compare(self.ref, q, self.labels)
        self.assertEqual(original["alpha"], dict.fromkeys(c.METHODS, "01"))
        self.assertEqual(original["beta"], dict.fromkeys(c.METHODS, "02"))
        # A reference duplicate under the same label must not cause a
        # cross-label conflict in the nearest-word vote.
        ref = {"r3": self.a, "r2": self.b, "r1": self.a}
        shadow = self.a[:227] + "N" * 190 + self.a[-224:]
        other = c.compare(ref, {"renamed": shadow, **q}, {**self.labels, "r3": "01"})
        self.assertEqual(other["renamed"], original["alpha"])
        self.assertEqual(other["alpha"], original["alpha"])
        self.assertEqual(other["beta"], original["beta"])

    def test_conflicting_identical_records(self):
        calls = c.compare({"r1": self.a, "r2": self.a}, {"q": self.a}, self.labels)
        self.assertEqual(calls["q"], dict.fromkeys(c.METHODS, ""))

    def test_abstentions_and_tiny_query(self):
        calls = c.compare(
            {"a": "A" * 641, "b": "C" * 641, "c": "C" * 641},
            {"empty": "N" * 641, "foreign": "T" * 641, "tiny": "A" * 641},
            {"a": "one", "b": "many", "c": "many"},
        )
        self.assertEqual(calls["empty"], dict.fromkeys(c.METHODS, ""))
        self.assertEqual(calls["foreign"], calls["empty"])
        self.assertEqual(calls["tiny"], dict(nb8="one", nb8_boot80="", word8_boot80=""))

    def test_sparse_score_matches_explicit_log_likelihood(self):
        ref = {str(i): artificial(i) for i in range(4)}
        ref["4"] = ref["0"]
        labels = dict(zip(ref, ("X", "Y", "Y", "Z", "X")))
        species, _, _, gain, penalty = c._fit(ref, labels)
        present = {k: set(c._words(seq)) for k, seq in ref.items()}
        words = c._words(artificial(61))
        sparse = np.asarray(gain[words].sum(axis=0)).ravel() - len(words) * penalty
        explicit = []
        for label in species:
            records = [k for k in ref if labels[k] == label]
            score = 0
            for w in words:
                prior = (sum(w in s for s in present.values()) + 0.5) / (len(ref) + 1)
                count = sum(w in present[k] for k in records)
                score += math.log((count + prior) / (len(records) + 1))
            explicit.append(score)
        np.testing.assert_allclose(
            sparse - sparse[0], np.subtract(explicit, explicit[0]), atol=1e-8, rtol=0
        )

    def test_resampling_is_order_independent(self):
        x, y = artificial(17), artificial(24)
        ref = {"x": x, "y": y}
        labels = {"x": "X", "y": "Y"}
        query = x[:227] + "N" * 190 + y[-224:]
        result = c.compare(ref, {"one": query}, labels)["one"]
        other = c.compare(
            {"y": y, "x": x}, {"first": x, "two": query}, {**labels, "two": "Y"}
        )["two"]
        self.assertEqual(other, result)
        self.assertEqual(result["word8_boot80"], "")
        self.assertEqual(result["nb8_boot80"], "")

    def test_reject_incomplete_training_or_coordinates(self):
        for ref, query, labels in [
            ({}, {}, {}),
            (self.ref, {"bad": "A" * 451}, self.labels),
            (self.ref, {}, {"r1": "01"}),
            ({"r1": "N" * 641}, {}, self.labels),
        ]:
            with self.assertRaises(ValueError):
                c.compare(ref, query, labels)


if __name__ == "__main__":
    unittest.main()

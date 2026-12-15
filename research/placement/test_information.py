"""Fictional tests for the information-weighted comparator."""

import math
import random
import unittest

import numpy as np
from scipy.sparse import csr_matrix

import information as info


def fixture(seed, alphabet):
    return "".join(random.Random(seed).choices(alphabet, k=641))


class InformationTests(unittest.TestCase):
    def test_fully_separated_and_missing_queries(self):
        a, b = fixture(1, "AC"), fixture(2, "GT")
        masked = a[:227] + "N" * 190 + a[-224:]
        queries = {"a": a, "b": b, "c": masked, "d": "N" * 641, "e": "T" * 641}
        ref, labels = {"x": a, "y": b}, {"x": "001", "y": "002"}
        result = info.compare(ref, queries, labels)
        self.assertEqual(
            [result[q]["information"] for q in queries], ["001", "002", "001", "", ""]
        )
        other = info.compare(
            {"y": b, "x": a}, dict(reversed(list(queries.items()))), labels
        )
        self.assertEqual(other, result)

    def test_idf_balances_species_and_retains_unseen_mass(self):
        ref = {"a": "A" * 641, "b": "C" * 641, "c": "C" * 641}
        species, representatives, weight = info._model(
            ref, {"a": "X", "b": "X", "c": "Y"}
        )
        # AAAAAAAA appears in half of X, CCCCCCCC in half of X and all of Y.
        self.assertAlmostEqual(weight[0], math.log(3 / 1.5))
        self.assertAlmostEqual(weight[21845], math.log(3 / 2.5))
        self.assertAlmostEqual(weight[65535], math.log(3))
        self.assertEqual(list(species), ["X", "Y"])
        self.assertEqual(
            representatives[[0, 21845]].toarray().tolist(), [[1, 0], [0, 1]]
        )

    def test_ubiquitous_words_and_conflicting_owners(self):
        a = fixture(9, "AGCT")
        ref = {"a": a, "b": a}
        result = info.compare(ref, {"query": a}, {"a": "X", "b": "Y"})
        self.assertEqual(result["query"]["information"], "")
        # With a third class the shared words now have positive weight,
        # but the conflict between two equally good species persists.
        ref["c"] = fixture(11, "AGCT")
        result = info.compare(ref, {"query": a}, {"a": "X", "b": "Y", "c": "Z"})
        self.assertEqual(result["query"]["information"], "")

    def test_absolute_evidence_and_bootstrap_agreement_are_distinct(self):
        n = 100

        def classify(first, second):
            x = np.zeros((n, 2), dtype=np.int32)
            x[:first, 0], x[:second, 1] = 1, 1
            return info._call(np.arange(n), 9, ["X", "Y"], csr_matrix(x), np.ones(n))

        self.assertEqual(classify(20, 0), "")  # unique best, little matched evidence
        self.assertEqual(classify(100, 99), "")  # perfect match, many tied trials
        self.assertEqual(classify(100, 10), "X")

    def test_unseen_words_can_outweigh_a_raw_majority(self):
        x = np.zeros((100, 2), dtype=np.int32)
        x[:80, 0] = 1
        weights = np.ones(100)
        weights[80:] = 5
        result = info._call(np.arange(100), 3, ["A", "B"], csr_matrix(x), weights)
        self.assertEqual(result, "")


if __name__ == "__main__":
    unittest.main()

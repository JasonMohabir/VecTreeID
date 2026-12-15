"""Fictional inputs only. Run beside novelty.py with python -m unittest test_novelty."""

import unittest

from novelty import compare

REF = {n: n * 641 for n in "ACGT"}
LABELS = {
    n: dict(
        species=str(i + 1),
        name="fictional " + n,
        genus="Left" if n in "AC" else "Right",
    )
    for i, n in enumerate(REF)
}


class NoveltyTests(unittest.TestCase):
    def test_prior_and_empty_observation(self):
        # One record, one genus. New genus = 3/4, new species in the
        # represented genus = 1/4 * 3/4, known species = 1/4 * 1/4.
        result = compare({"A": REF["A"]}, {"q": "N" * 641}, LABELS)["q"]
        self.assertAlmostEqual(result["py_missing"], 15 / 16)
        self.assertEqual(result["py_species"], "")
        self.assertEqual(result["py_genus"], "")

    def test_one_observed_position(self):
        # For A at a single position, the global, genus and species
        # predictive probabilities are 1/2, 3/4 and 7/8 respectively.
        observed = "A" + "N" * 640
        result = compare({"A": REF["A"]}, {"q": observed}, LABELS)["q"]
        missing = (3 / 4) * (1 / 2) + (3 / 16) * (3 / 4)
        total = missing + (1 / 16) * (7 / 8)
        self.assertAlmostEqual(result["py_missing"], missing / total)

    def test_masks_and_unseen_species_in_known_genus(self):
        # The mixed sequence has strong left-genus evidence but is
        # inconsistent with either homogeneous reference species.
        queries = {
            "match": "A" * 641,
            "masked": "A" * 227 + "N" * 190 + "A" * 224,
            "other_center": "A" * 227 + "C" * 190 + "A" * 224,
            "mixed": "AC" * 320 + "A",
        }
        ans = compare(REF, queries, LABELS)
        self.assertEqual(ans["masked"], ans["match"])
        self.assertEqual(ans["masked"], ans["other_center"])
        self.assertEqual(ans["match"]["py_species"], "1")
        self.assertEqual(ans["match"]["py_genus"], "Left")
        self.assertLess(ans["match"]["py_missing"], 0.05)
        self.assertEqual(ans["mixed"]["py_species"], "")
        self.assertEqual(ans["mixed"]["py_genus"], "Left")
        self.assertGreater(ans["mixed"]["py_missing"], 0.95)

    def test_new_genus_and_metadata_isolation(self):
        # A held-out label must not enter the fitted species or genus list.
        data = compare({"A": REF["A"]}, {"outside": REF["T"]}, LABELS)["outside"]
        self.assertGreater(data["py_missing"], 0.99)
        self.assertEqual(data["py_genus"], "")
        self.assertEqual(data["py_species"], "")
        self.assertEqual(compare(REF, {}, LABELS), {})

    def test_invalid_reference(self):
        with self.assertRaises(ValueError):
            compare({}, {}, LABELS)
        with self.assertRaises(ValueError):
            compare(REF, {"bad": "A" * 640}, LABELS)
        bad = dict(LABELS, C=dict(species="1", genus="Wrong"))
        with self.assertRaises(ValueError):
            compare(REF, {}, bad)


if __name__ == "__main__":
    unittest.main()

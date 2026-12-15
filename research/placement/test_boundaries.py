import unittest

from boundaries import oracle, upper


class BoundsTests(unittest.TestCase):
    def test_conflicting_patterns(self):
        row = oracle([("x", "a"), ("x", "a"), ("x", "b"), ("z", "a")])
        self.assertEqual(row["minimum_mistakes"], 1)
        self.assertEqual(row["record_ceiling"], 0.75)
        self.assertAlmostEqual(row["species_balanced_ceiling"], 2 / 3)

    def test_zero_counts(self):
        self.assertEqual(upper(0, 0), "")
        self.assertGreater(upper(298, 0), 0.01)
        self.assertLess(upper(299, 0), 0.01)
        self.assertEqual(upper(3, 3), 1.0)


if __name__ == "__main__":
    unittest.main()

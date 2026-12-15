import unittest

from decision import probabilities, select, transform


class DecisionTests(unittest.TestCase):
    def setUp(self):
        self.row = dict(
            nearest="x",
            candidate="Alpha beta",
            genus="Alpha",
            d1=0,
            d2=3,
            gap=3,
            genus_gap=3,
            tied=1,
            density=4,
            total=0.9999,
            observed=451,
        )
        n = len(transform(self.row, False))
        self.m = dict(
            tree=False,
            mean=[0] * n,
            scale=[1] * n,
            coef=[[0] * n] * 5,
            intercept=[0] * 5,
            temperature=1,
        )

    def test_prior(self):
        a = probabilities(self.row, self.m)
        b = probabilities(self.row, self.m, 0.9)
        self.assertAlmostEqual(a["p_candidate"], 0.2)
        self.assertAlmostEqual(a["p_missing"], 0.4)
        self.assertAlmostEqual(a["p_genus"], 0.6)
        self.assertAlmostEqual(b["p_missing"], 6 / 7)
        self.assertGreater(b["p_genus"], b["p_candidate"])
        with self.assertRaises(ValueError):
            probabilities(self.row, self.m, 1)

    def test_no_candidate(self):
        for genus in ["Alpha", ""]:
            p = probabilities(dict(self.row, nearest="", genus=genus), self.m)
            self.assertEqual(p["p_candidate"], 0)
            if not genus:
                self.assertEqual(p["p_genus"], 0)

    def test_rank(self):
        a = dict(p_candidate=0.96, p_genus=0.97)
        self.assertEqual(select(self.row, a)[0], "species")
        self.assertEqual(select(dict(self.row, observed=440), a)[0], "defer")
        self.assertEqual(select(dict(self.row, candidate="Alpha sp."), a)[0], "genus")
        self.assertEqual(select(self.row, a, 0.99)[0], "defer")

import unittest

from apply import fallback, prepare
from diagnostics import attainable, blind_rescue, published_flag
from panel import Union
from scores import frontier


class ValidationTests(unittest.TestCase):
    def test_fallback(self):
        def row(arm, q, g):
            return dict(arm=arm, query=q, gappa=g, gappa_name=g, information="")

        ext = [row("extended", 1, "a"), row("extended", 2, ""), row("extended", 3, "")]
        base = [row("release", 1, "b"), row("release", 2, "b"), row("release", 3, "")]
        self.assertEqual(
            [r["used_library"] for r in fallback(ext, base)],
            ["extended", "release", ""],
        )
        with self.assertRaises(ValueError):
            list(fallback(ext, base[::-1]))

    def test_union_transitive(self):
        u = Union()
        for a, b in [("a", "project"), ("b", "pmid"), ("c", "project"), ("c", "pmid")]:
            u.join(a, b)
        self.assertEqual(u.find("a"), u.find("b"))
        self.assertNotEqual(u.find("b"), u.find("isolated"))

    def test_group_knapsack(self):
        d = [dict(sha451=s, truth=t, known=t != "C") for s, t in zip("aaabb", "AABCC")]
        self.assertEqual(attainable(d)[0], [0, -1, 2, 2, -1, 4])
        self.assertEqual(attainable(d, True)[0], [0, -1, 0, 2, -1, 2])

    def test_ties(self):
        d = [
            dict(gappa_id="a", gappa_score=0.99, truth=t, known=t == "a")
            for t in ["a", "b"]
        ]
        points = list(frontier(d, "gappa"))
        self.assertEqual(len(points), 1)
        self.assertEqual(points[0]["precision"], 0.5)
        self.assertEqual(points[0]["missing_calls"], 1)

    def test_layout(self):
        a = "A" * 227 + "T" * 224
        self.assertEqual(
            prepare({"x": a}, "ends"),
            prepare({"x": "A" * 227 + "G" * 190 + "T" * 224}, "aligned"),
        )
        for key, s in [("q", a[:-1]), ("key|invalid", a), ("x", a[:-1] + "N")]:
            with self.assertRaises(ValueError):
                prepare({key: s}, "ends")

    def test_paper_intervals(self):
        self.assertTrue(published_flag("MF148300"))
        self.assertFalse(published_flag("MF148301"))
        self.assertTrue(published_flag("KY982343"))
        self.assertFalse(published_flag("KY982353"))

    def test_rescue(self):
        r = dict(nearest="a", d1=2, separation_score=3, gappa="")
        self.assertEqual(blind_rescue(r, {"gappa": "b"}), "")
        self.assertEqual(blind_rescue(r, {"gappa": "a"}), "a")
        self.assertEqual(blind_rescue(dict(r, gappa="c"), {"gappa": "a"}), "c")


if __name__ == "__main__":
    unittest.main()

"""Fictional small-tree checks. Run beside geometry.py with python -m unittest test_geometry."""

import math
import unittest

from geometry import rows

TREE = "(A:0.01{0},B:0.02{1},(C:0.01{2},D:0.01{3}):0.03{4});"
REVERSED = "((A:0.01{0},B:0.02{1}):0.03{4},C:0.01{2},D:0.01{3});"
LABELS = {
    k: dict(species=k, name=k, genus="Left" if k in "AB" else "Right") for k in "ABCD"
}


def document(tree=TREE, x=0.006):
    return dict(
        tree=tree,
        fields=["edge_num", "like_weight_ratio", "distal_length", "pendant_length"],
        placements=[dict(n=["q"], p=[[4, 0.25, x, 0.005], [0, 0.75, 0.002, 0.01]])],
    )


class GeometryTests(unittest.TestCase):
    def test_reroot(self):
        first = list(rows(document(), LABELS))
        second = list(rows(document(REVERSED, 0.024), LABELS))
        self.assertGreater(len(first), 1)
        self.assertEqual(len(first), len(second))
        for a, b in zip(first, second):
            self.assertEqual(a["taxon_id"], "A")
            self.assertEqual(a["genus"], "Left")
            # Path from the first attachment to the second is .024 + .008.
            self.assertAlmostEqual(a["edpl"], 2 * 0.25 * 0.75 * 0.032)
            self.assertAlmostEqual(a["normalized_edpl"], 0.012 / 0.08)
            self.assertAlmostEqual(a["local"], 0.25 * 0.016 + 0.75 * 0.002)
            for k, value in a.items():
                if isinstance(value, str):
                    self.assertEqual(value, b[k])
                else:
                    self.assertAlmostEqual(value, b[k])

    def test_tied_species_and_multiplicities(self):
        j = document()
        j["placements"] = [dict(nm=[["x", 1], ["y", 10]], p=[[4, 0.80, 0, 0]])]
        x, y = rows(j, LABELS, [0.01])
        self.assertEqual([x["query"], y["query"]], ["x", "y"])
        self.assertEqual(x["taxon_id"], "")
        self.assertAlmostEqual(x["margin"], 0)
        self.assertEqual(x["genus"], "Right")
        self.assertAlmostEqual(x["retained_mass"], 0.80)
        self.assertAlmostEqual(x["support"], 1 / (2 + math.exp(-3) + math.exp(-4)))
        self.assertAlmostEqual(y["genus_support"], 2 * x["support"])
        self.assertAlmostEqual(x["edpl"], 0)

    def test_same_edge_and_split_weight(self):
        j = document()
        j["placements"][0]["p"] = [[4, 0.5, 0.01, 0], [4, 0.5, 0.02, 0]]
        first = next(rows(j, LABELS))
        self.assertAlmostEqual(first["edpl"], 0.005)
        j["placements"][0]["p"] = [
            [4, 0.5, 0.02, 0],
            [4, 0.1, 0.01, 0],
            [4, 0.4, 0.01, 0],
        ]
        second = next(rows(j, LABELS))
        for field in ("edpl", "support", "margin", "genus_support"):
            self.assertAlmostEqual(first[field], second[field])

    def test_single_taxon_and_invalid_inputs(self):
        one = {k: {"species": "A", "genus": "Only"} for k in LABELS}
        row = next(rows(document(), one))
        self.assertEqual(row["taxon_id"], "A")
        self.assertAlmostEqual(row["support"], 1.0)
        for j in (document(x=-1), document(x=0.05)):
            with self.assertRaises(ValueError):
                list(rows(j, LABELS))
        with self.assertRaises(ValueError):
            list(rows(document(), LABELS, [0]))


if __name__ == "__main__":
    unittest.main()

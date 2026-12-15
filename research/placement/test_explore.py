"""In-memory fictional fixtures. Run next to explore.py with python3 -m unittest test_explore."""

import json
import unittest

import explore


class ExplorerTest(unittest.TestCase):
    def setUp(self):
        self.j = dict(
            tree="((Reference_1|1|Alpha-example:1e-3{0},'Two, tips':1{1})95:1{2},C:2{3});",
            fields=["like_weight_ratio", "edge_num", "likelihood"],
            placements=[
                dict(n=["a", "b"], p=[[0.25, 0, -4], [0.7, 2, -2]]),
                dict(nm=[["rep", 7]], p=[[1.0, 3, -3]]),
            ],
            metadata={"irrelevant": "private-path"},
        )

    def test_evidence(self):
        d = explore.build(
            self.j,
            [
                dict(query="a", total=".95"),
                dict(query="b", total=".7"),
                dict(query="c", placement_id="rep"),
                dict(query="d", placement_id="rep"),
                dict(query="not_placed"),
            ],
        )
        self.assertEqual([r["group"] for r in d["rows"]], [0, 0, 1, 1, None])
        self.assertFalse(d["rows"][0]["mismatch"])
        self.assertTrue(d["rows"][1]["mismatch"])
        self.assertEqual(d["tree"][0][3], 3)
        self.assertEqual(d["tree"][3][2], "Two, tips")
        self.assertEqual(d["groups"][0]["hits"], [[1, 0.7], [2, 0.25]])
        self.assertAlmostEqual(d["groups"][0]["total"], 0.95)
        self.assertEqual(d["groups"][1]["total"], 1)

    def test_safe_export(self):
        bad = "</script><img src=x onerror=prompt()>"
        html = explore.render(
            explore.build(
                self.j, [dict(query=bad, placement_id="a", raw="never-export")]
            )
        )
        self.assertNotIn(bad, html)
        self.assertNotIn("never-export", html)
        self.assertNotIn("private-path", html)
        payload = json.loads(
            html.split('type="application/json">')[1].split("</script>")[0]
        )
        self.assertEqual(payload["rows"][0]["query"], bad)

    def test_embedded_quotes(self):
        tree, _ = explore.parse_tree("(Alpha-sp.-'one':1{0},Beta:1{1});")
        self.assertEqual(tree[1][2], "Alpha-sp.-'one'")

    def test_validation(self):
        with self.assertRaises(ValueError):
            explore.build(self.j, [dict(query="a"), dict(query="a")])
        for hits in (
            [[0.9, 0, -1], [0.3, 1, -1]],
            [[0.2, 9, -1]],
            [[float("nan"), 1, -1]],
        ):
            self.j["placements"][0]["p"] = hits
            with self.assertRaises(ValueError):
                explore.build(self.j, [dict(query="a")])
        for bad in ["(a:1{0},b:1{0});", "((a,b);", "(a,b,);"]:
            with self.assertRaises(ValueError):
                explore.parse_tree(bad)


if __name__ == "__main__":
    unittest.main()

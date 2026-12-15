"""Fictional behavioral tests, not a validation of identification accuracy."""

import csv
import io
import json
import tempfile
import unittest
from contextlib import redirect_stderr
from decimal import Decimal
from itertools import product
from pathlib import Path

import fusion as f


class FusionTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        f.main(["--demo-dir", tmp.name])
        self.tax = self.root / "taxonomy.tsv"
        self.evidence = self.root / "evidence.tsv"
        self.out = self.root / "result.tsv"
        self.args = [
            "--taxonomy",
            str(self.tax),
            "--evidence",
            str(self.evidence),
            "--out",
            str(self.out),
        ]

    def run_case(self, *options):
        f.main([*self.args, *options])
        with self.out.open(newline="") as handle:
            return {r["sample_id"]: r for r in csv.DictReader(handle, delimiter="\t")}

    def reject(self, *options):
        with self.assertRaises(SystemExit), redirect_stderr(io.StringIO()):
            self.run_case(*options)

    def test_resolution_and_disagreement(self):
        rows = self.run_case()
        self.assertEqual(len(rows), 8)
        for name, taxon, rank, conflict in [
            ("agree", "A", "species", "0"),
            ("ambiguous", "G", "genus", "0"),
            ("broad", "G", "genus", "0"),
            ("conflict", "G", "genus", "1"),
            ("distant", "F", "family", "1"),
        ]:
            r = rows[name]
            self.assertEqual(
                (r["taxon_id"], r["taxon_rank"], r["discordant"]),
                (taxon, rank, conflict),
            )
        self.assertEqual(rows["agree"]["min_support"], "0.96")
        audit = json.loads(rows["agree"]["marker_audit"])
        self.assertEqual(
            audit["Y"], dict(majority_taxon="A", support="0.96", unknown="0.01")
        )
        self.assertEqual(rows["ambiguous"]["min_support"], "0.98")

    def test_abstentions_and_unknown_mass(self):
        rows = self.run_case()
        for sample, status in [
            ("missing", "missing_marker"),
            ("unresolved", "uninformative_marker"),
            ("unknown", "no_shared_support"),
        ]:
            self.assertEqual(rows[sample]["status"], status)
            self.assertEqual(rows[sample]["min_support"], "")
            self.assertEqual(rows[sample]["taxon_id"], "")
        self.assertTrue(json.loads(rows["missing"]["marker_audit"])["Y"]["missing"])
        # Including equality is deliberate, renormalizing away 0.10 would be wrong.
        self.assertEqual(
            self.run_case("--support-threshold", ".9")["unknown"]["taxon_id"], "A"
        )
        self.assertEqual(
            self.run_case("--support-threshold", "1")["agree"]["taxon_id"], ""
        )

    def test_allowed_ranks_and_panel(self):
        self.assertEqual(
            self.run_case("--ranks", "family,genus")["agree"]["taxon_id"], "G"
        )
        sp = self.run_case("--ranks", "species,root")
        self.assertEqual(sp["conflict"]["taxon_id"], "")
        self.assertEqual(sp["conflict"]["discordant"], "1")
        self.assertEqual(
            self.run_case("--markers", "X,Y,Z")["agree"]["status"], "missing_marker"
        )
        self.reject("--markers", "X")
        self.reject("--markers", "X,Y,X")
        self.reject("--ranks", "incorrect")
        for threshold in ("0.5", "0.3", "1.01", "NaN", "Infinity"):
            self.reject("--support-threshold", threshold)

    def test_duplicating_a_distribution_cannot_raise_its_score(self):
        def run(markers):
            records = [
                ("001", m, t, v)
                for m in markers
                for t, v in (("A", ".94"), (f.UNKNOWN, ".06"))
            ]
            f.write_table(self.evidence, f.EVIDENCE, records[::-1])
            return self.run_case()["001"]

        self.assertEqual(run(["COX1"])["status"], "single_marker")
        a = run(["COX1", "ITS2"])
        b = run(["COX1", "ITS2", "duplicate"])
        self.assertEqual(a["status"], "no_shared_support")
        self.assertEqual(a["taxon_id"], b["taxon_id"])
        self.assertEqual(
            self.run_case("--support-threshold", ".93")["001"]["min_support"], "0.94"
        )

    def test_bad_evidence_and_taxonomy(self):
        for pieces in [
            [("A", "1")],
            [("A", ".3"), (f.UNKNOWN, ".6")],
            [("A", ".7"), (f.UNKNOWN, ".4")],
            [("bad", "1"), (f.UNKNOWN, "0")],
            [("A", ".5"), ("A", ".5"), (f.UNKNOWN, "0")],
            [(f.UNKNOWN, "NaN")],
            [("A", "-0.1"), (f.UNKNOWN, "1.1")],
            [(f.UNKNOWN, "1"), (f.UNKNOWN, "0")],
        ]:
            f.write_table(
                self.evidence, f.EVIDENCE, [("s", "m", t, v) for t, v in pieces]
            )
            self.reject()
        for links in [
            [("a", ""), ("b", "")],
            [("a", ""), ("b", "c"), ("c", "b")],
            [("a", ""), ("b", "z")],
            [("a", ""), ("a", "a")],
            [(f.UNKNOWN, "")],
        ]:
            with self.assertRaises(ValueError):
                f.Taxonomy([(a, b, "species", a) for a, b in links])

    def test_against_exhaustive_search_of_tiny_tree(self):
        """Compare the majority-path shortcut with evaluating every node."""
        tree = f.Taxonomy(f.rows(self.tax, f.TAXONOMY))
        ranks = {"species", "genus", "family"}
        pieces = [
            {"A": ".52", "B": ".48"},
            {"B": ".73", "C": ".27"},
            {"G": ".7", "C": ".1"},
            {"C": "1"},
            {"B": ".5", "A": ".5"},
            {"H": ".6", "G": ".4"},
        ]
        for x, y, cut in product(pieces, pieces, map(Decimal, (".51", ".7", ".95"))):
            markers = {}
            for marker, masses in zip(("X", "Y"), (x, y)):
                d = {t: Decimal(v) for t, v in masses.items()}
                d[f.UNKNOWN] = 1 - sum(d.values())
                markers[marker] = d
            passed = []
            for node in tree.parent:
                if tree.rank[node] in ranks and all(
                    sum(
                        v
                        for t, v in d.items()
                        if t != f.UNKNOWN and node in tree.lineage(t)
                    )
                    >= cut
                    for d in markers.values()
                ):
                    passed.append(node)
            expected = max(passed, key=tree.depth.get, default="")
            actual = f.decide(tree, "test", markers, set(markers), ranks, cut)[2]
            self.assertEqual(expected, actual, (x, y, cut))


if __name__ == "__main__":
    unittest.main()

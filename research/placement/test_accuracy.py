"""Fictional predictions. Run with python -m unittest test_accuracy."""

import unittest

from accuracy import assess, paired


def sample():
    records = [
        ("A", True, "alpha", "A", "A"),
        ("A", True, "alpha", "A", ""),
        ("A", True, "alpha", "B", "A"),
        ("A", True, "", "", ""),
        ("B", True, "beta", "B", "B"),
        ("C", False, "gamma", "A", ""),
        ("C", False, "", "", ""),
    ]
    return [
        dict(query=f"q{i}", truth=t, known=k, study=s, base=b, trial=p)
        for i, (t, k, s, b, p) in enumerate(records)
    ]


class AuditTests(unittest.TestCase):
    def test_all_denominators(self):
        r = assess(sample(), "base")
        for key, expected in dict(
            n=7,
            calls=5,
            correct=3,
            wrong=2,
            known_n=5,
            known_calls=4,
            known_wrong=1,
            missing_calls=1,
            missing_n=2,
            species=3,
            studies=3,
            missing_studies=1,
            unknown_study_n=2,
            missing_unknown_study_n=1,
        ).items():
            self.assertEqual(r[key], expected)
        for key, expected in dict(
            precision=3 / 5,
            coverage=5 / 7,
            yield_all=3 / 7,
            known_precision=3 / 4,
            known_coverage=4 / 5,
            known_yield=3 / 5,
            missing_fpr=1 / 2,
            balanced_precision=2 / 3,
            balanced_coverage=3 / 4,
        ).items():
            self.assertAlmostEqual(r[key], expected)

    def test_exact_bound(self):
        for n in (298, 299):
            rows = [
                dict(query=str(i), truth="A", known=True, call="A") for i in range(n)
            ]
            a = assess(rows, "call")
            self.assertTrue(a["meets_99"])
            self.assertEqual(a["iid_lcb_meets_99"], n == 299)
            self.assertAlmostEqual(a["precision_lcb95"], 0.05 ** (1 / n))
            self.assertEqual(a["missing_fpr"], "")
            self.assertEqual(paired(rows, "call", "call")["delta_precision_lo"], "")

    def test_undefined_precision_and_no_correct_calls(self):
        r = assess([], "trial")
        self.assertEqual(r["coverage"], "")
        self.assertEqual(r["balanced_precision"], "")
        absent = sample()[-2:]
        a = assess(absent, "trial")
        self.assertEqual(a["coverage"], 0)
        self.assertEqual(a["known_yield"], "")
        for k in ("precision", "precision_lcb95", "meets_99", "balanced_precision"):
            self.assertEqual(a[k], "")
        self.assertEqual(assess(absent, "base")["precision_lcb95"], 0)
        self.assertEqual(paired(absent, "base", "trial")["delta_precision"], "")

    def test_paired_and_repeated_clusters(self):
        rows = sample()
        s = paired(rows, "base", "trial", draws=500)
        self.assertAlmostEqual(s["delta_precision"], 0.4)
        self.assertAlmostEqual(s["delta_coverage"], -2 / 7)
        self.assertEqual(s["coverage_boot_valid"], 500)
        self.assertTrue(0 < s["precision_boot_valid"] < 500)
        self.assertEqual(s["gained_correct"], 1)
        self.assertEqual(s["lost_correct"], 1)
        self.assertEqual(s["avoided_wrong"], 2)
        self.assertEqual(s["gained_wrong"], 0)
        self.assertEqual(s, paired(rows[::-1], "base", "trial", draws=500))
        duplicate = paired(rows + rows, "base", "trial", draws=500)
        for k in (
            "delta_precision_lo",
            "delta_precision_hi",
            "delta_coverage_lo",
            "delta_coverage_hi",
            "precision_boot_valid",
        ):
            self.assertEqual(s[k], duplicate[k])
        same = paired(rows, "base", "base", draws=50)
        self.assertEqual(same["delta_precision_hi"], 0)
        self.assertEqual(same["delta_coverage_lo"], 0)

    def test_reject_ambiguous_boolean(self):
        bad = dict(sample()[0], known="False")
        with self.assertRaises(ValueError):
            assess([bad], "base")


if __name__ == "__main__":
    unittest.main()

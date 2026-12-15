import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from engine import save
from synthesis import accepted, gappa_calls, score


class SynthesisTests(unittest.TestCase):
    def test_missing_and_tied(self):
        r = dict(nearest="1", candidate="Alpha beta", observed=441, total=1.0)
        self.assertFalse(accepted(r, dict(threshold=0.5)))
        self.assertEqual(score(dict(r, observed=451, nearest=""), {}), 0.0)
        self.assertEqual(score(dict(r, observed=451, total=0.6), {}), 0.0)

    def test_gappa_only_species_node(self):
        rows = [
            dict(name="q1", taxopath="Diptera;A;B", aLWR=1.0),
            dict(name="q1", taxopath="Diptera;A;B;11", aLWR=0.94),
            dict(name="q2", taxopath="Diptera;C;D;12", aLWR=0.95),
        ]
        with TemporaryDirectory() as d:
            path = Path(d) / "test.tsv"
            save(path, rows)
            calls = gappa_calls(path)
        self.assertEqual(calls["q1"]["gappa95"], "")
        self.assertEqual(calls["q2"]["gappa95"], "12")


if __name__ == "__main__":
    unittest.main()

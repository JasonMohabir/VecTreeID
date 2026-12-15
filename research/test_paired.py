"""Small fictional paired hard-label tests."""

import unittest
from io import BytesIO
from zipfile import ZipFile

import paired

A = "('1', 'Alpha one', 'species', 5)"
B = "('2', 'Alpha two', 'species', 5)"
G = "('3', 'Alpha', 'genus', 4)"
NONE = "{'Insufficient Reads', 'No Quality Passing ASVs'}"


class TestPaired(unittest.TestCase):
    def test_cells(self):
        for cell, kind in [
            (A, "species"),
            (G, "other_rank"),
            (NONE, "no_call"),
            ("", "blank"),
            ("{" + A + "," + B + "}", "multiple_labels"),
            ("unknown", "unparsed"),
            ("{" + A + ", 'Insufficient Reads'}", "label_and_status"),
            (repr({A}), "species"),
        ]:
            self.assertEqual(paired.classify(cell).kind, kind)

    def test_summary(self):
        s = paired.summarize(
            [
                ("x", A, A, A),
                ("y", G, A, B),
                ("z", A, A, NONE),
                ("t", NONE, NONE, NONE),
                ("q", A, G, A),
                ("q", A, "", A),
                ("", A, A, A),
            ]
        )
        c = s["counts"]
        self.assertEqual(
            (c["rows"], c["distinct_sample_ids"], c["repeated_id_rows"]), (6, 5, 1)
        )
        self.assertEqual(c["excluded_without_id"], 1)
        self.assertEqual(
            (c["strict_species"], c["both_species"], c["archive_species"]), (1, 2, 4)
        )
        self.assertEqual(s["rates"][-1][1:3], (1, 2))
        self.assertEqual(s["groups"]["unresolved"], 1)
        self.assertEqual(sum(s["cells"].values()), 18)
        self.assertEqual(sum(s["cross"].values()), 6)

    def test_no_comparable_pairs(self):
        self.assertEqual(paired.summarize([("x", G, G, G)])["rates"][-1][-1], "")

    def test_sheet(self):
        stream = BytesIO()
        with ZipFile(stream, "w") as z:
            z.writestr(
                "xl/workbook.xml",
                '<workbook xmlns="urn:sheet"><sheets><sheet name="S1_Table"/></sheets></workbook>',
            )
            strings = [
                "Concordance",
                "Tree",
                "BLAST",
                "COX1-ITS2",
                "COX1",
                "ITS2",
                A,
                B,
            ]
            z.writestr(
                "xl/sharedStrings.xml",
                '<sst xmlns="urn:sheet">'
                + "".join("<si><t>" + v + "</t></si>" for v in strings)
                + "</sst>",
            )
            z.writestr(
                "xl/worksheets/sheet1.xml",
                '<sheetData xmlns="urn:sheet">'
                + "".join(
                    "<row>"
                    + ('<c r="A3"><v>1</v></c>' if i == 3 else "")
                    + "".join(
                        f'<c r="{col}{i}" t="s"><v>{v}</v></c>'
                        for col, v in zip("BCDE", row)
                    )
                    + "</row>"
                    for i, row in enumerate([(0, 1, 2), (3, 4, 5), (6, 6, 7, 999)], 1)
                )
                + "</sheetData>",
            )
        self.assertEqual(paired.sheet_rows(stream), [["1", A, A, B]])


if __name__ == "__main__":
    unittest.main()

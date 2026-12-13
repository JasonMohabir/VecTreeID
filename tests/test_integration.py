"""Real command-line smoke tests. All IDs, sequences and lineages are fictional."""
import csv
from pathlib import Path
import pickle
import random
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / "taxon_assignment.master.py"


class PipelineTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        rng = random.Random(721)
        self.records = ["".join(rng.choices("ACGT", k=425)) for _ in range(5)]
        self.keys = [f"Reference_{i}|{i}|Item-{i}" for i in range(5)]
        self.tax = {str(i): [("99", "Group", "family", 0), (str(i), f"Item-{i}", "species", 1)]
                    for i in range(5)}
        (self.root / "tax.pkl").write_bytes(pickle.dumps(self.tax))

    def run_command(self, *args):
        result = subprocess.run(args, cwd=self.root, text=True, capture_output=True, timeout=120)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def example(self, marker, tuple_headers=False, direct=False):
        refs = self.keys
        if tuple_headers:
            refs = [f"Reference_{i}|('{i}', 'Item {i}', 'species', 1)" for i in range(5)]
        (self.root / "refs.fa").write_text("".join(
            f">{key}\n{seq}\n" for key, seq in zip(refs, self.records)))
        self.run_command("makeblastdb", "-in", "refs.fa", "-dbtype", "nucl", "-out", "db")
        seq = self.records[0]
        if direct:
            (self.root / "query.fa").write_text(f">test_1\n{seq}\n")
            inputs = ["--input_fasta", "query.fa"]
        else:
            (self.root / f"{marker}_seqtab.tsv").write_text(f"\t{seq}\n0001\t150\n")
            (self.root / "ASVBimeras.txt").write_text(f"sequence\tbimera\n{seq}\tFALSE\n")
            inputs = ["--dada2_directory", "."]
        cmd = [sys.executable, str(SCRIPT), "--name", "demo", "--amplicon", marker, *inputs,
               "--working_directory", "results", "--taxonomy_dictionary_path", "tax.pkl",
               "--reference_database", "db", "--run_blast"]
        if marker == "COX1":
            a, b, c, d, e = self.keys
            (self.root / "tree.nwk").write_text(f"(({a}:0.1,{b}:0.1):0.1,({c}:0.1,{d}:0.1):0.1,{e}:0.1);\n")
            cmd += ["--reference_tree", "tree.nwk", "--reference_msa", "refs.fa", "--run_msa", "--run_tree"]
        else:
            cmd.append("--blast_only")
        self.run_command(*cmd)
        path = self.root / "results" / f"demo_{marker}.batch_assignment.results.tsv"
        with path.open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["batch_name"], "test_1" if direct else "0001")
        self.assertIn("Item-0", rows[0]["BLASTAssignment_TopHit"])
        self.assertIn("Item-0", rows[0]["TaxonomyAssignment"])

    def test_its2_tuple_headers(self):
        self.example("ITS2", tuple_headers=True)

    def test_its2_clean_headers_fasta(self):
        self.example("ITS2", direct=True)

    def test_cox1_tree(self):
        self.example("COX1")

    def test_bundled_mode(self):
        # Emulate a full checkout under a path with spaces using fictional references.
        import shutil
        import zipfile
        checkout = self.root / "test checkout"
        refs = checkout / "reference_databases"
        refs.mkdir(parents=True)
        shutil.copyfile(SCRIPT, checkout / SCRIPT.name)
        shutil.copytree(SCRIPT.parent / "vectreeid", checkout / "vectreeid")
        with zipfile.ZipFile(refs / "taxonomy.zip", "w") as archive:
            archive.writestr("taxonomy/ncbi_taxon_lineage.diptera.dict.pkl", pickle.dumps(self.tax))
        (refs / "ITS2.reference.fasta").write_text(f">Ref|('0', 'Item 0', 'species', 1)\n{self.records[0]}\n")
        (refs / "COX1.reference.msa").write_text("".join(
            f">{key}\n{seq}\n" for key, seq in zip(self.keys, self.records)))
        a, b, c, d, e = self.keys
        (refs / "COX1.reference.resolved.nwk").write_text(
            f"(({a}:0.1,{b}:0.1):0.1,({c}:0.1,{d}:0.1):0.1,{e}:0.1);\n")
        (self.root / "ASVBimeras.txt").write_text(f"sequence\tbimera\n{self.records[0]}\tFALSE\n")
        for marker in ["ITS2", "COX1"]:
            with self.subTest(marker=marker):
                (self.root / f"{marker}_seqtab.tsv").write_text(f"sample\t{self.records[0]}\nID03\t140\n")
                self.run_command(sys.executable, str(checkout / SCRIPT.name), "--bundled", "--amplicon", marker,
                                 "--dada2_directory", ".", "--working_directory", "run results")
                path = self.root / "run results" / f"Country_Batch0_{marker}.batch_assignment.results.tsv"
                with path.open() as stream:
                    rows = list(csv.DictReader(stream, delimiter="\t"))
                self.assertEqual(rows[0]["batch_name"], "ID03")
                self.assertIn("Item-0", rows[0]["TaxonomyAssignment"])

"""Offline checks for both a checkout and an extracted source ZIP."""

from pathlib import Path
import re
import unittest
from urllib.parse import unquote, urlsplit


ROOT = Path(__file__).resolve().parents[1]


def heading_ids(text):
    """GitHub-style anchors for the ATX headings used in these guides."""
    anchors = set()
    for title in re.findall(r"^#{1,6}[ \t]+(.+)$", text, re.MULTILINE):
        base = re.sub(r"[^\w -]", "", title.strip().lower()).replace(" ", "-")
        anchor = base
        index = 0
        while anchor in anchors:
            index += 1
            anchor = f"{base}-{index}"
        anchors.add(anchor)
    return anchors


class RepositoryTests(unittest.TestCase):
    def test_distribution_files(self):
        for name in (
            "README.md", "docs/guide.md", "docs/report.png",
            "TaxonomyAssignmentPipeline.yml", "taxon_assignment.master.py",
            "vectreeid/__main__.py", "vectreeid/report.html",
            "examples/ITS2/README.md", "examples/ITS2/ITS2_seqtab.tsv",
            "examples/ITS2/ASVBimeras.txt", "reference_databases/taxonomy.zip",
            "reference_databases/ITS2.reference.fasta",
            "reference_databases/COX1.reference.msa",
            "reference_databases/COX1.reference.resolved.nwk",
        ):
            with self.subTest(file=name):
                path = ROOT / name
                self.assertTrue(path.is_file(), f"Missing {name}")
                self.assertGreater(path.stat().st_size, 0)

    def test_local_links_and_images(self):
        pages = {}
        for pattern in ("*.md", "docs/**/*.md", "examples/**/*.md"):
            for page in ROOT.glob(pattern):
                text = page.read_text(encoding="utf-8")
                pages[page] = re.sub(r"^```.*?^```", "", text, flags=re.M | re.S)

        for page, text in pages.items():
            for href in re.findall(r'\[[^\]\n]*\]\(([^)\s]+)(?: +"[^"]*")?\)', text):
                link = urlsplit(href)
                if link.scheme or link.netloc:
                    continue
                with self.subTest(page=page.relative_to(ROOT), link=href):
                    target = (page.parent / unquote(link.path)).resolve() if link.path else page
                    self.assertTrue(target.is_relative_to(ROOT) and target.exists(), href)
                    if link.fragment and target.suffix == ".md":
                        self.assertIn(unquote(link.fragment), heading_ids(pages[target]))

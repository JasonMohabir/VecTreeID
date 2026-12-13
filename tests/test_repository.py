"""Offline checks for both a checkout and an extracted source ZIP."""

from pathlib import Path
import re
import unittest
from urllib.parse import unquote, urlsplit

from vectreeid import __version__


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
            "README.md", "CITATION.cff", "docs/Home.md", "docs/Getting-started.md",
            "docs/Examples.md", "docs/Reading-results.md", "docs/guide.md", "docs/report.png",
            "TaxonomyAssignmentPipeline.yml", "taxon_assignment.master.py",
            "vectreeid/__main__.py", "vectreeid/report.html",
            "examples/ITS2/README.md", "examples/ITS2/ITS2_seqtab.tsv",
            "examples/ITS2/ASVBimeras.txt", "examples/ITS2/expected.samples.tsv",
            "reference_databases/taxonomy.zip",
            "reference_databases/ITS2.reference.fasta",
            "reference_databases/COX1.reference.msa",
            "reference_databases/COX1.reference.resolved.nwk",
        ):
            with self.subTest(file=name):
                path = ROOT / name
                self.assertTrue(path.is_file(), f"Missing {name}")
                self.assertGreater(path.stat().st_size, 0)

    def test_logo_variants(self):
        for name in ("README.md", "docs/Home.md"):
            page = ROOT / name
            html = page.read_text(encoding="utf-8")
            self.assertIn('alt="VecTreeID"', html)
            assets = re.findall(r'(?:src|srcset)="([^"]+)"', html)
            self.assertEqual(
                {Path(asset).name for asset in assets if "brand/" in asset},
                {"vectreeid.png", "vectreeid-dark.png"},
            )
            for asset in assets:
                if "brand/" in asset:
                    self.assertTrue((page.parent / asset).is_file(), asset)

    def test_citation_version(self):
        citation = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
        versions = re.findall(r"""^version:[ \t]*["']?([^"'\s]+)""", citation, re.M)
        self.assertEqual(versions, [__version__])

    def test_release_links(self):
        release = f"https://github.com/JasonMohabir/VecTreeID/releases"
        download = f"{release}/download/v{__version__}"
        tag = f"{release}/tag/v{__version__}"
        for name in ("README.md", "docs/Home.md", "docs/Getting-started.md"):
            text = (ROOT / name).read_text(encoding="utf-8")
            self.assertIn(f"{download}/VecTreeID-{__version__}.zip", text, name)
        guide = (ROOT / "docs/Getting-started.md").read_text(encoding="utf-8")
        self.assertIn(f"{download}/SHA256SUMS", guide)
        self.assertIn(f"VecTreeID extension {__version__}", guide)
        for name in ("CITATION.cff", "docs/Study-notes.md", "README.md"):
            self.assertIn(tag, (ROOT / name).read_text(encoding="utf-8"), name)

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

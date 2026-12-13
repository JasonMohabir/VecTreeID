"""Offline checks for the generated guide, both in Git and in a release ZIP."""

from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from tools import render_wiki as wiki
from vectreeid import __version__


class WikiTests(unittest.TestCase):
    def test_guide(self):
        sha = "ab" * 20
        pages = wiki.render(wiki.ROOT, sha)
        first = pages["Home.md"]
        raw = f"https://raw.githubusercontent.com/{wiki.REPO}/{sha}/docs"
        self.assertIn(f'srcset="{raw}/brand/vectreeid-dark.png"', first)
        self.assertIn(f'src="{raw}/brand/vectreeid.png"', first)
        self.assertIn(f"]({raw}/fragment.gif)", first)
        self.assertIn(f"/download/v{__version__}/VecTreeID-{__version__}.zip", first)
        self.assertIn(f"{wiki.WIKI}Technical-reference#troubleshooting", first)
        self.assertIn(f"/blob/{sha}/examples/ITS2/expected.samples.tsv", pages["Examples.md"])
        self.assertNotIn("guide.md", pages)
        for name in pages:
            if not name.startswith("_"):
                self.assertIn(f"]({wiki.WIKI}{Path(name).stem})", pages["_Sidebar.md"])

    def test_information_guide(self):
        sha = "ab" * 20
        pages = wiki.render(wiki.ROOT, sha)
        raw = f"https://raw.githubusercontent.com/{wiki.REPO}/{sha}/docs"
        primer = pages["Amplicon-information.md"]
        self.assertIn(f"{raw}/read-spans.png", primer)
        self.assertIn(f"{raw}/amplicon-bits.gif", primer)
        self.assertIn(f"/blob/{sha}/docs/amplicon-information.html", primer)
        self.assertIn(f"{raw}/limits.png", pages["Information-limits.md"])
        self.assertIn(f"{raw}/access.png", pages["Genomic-equity.md"])
        self.assertIn(f"{wiki.WIKI}Amplicon-information#try-the-comparison", pages["_Sidebar.md"])
        for name in ("Amplicon-information", "Information-limits", "Genomic-equity"):
            self.assertIn(f"]({wiki.WIKI}{name})", pages["Home.md"])

    def test_cli_from_outside_checkout(self):
        with TemporaryDirectory() as tmp:
            output = Path(tmp) / "generated"
            subprocess.run(
                [sys.executable, str(wiki.ROOT / "tools/render_wiki.py"), "--output", str(output)],
                cwd=tmp, check=True, capture_output=True, text=True,
            )
            home = (output / "Home.md").read_text(encoding="utf-8")
            self.assertIn(f"/v{__version__}/docs/fragment.gif", home)
            self.assertTrue((output / "_Footer.md").exists())

    def test_link_failures(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            docs = root / "docs"
            (docs / "wiki").mkdir(parents=True)
            for name in ("_Sidebar.md", "_Footer.md"):
                (docs / "wiki" / name).touch()
            page = docs / "Home.md"
            for broken in (
                "[page](No-page.md)",
                "[anchor](Home.md#lost)",
                "[removed title](#home)",
                "[unknown wiki page](" + wiki.WIKI + "Missing)",
                "![image](gone.png)",
                '<source srcset="brand/gone.png">',
                "[outside](../../outside)",
            ):
                with self.subTest(broken=broken):
                    page.write_text("# Home\n\n" + broken, encoding="utf-8")
                    with self.assertRaisesRegex(ValueError, "Home.md"):
                        wiki.render(root, "v1.2.3")
            example = "```md\n[example](missing.md)\n```\n"
            page.write_text("# Home\n\n" + example, encoding="utf-8")
            self.assertEqual(wiki.render(root, "v1.2.3")["Home.md"], example)

    def test_reject_moving_ref(self):
        with self.assertRaisesRegex(ValueError, "commit SHA"):
            wiki.render(wiki.ROOT, "main")

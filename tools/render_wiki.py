"""Render the GitHub wiki from docs/ without Git or network access.

    python3 tools/render_wiki.py --check
    python3 tools/render_wiki.py --output build/wiki --ref "$GITHUB_SHA"
"""

import argparse
from pathlib import Path
import re
from urllib.parse import quote, unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]
REPO = "JasonMohabir/VecTreeID"
GITHUB = f"https://github.com/{REPO}"
WIKI = f"{GITHUB}/wiki/"
# GitHub adds its own title from the filename. Retain the explanatory subheads.
SUBHEADS = {
    "Blood-meals": "The animals behind the names",
    "Cytb-and-16S": "What the two markers reveal about blood meals",
    "Mosquitoes": "When a perfect match leaves several species plausible",
    "Plant-DNA": "Plant families and the rbcL marker",
}
# The guide uses inline Markdown links and a single URL per HTML picture source.
LINK = re.compile(r'(\[[^\]\n]*\]\(|(?:src|srcset)=")([^\s")]+)')
FENCE = re.compile(r"(^```.*?^```[^\n]*)", re.M | re.S)


def page_name(path):
    return "Technical-reference" if path.stem == "guide" else path.stem


def read_page(path):
    text = path.read_text(encoding="utf-8")
    if path.name in ("_Sidebar.md", "_Footer.md"):
        return text
    title, _, text = text.partition("\n")
    if not title.startswith("# "):
        raise ValueError(f"{path.name} must start with a Markdown title")
    subhead = SUBHEADS.get(page_name(path))
    return (f"## {subhead}\n\n" if subhead else "") + text.lstrip()


def anchors(text):
    """GitHub heading IDs for this guide, including duplicate headings."""
    used = set()
    for heading in re.findall(r"^#{1,6}[ \t]+(.+)$", FENCE.sub("", text), re.M):
        base = re.sub(r"[^\w -]", "", heading.strip().lower()).replace(" ", "-")
        name = base
        suffix = 0
        while name in used:
            suffix += 1
            name = f"{base}-{suffix}"
        used.add(name)
    return used


def render(root, ref):
    """Validate local resources and wiki anchors before returning any files."""
    if not re.fullmatch(r"[a-f0-9]{40}|v\d+\.\d+\.\d+", ref):
        raise ValueError("Use a full commit SHA or a release tag such as v0.2.2")
    root = root.resolve()
    docs = root / "docs"
    paths = sorted(docs.glob("*.md"))
    paths.extend(docs / "wiki" / name for name in ("_Sidebar.md", "_Footer.md"))
    pages = {path: read_page(path) for path in paths}
    headings = {page_name(path): anchors(text) for path, text in pages.items()}
    if len(headings) != len(paths) or "Home" not in headings:
        raise ValueError("Wiki requires unique page names and a Home page")

    def convert(path, match):
        prefix, href = match.groups()
        link = urlsplit(href)
        if href.startswith(WIKI):
            dest = href[len(WIKI):].split("#", 1)[0]
        elif link.scheme == "https" and link.netloc:
            return match[0]
        elif link.scheme or link.netloc or link.query:
            raise ValueError(f"{path.name}: unsupported link {href}")
        else:
            target = (path.parent / unquote(link.path)).resolve() if link.path else path
            if not target.is_relative_to(root) or not target.is_file():
                raise ValueError(f"{path.name}: missing or unsafe file {href}")
            if target not in pages:
                asset = quote(target.relative_to(root).as_posix())
                base = f"{GITHUB}/blob/{ref}"
                if target.suffix.lower() in {".gif", ".jpg", ".jpeg", ".png", ".svg", ".webp"}:
                    base = f"https://raw.githubusercontent.com/{REPO}/{ref}"
                return prefix + f"{base}/{asset}" + ("#" + link.fragment if link.fragment else "")
            dest = page_name(target)
        if dest not in headings or (link.fragment and unquote(link.fragment) not in headings[dest]):
            raise ValueError(f"{path.name}: missing wiki page or heading {href}")
        url = WIKI + dest if link.path else ""
        return prefix + url + ("#" + link.fragment if link.fragment else "")

    output = {}
    for path, text in pages.items():
        parts = FENCE.split(text)
        for i in range(0, len(parts), 2):  # Leave fenced code samples unchanged.
            parts[i] = LINK.sub(lambda match: convert(path, match), parts[i])
        output[page_name(path) + ".md"] = "".join(parts)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true", help="validate without writing files")
    mode.add_argument("--output", type=Path, help="directory for generated wiki pages")
    parser.add_argument("--ref", help="full commit SHA or tag, defaulting to the cited release")
    args = parser.parse_args()
    ref = args.ref
    if not ref:
        citation = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
        version = re.search(r"""^version:\s*["']?([0-9.]+)""", citation, re.M)
        if not version:
            parser.error("Missing version in CITATION.cff")
        ref = "v" + version[1]
    try:
        pages = render(ROOT, ref)
        if args.output:
            destination = args.output.resolve()
            if destination == ROOT or destination.is_relative_to(ROOT / "docs"):
                parser.error("Choose an output directory outside the source documentation")
            destination.mkdir(parents=True, exist_ok=True)
            if any((destination / name).is_symlink() for name in pages):
                parser.error("Cannot write wiki output through a symbolic link")
            for name, body in pages.items():
                (destination / name).write_text(body, encoding="utf-8")
    except (ValueError, OSError) as error:
        parser.error(str(error))
    print(f"{'Rendered' if args.output else 'Checked'} {len(pages)} wiki files for {ref}")


if __name__ == "__main__":
    main()

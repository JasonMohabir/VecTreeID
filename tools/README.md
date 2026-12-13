# Maintaining the release and the field guide

Edit guide pages in `docs/`. The wiki uses those pages, `docs/wiki/_Sidebar.md` and `docs/wiki/_Footer.md`. The next successful main build replaces the managed wiki pages, so make changes in the repository. The renderer leaves other wiki pages alone.

## Preview the wiki

Run these commands from a checkout with Python 3.9 or later.

```sh
python3 tools/render_wiki.py --check
python3 tools/render_wiki.py --output dist/wiki --ref "$(git rev-parse HEAD)"
```

The check verifies local links, anchors and image paths without a network request. Previewing a new image on GitHub requires a pushed commit. The renderer converts relative links to wiki pages or files at that commit. It maps `guide.md` to `Technical-reference`.

## Releasing a version

1. Update the version in `vectreeid/__init__.py`, `CITATION.cff`, the README, and the guide. Check the release date, URLs and report previews. The study DOI belongs to the original article.
2. Commit the changes. Run `bash tools/package.sh` to build the ZIP and `SHA256SUMS` from HEAD. The build includes committed files only.
3. On GitHub, wait for both clean installations to pass for the intended commit. Download the **distribution** artifact from that run. In the extracted artifact folder, run `shasum -a 256 -c SHA256SUMS`. The ZIP comment printed by `unzip -z VecTreeID-*.zip` should match the full release commit.
4. Point the release tag at that commit. Attach the tested ZIP and checksum file from the same artifact. Verify a fresh download against the checksum and confirm that the README and wiki link to it. A changed download gets its own version.

The wiki job runs only on the extension's main branch after both test jobs pass. To retry a failed publication, rerun the job for the current main commit. A push never forces the wiki history.

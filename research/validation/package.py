"""Export the tested research libraries and reproducer without raw ENA or user data."""

import zipfile
from hashlib import sha256
from pathlib import Path

from acquire import read
from apply import FILES, checksums
from scores import ARMS


def package(src, target):
    if read("report/library.tsv") != checksums(Path(".")):
        raise ValueError("Stale library")
    files = {}

    def add(path, name=None):
        p = Path(path)
        key = name or p.as_posix()
        if not p.is_file() or key in files:
            raise ValueError(key)
        files[key] = p

    for f in ("selected.tsv", "reserve_hits.tsv", "queries.fa"):
        add(f)
    for f in ("reserve.tsv", "reserve_matches.tsv"):
        add(f, "screen/" + f)
    for f in Path("report").iterdir():
        if f.suffix in [".tsv", ".json"]:
            add(f)
    for arm in ARMS:
        for f in FILES + ["predictions.tsv", "per_query.tsv", "epa/epa_result.jplace"]:
            add(f"{arm}/{f}")
    for f in ["panel.tsv", "cases.tsv", "scores.tsv", "sources.tsv", "groups.tsv"]:
        add("confirmation/report/" + f, "confirmation/" + f)
    add("confirmation/queries.fa")
    for arm in ["release", "extended"]:
        for f in ["predictions.tsv", "per_query.tsv", "epa/epa_result.jplace"]:
            add(f"confirmation/{arm}/{f}")
    add(src / "validation" / "README.md", "README.md")
    add(src / "environment.yml", "environment.yml")
    for section in ("validation", "placement"):
        for f in (src / section).iterdir():
            if f.suffix in (".py", ".sh"):
                add(f, section + "/" + f.name)
    sums = []
    with zipfile.ZipFile(
        target, "x", compression=zipfile.ZIP_DEFLATED, compresslevel=6
    ) as z:
        for name, f in sorted(files.items()):
            raw = f.read_bytes()
            sums.append(sha256(raw).hexdigest() + "  " + name + "\n")
            z.writestr(name, raw)
        z.writestr("SHA256SUMS", "".join(sums))
    with zipfile.ZipFile(target) as z:
        assert z.testzip() is None
        for line in z.read("SHA256SUMS").decode().splitlines():
            h, name = line.split("  ", 1)
            assert sha256(z.read(name)).hexdigest() == h
    print(
        len(sums),
        "verified files",
        target.stat().st_size,
        sha256(target.read_bytes()).hexdigest(),
    )


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("target", type=Path)
    a = p.parse_args()
    package(Path(__file__).resolve().parents[1], a.target)

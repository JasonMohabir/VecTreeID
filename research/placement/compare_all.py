"""Apply all comparators within the corresponding training library."""

import sys
from concurrent.futures import ProcessPoolExecutor
from importlib import import_module
from pathlib import Path

from engine import fa, load, save


def calc(job):
    name, p = job
    source = import_module(name)
    ref = fa(p / "ref.fa")
    q = fa(p / "queries.fa")
    meta = load("labels.json")
    labels = {k: meta[k] if name == "novelty" else meta[k]["species"] for k in ref}
    preds = source.compare(ref, q, labels)
    if set(preds) != set(q):
        raise ValueError(f"Missing predictions in {p}")
    out = Path("comparisons") / name / p
    out.mkdir(exist_ok=True, parents=True)
    save(out / "calls.tsv", [dict(query=k, **v) for k, v in preds.items()])
    return name, str(p), len(q)


if __name__ == "__main__":
    paths = [
        Path("external"),
        *sorted(Path("development").glob("*[0-4]")),
        *sorted(Path("test").glob("*[0-4]")),
        *sorted(Path("unseen").glob("?")),
    ]
    if "--development-only" in sys.argv:
        paths = [p for p in paths if p.parent.name == "development"]
        sys.argv.remove("--development-only")
    methods = sys.argv[1:] or ["comparators", "novelty", "information"]
    with ProcessPoolExecutor(4) as pool:
        for done in pool.map(calc, [(m, p) for m in methods for p in paths]):
            print(done, flush=True)

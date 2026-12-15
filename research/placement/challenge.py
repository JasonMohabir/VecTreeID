"""Hold entire genera out of the library and change one placement input at a time."""

import json
from pathlib import Path

from design import fold, mask, write
from engine import fa, load


def genera():
    met = load("../met.json")
    seq = load("../seq.json")
    targets = [
        n
        for n in seq
        if met[n]["family"] == "Culicidae" and met[n]["named"] and met[n]["genus"]
    ]
    for i in range(5):
        q = [n for n in targets if fold("genus." + met[n]["genus"]) == i]
        if not q:
            continue
        held = {met[n]["genus"] for n in q}
        ref = {n: v for n, v in seq.items() if met[n]["genus"] not in held}
        assert not held.intersection(met[n]["genus"] for n in ref)
        d = Path("unseen") / str(i)
        d.mkdir(parents=True, exist_ok=True)
        write(d / "ref.fa", ref.items())
        write(d / "queries.fa", (("q" + n.split("|")[0], mask(seq[n])) for n in q))
        (d / "truth.json").write_text(
            json.dumps({"q" + n.split("|")[0]: met[n] for n in q})
        )
        print(i, len(q), len(held), len(ref))
    assert set(fa("control/ref.fa")) == set(fa("external/ref.fa"))


if __name__ == "__main__":
    genera()

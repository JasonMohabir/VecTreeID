"""Generate training and evaluation libraries from the pinned release export."""

import json
from collections import Counter
from hashlib import sha256
from pathlib import Path


def write(path, pairs):
    with path.open("w") as f:
        for k, s in pairs:
            f.write(f">{k}\n{s}\n")


def fold(x):
    return int(sha256(("v3.transfer." + x).encode()).hexdigest(), 16) % 5


def mask(s):
    return s[:227] + "N" * 190 + s[-224:]


def main():
    base = Path("..")
    seq = json.loads((base / "seq.json").read_text())
    met = json.loads((base / "met.json").read_text())
    assert len(seq) == 2849
    for task in ["development", "test"]:
        isdev = task == "development"
        pool = [k for k in seq if not isdev or met[k]["family"] != "Culicidae"]
        targets = [k for k in pool if isdev or met[k]["family"] == "Culicidae"]
        for mode in ["novel", "absent", "record"]:
            for i in range(5):
                folder = Path(task) / (mode + str(i))
                folder.mkdir(exist_ok=True, parents=True)

                def choose(n):
                    if mode == "absent":
                        return met[n]["species"]
                    return mask(seq[n]) if mode == "novel" else seq[n]

                test = [k for k in targets if fold(choose(k)) == i]
                withheld = set(choose(k) for k in test)
                ref = [k for k in pool if choose(k) not in withheld]
                count = Counter(met[k]["species"] for k in ref)
                if mode == "absent":
                    assert all(not count[met[k]["species"]] for k in test)
                assert not set(test) & set(ref)
                assert not isdev or all(
                    met[k]["family"] != "Culicidae" for k in test + ref
                )
                write(folder / "ref.fa", ((k, seq[k]) for k in ref))
                write(
                    folder / "queries.fa",
                    (("q" + k.split("|")[0], mask(seq[k])) for k in test),
                )
                write(
                    folder / "ends.fa",
                    (
                        ("q" + k.split("|")[0], seq[k][:227] + "N" * 10 + seq[k][-224:])
                        for k in test
                    ),
                )
                (folder / "truth.json").write_text(
                    json.dumps(
                        {
                            "q" + k.split("|")[0]: dict(
                                met[k], train=count[met[k]["species"]]
                            )
                            for k in test
                        }
                    )
                )
                print(folder, len(ref), len(test))


if __name__ == "__main__":
    main()

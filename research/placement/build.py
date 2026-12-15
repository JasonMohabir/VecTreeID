import sys
from concurrent.futures import ProcessPoolExecutor

from engine import P, features, load, save


def calc(d):
    p = P(d)
    obs = features(
        p / "ref.fa",
        p / "queries.fa",
        p / "stable" / "epa_result.jplace",
        load("../met.json"),
    )
    save(p / "features.tsv", obs)
    return (d, len(obs))


if __name__ == "__main__":
    dirs = [
        str(p)
        for x in sys.argv[1:]
        for p in (sorted(P(x).glob("*[0-4]")) if x != "external" else [P("external")])
    ]
    with ProcessPoolExecutor(5) as pool:
        for result in pool.map(calc, dirs):
            print(result, flush=True)

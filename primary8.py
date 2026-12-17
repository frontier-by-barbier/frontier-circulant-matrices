"""Synthesize and evaluate one decomposition per matrix target."""

import hashlib
import json
import sys
from collections import Counter
from math import gcd
from pathlib import Path

D = Path(__file__).resolve().parent
sys.path.insert(0, str(D))
sys.path.insert(1, str(D.parent / "Round7"))
import chain
import independent
import lift
import synthesis as syn
import witness273


def digest(rows):
    return hashlib.sha256(
        "".join(",".join(map(str, row)) + "\n" for row in sorted(rows)).encode()
    ).hexdigest()


def read_prime(path):
    raw = path.read_text().splitlines()
    assert raw[-1].startswith("END ")
    seeds = set()
    for line in raw[:-1]:
        assert line.startswith("R ")
        x = tuple(map(int, line.split()[1:]))
        assert len(x) == 121 and sum(x) == 9 and max(map(abs, x)) <= 4
        assert chain.valid(x, 9) and all(x[i] == x[3 * i % 121] for i in range(121))
        seeds.update(lift.images(tuple(x[g[0]] for g in lift.orbits(121, 3)), 121, 3))
    return seeds, int(raw[-1].split()[1])


def classify(n, rows):
    witnesses = set()
    collisions = 0
    for d in chain.representatives(rows):
        assert independent.correlation(d, 9) and sum(d) == 9 and max(map(abs, d)) <= 2
        if max(map(abs, d)) == 1:
            continue
        S, X, c = independent.direct(d, 9)
        assert S == chain.companions(d, 9)
        assert chain.classify(d, 9) == ("integer", len(S), len(X), c)
        for word in X:
            witness273.check(word, 81)
            witnesses.update(
                tuple(word[j * u % (3 * n)] for j in range(3 * n))
                for u in range(1, 3 * n)
                if gcd(u, 3 * n) == 1
            )
        collisions += c
    rep = chain.representatives(witnesses)
    if n == 121:
        histogram = Counter(witness273.canonical(x) for x in witnesses)
        assert len(rep) == len(histogram) == 2 and sorted(histogram.values()) == [
            22,
            22,
        ]
    return dict(
        order=n,
        rows=len(rows),
        sha256=digest(rows),
        lifts=len(witnesses),
        collision_pairs_on_representatives=collisions,
        unit_orbits=len(rep),
    ), rep


def run(folder):
    seeds, operations = read_prime(folder / "prime.log")
    results = {}
    plans = {}
    for n in [121, 80, 104, 160, 182, 208, 260, 280, 320, 242]:
        if n == 121:
            rows = {lift.expand(n, 3, a) for a in seeds if max(map(abs, a)) <= 2}
            plans[n] = dict(
                path=[11, 121],
                candidate_tests=operations,
                intermediate_sha256=digest({lift.expand(n, 3, a) for a in seeds}),
            )
        else:
            rows, plans[n] = syn.propose(
                syn.matrix(n),
                cap=8000000 if n == 242 else 600000,
                seed=(121, seeds) if n == 242 else None,
            )
        results[n], reps = classify(n, rows)
        print(n, plans[n]["path"], len(rows), results[n]["lifts"], flush=True)
        if n == 121:
            data = [
                {
                    key: [i for i, z in enumerate(a) if z == sign]
                    for key, sign in [("plus", 1), ("minus", -1)]
                }
                for a in reps
            ]
            (folder / "cw363.json").write_bytes(
                (json.dumps(data, indent=2) + "\n").encode()
            )
    for name, obj in [("fold_results.json", results), ("fold_plans.json", plans)]:
        (folder / name).write_bytes((json.dumps(obj, indent=2) + "\n").encode())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run(D)

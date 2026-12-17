"""Deterministic theorem search. Default mode enumerates from scratch. Python 3.10+."""

import argparse
import csv
import hashlib
import io
import json
import os
import shlex
import subprocess
import sys
import tempfile
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import certify
import chain
import discover
import independent
import witness273

ORDERS = [
    207,
    210,
    234,
    240,
    264,
    273,
    288,
    297,
    315,
    351,
    363,
    390,
    396,
    414,
    420,
    423,
    429,
    468,
    480,
    495,
    507,
    525,
    528,
    531,
    546,
    576,
    585,
    594,
    615,
    621,
    624,
    630,
    639,
    663,
    693,
    702,
    720,
    726,
    735,
    741,
    747,
    765,
    780,
    792,
    819,
    828,
    840,
    846,
    855,
    858,
    864,
    891,
    897,
    936,
    945,
    960,
    963,
    975,
    981,
    990,
]


def split(n):
    w = n
    e = 0
    while w % 3 == 0:
        w //= 3
        e += 1
    return w, e


def candidates(w, q):
    lengths = list(map(len, chain.cycles(w)))

    @lru_cache(None)
    def ways(i, s, k):
        if abs(s) > k:
            return 0
        if i == len(lengths):
            return int(s == k == 0)
        return sum(
            ways(i + 1, s - x * lengths[i], k - x * x * lengths[i])
            for x in range(-2, 3)
        )

    return ways(0, q, q * q)


def search(name, folder, targets, seconds):
    exe = folder / name
    compiler = shlex.split(os.environ.get("CXX", "g++"))
    subprocess.run(
        [*compiler, "-std=c++17", "-O3", str(HERE / (name + ".cpp")), "-o", str(exe)],
        check=True,
        timeout=120,
    )
    data = "".join(f"{w} {q} 3 2\n" for w, q in targets)
    output = folder / (name + ".log")
    with output.open("wb") as file:
        subprocess.run(
            [str(exe)], input=data.encode(), stdout=file, check=True, timeout=seconds
        )
    return chain.load(output)


def evidence(w, q, rows):
    words = set()
    collisions = 0
    for D in sorted(rows):
        assert chain.valid(D, q) and independent.correlation(D, q)
        assert all(D[i] == D[3 * i % w] for i in range(w))
        assert sum(D) == q and max(map(abs, D)) <= 2
        S, X, clashes = independent.direct(D, q)
        assert S == chain.companions(D, q)
        if max(map(abs, D)) == 1:
            assert not X
            continue
        _, size, singles, pairs = chain.classify(D, q)
        assert len(S) == size and len(X) == singles and clashes == pairs
        collisions += clashes
        words.update(X)
    reps = chain.representatives(words)
    if w == 91 and q == 9:
        histogram = Counter(witness273.canonical(x) for x in words)
        assert sorted(histogram.values()) == [12] * 4
        assert len(reps) == 4
    return words, reps, collisions


def csv_blob(rows):
    s = io.StringIO()
    out = csv.DictWriter(s, fieldnames=list(rows[0]), lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
    return s.getvalue().encode()


def json_blob(x):
    return (json.dumps(x, indent=2) + "\n").encode()


def simulate(args):
    F = discover.synthesize(args.base, args.mod)
    every = certify.audit(F)
    assert not any(
        discover.matches(f, w, r) for f in F for w, r in [(8, 1), (104, 2), (91, 2)]
    )
    orders = sorted(set(ORDERS + args.add))
    assert all(6 <= n <= 9000 and n % 3 == 0 and split(n)[0] > 1 for n in orders)
    bases = sorted({split(n)[0] for n in orders} | {8})
    costs = {w: candidates(w, 9) for w in bases}
    targets = [(w, 9) for w in bases if costs[w] <= args.cap] + [(8, 3)]
    print(
        "Induction",
        len(F),
        "rules,",
        every,
        "all exponents.",
        len(targets),
        "exact searches including control.",
        flush=True,
    )
    with tempfile.TemporaryDirectory() as d:
        if args.replay:
            # Cached output is a cross-check only. Use default mode to independently
            # establish exhaustiveness from the compiled enumeration programs.
            left = chain.load(args.replay / "pilot.log")
            right = chain.load(args.replay / "second.log")
        else:
            with ThreadPoolExecutor(2) as pool:
                left, right = pool.map(
                    lambda backend: search(backend, Path(d), targets, args.timeout),
                    ("tri_search", "tri_audit"),
                )
        assert len(left) == len(right) == len(targets)
        tests = []
        results = {}
        examples = []
        for (w, q), (x, t, a), (y, u, b) in zip(targets, left, right):
            assert x == w == y and a == b and u == candidates(w, q) and 0 <= t <= u
            words, reps, clashes = evidence(w, q, a)
            if q == 3:
                assert w == 8 and words
            tests.append(
                dict(
                    w=w,
                    q=q,
                    assignments=u,
                    unit_reps=t,
                    projections=len(a),
                    proper_normalized=len(words),
                    signed_collisions=clashes,
                )
            )
            if q != 9:
                continue
            if w == 91:
                examples = [
                    {
                        key: [i for i, z in enumerate(a) if z == sign]
                        for key, sign in [("plus", 1), ("minus", -1)]
                    }
                    for a in reps
                ]
            results[w] = (len(a), len(words), clashes)
        if 91 in results:
            witness273.verify(examples)
            assert not any(discover.matches(f, 91, 2) for f in F)
        applications = []
        for n in orders:
            w, e = split(n)
            rule = next((f for f in F if discover.matches(f, w, 2)), None)
            status = "pending"
            if w in results:
                count, proper, clashes = results[w]
                if not count:
                    status = "none"
                elif e == 1:
                    status = "proper" if proper else "no proper"
                elif not clashes:
                    status = "no proper"
            if rule:
                assert status in ("pending", "none")
                status = "none"
            if e >= 3 and status == "pending":
                status = "no proper"
            applications.append(
                dict(
                    n=n,
                    weight=81,
                    w=w,
                    e=e,
                    status=status,
                    projected_assignments=costs[w],
                    rule=(f"{rule['b']}/{rule['d']}" if rule else ""),
                )
            )
        stats = Counter(r["status"] for r in applications)
        print(stats, flush=True)
        return {
            "rules.json": json_blob(F),
            "applications.csv": csv_blob(applications),
            "tests.csv": csv_blob(tests),
            "cw273.json": json_blob(examples),
        }


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--base", type=int, default=40)
    p.add_argument("--mod", type=int, default=32)
    p.add_argument("--cap", type=int, default=1500000000)
    p.add_argument(
        "--add",
        type=int,
        nargs="*",
        default=[],
        help="extra orders divisible by 3 for weight 81",
    )
    p.add_argument("--timeout", type=int, default=900)
    p.add_argument(
        "--replay",
        type=Path,
        help="read cached transcripts, cannot establish exhaustiveness alone",
    )
    p.add_argument(
        "--out",
        type=Path,
        help="empty output folder. Otherwise compare with reference files",
    )
    args = p.parse_args()
    if (
        not 1 <= args.base <= 150
        or not 2 <= args.mod <= 80
        or args.timeout <= 0
        or args.cap < 0
    ):
        p.error("out of range")
    if args.out and args.out.exists() and any(args.out.iterdir()):
        p.error("output folder is not empty")
    files = simulate(args)
    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
    for k, data in files.items():
        if args.out:
            (args.out / k).write_bytes(data)
        elif (HERE / k).read_bytes().replace(b"\r\n", b"\n") != data:
            raise ValueError("Reference mismatch " + k)
        print(k, hashlib.sha256(data).hexdigest())


if __name__ == "__main__":
    main()

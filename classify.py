"""Classify proper rows of twice odd order. Python 3.10+ and C++17."""

import argparse
import csv
import hashlib
import json
import os
import shlex
import subprocess
import sys
import tempfile
from math import gcd, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import verify as v


def centered(row, s):
    """Normalize signs and translations. Entries are 0,1,-1."""
    n = len(row)
    w = n // 2
    if sum(row) < 0:
        row = tuple(-x for x in row)
    b = sum(x * (-1 if i % 2 else 1) for i, x in enumerate(row))
    assert sum(row) == s and abs(b) == s
    # Moving the origin j steps to the right subtracts j*s.
    j = sum(i * x for i, x in enumerate(row)) * pow(s, -1, w) % w
    if (j % 2) != (b < 0):
        j += w
    return bytes(x % 3 for x in row[j:] + row[:j])


def signs(word):
    return tuple((0, 1, -1)[i] for i in word)


def lifts(n, s, projections):
    w = n // 2
    by = {}
    for a in projections:
        by.setdefault(v.pack(a), []).append(a)
    for b in projections:
        for j, mask in v.shifted(v.pack(b), w):
            if mask not in by:
                continue
            u = b[j:] + b[:j]
            for a in by[mask]:
                if any(abs(x) + abs(y) > 2 for x, y in zip(a, u, strict=True)):
                    continue
                x = tuple(
                    (a[i % w] + (-1 if i % 2 else 1) * u[i % w]) // 2 for i in range(n)
                )
                assert max(map(abs, x)) == 1 and sum(x) == s
                if v.proper(x):
                    yield bytes(z % 3 for z in x)


def classes(record, catalogue=None):
    n, s, w, raw, _, _, _ = record
    assert n == 2 * w and w % 2 and gcd(w, s) == 1
    projections = v.decoded(record)
    solutions = set()
    for word in lifts(n, s, projections):
        assert word not in solutions
        solutions.add(word)
    assert solutions
    units = [range(0, n * i, i) for i in range(1, n) if gcd(i, n) == 1]
    affiliate = {}
    reps = []
    for word in sorted(solutions):
        if word in affiliate:
            continue
        row = signs(word)
        assert centered(row, s) == word and v.correlation(row, s * s)
        orbit = {bytes(word[j % n] for j in idx) for idx in units}
        assert orbit <= solutions and not any(x in affiliate for x in orbit)
        affiliate.update(dict.fromkeys(orbit, word))
        reps.append((word, len(orbit)))
    assert len(affiliate) == len(solutions)
    switch = {}
    for rep, _ in reps:
        q = tuple(x * (-1 if i % 2 else 1) for i, x in enumerate(signs(rep)))
        switch[rep] = affiliate[centered(q, s)]
    assert all(switch[z] == x for x, z in switch.items())
    pairs = sum(x <= z for x, z in switch.items())
    stats = dict(
        n=n,
        k=s * s,
        assignments=raw,
        projections=len(projections),
        normalized=len(solutions),
        positive_sum=n * len(solutions),
        affine=len(reps),
        with_alternation=pairs,
    )
    if catalogue is not None:
        src = catalogue[f"CW({n},{s})"]
        assert src["status"] in ["Yes", "All"]
        listed = set()
        for pos, neg in src["sets"]:
            x = [0] * n
            for i in pos + neg:
                assert 0 <= i < n and not x[i]
                x[i] = 1 if i in pos else -1
            assert v.proper(x) and v.correlation(x, s * s)
            listed.add(affiliate[centered(tuple(x), s)])
        stats.update(listed=len(src["sets"]), represented=len(listed))
    numbers = {word: i for i, (word, _) in enumerate(reps, 1)}
    records = [
        dict(
            n=n,
            k=s * s,
            id=numbers[word],
            multiplicity=m,
            partner=numbers[switch[word]],
            row="".join("0+-"[x] for x in word),
        )
        for word, m in reps
    ]
    return stats, records


def from_cpp(proc, r):
    n, k = r["n"], r["k"]
    w = n // 2
    s = isqrt(k)
    assert (
        n % 4 == 2 and k == s * s and 1 < s <= 19 and k <= n <= 1000 and gcd(w, s) == 1
    )
    t, h, _, orb = v.pattern(n, s, w)
    a = [-1] * w
    for i, group in enumerate(orb):
        for x in group:
            a[x] = i
    assert -1 not in a
    print(
        n,
        s,
        w,
        t,
        h,
        len(orb),
        r["assignments"],
        *map(len, orb),
        *a,
        file=proc.stdin,
        flush=True,
    )
    rec = json.loads(proc.stdout.readline())
    assert rec[:4] == [n, s, w, r["assignments"]]
    return rec


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", nargs=2, type=int, metavar=("N", "K"))
    parser.add_argument(
        "--local",
        type=Path,
        metavar="DIR",
        help="also check the pinned cwm.json from this directory",
    )
    parser.add_argument(
        "--show", action="store_true", help="print class representatives"
    )
    args = parser.parse_args()
    catalogue = None
    if args.local:
        data = (args.local / "cwm.json").read_bytes()
        assert (
            hashlib.sha256(data).hexdigest()
            == json.loads((ROOT / "sources.json").read_bytes())["cwm.json"]["sha256"]
        )
        catalogue = json.loads(data)
    with (ROOT / "classes.csv").open(encoding="utf-8", newline="") as f:
        rows = [{k: int(a) for k, a in r.items()} for r in csv.DictReader(f)]
    if args.case:
        rows = [r for r in rows if [r["n"], r["k"]] == args.case]
    assert rows and len({(r["n"], r["k"]) for r in rows}) == len(rows)
    with (ROOT / "representatives.csv").open(encoding="utf-8", newline="") as f:
        listed = [
            {k: (a if k == "row" else int(a)) for k, a in r.items()}
            for r in csv.DictReader(f)
        ]
    if args.case:
        listed = [r for r in listed if [r["n"], r["k"]] == args.case]
    verified = []
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / ("scan.exe" if os.name == "nt" else "scan")
        cmd = shlex.split(os.environ.get("CXX", "g++")) + [
            "-std=c++17",
            "-O3",
            "-DROTATIONS",
        ]
        subprocess.run(cmd + [str(ROOT / "scan.cpp"), "-o", str(exe)], check=True)
        with subprocess.Popen(
            [str(exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True
        ) as proc:
            try:
                for r in rows:
                    stats, reps = classes(from_cpp(proc, r), catalogue)
                    expected = r.copy()
                    if catalogue is None:
                        del expected["listed"], expected["represented"]
                    assert stats == expected, (expected, stats)
                    verified.extend(reps)
                    if args.show:
                        for obj in reps:
                            print(json.dumps(obj))
                    elif args.case:
                        print(stats)
            finally:
                proc.stdin.close()
            assert proc.wait() == 0
    assert verified == listed
    print(
        "Verified", len(rows), "classifications and", len(verified), "representatives."
    )
    if catalogue is None:
        print(
            "Catalogue comparison omitted. Add --local DIR to verify listed and represented."
        )


if __name__ == "__main__":
    main()

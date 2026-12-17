"""Replay the atlas from scratch. Python 3.10+ and an optional C++17 compiler."""

import argparse
import csv
import json
import os
import shlex
import subprocess
import tempfile
from collections import Counter
from functools import cache, lru_cache
from math import gcd, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Run without -O. This verifier uses assertions.")


@cache
def primes(n):
    ans = []
    for p in range(2, n + 1):
        if n % p:
            continue
        ans.append(p)
        while n % p == 0:
            n //= p
        if n == 1:
            break
    return tuple(ans)


@cache
def powers(p, w):
    if gcd(p, w) != 1:
        raise ValueError((p, w))
    a = {1}
    v = p % w
    while v != 1:
        a.add(v)
        v = v * p % w
    return frozenset(a)


def divisors(n):
    return [w for w in range(2, n + 1) if n % w == 0]


@cache
def units(w):
    return tuple(i for i in range(1, w) if gcd(i, w) == 1)


@lru_cache(maxsize=5000)
def orbit_data(w, s):
    if gcd(w, s) != 1:
        raise ValueError("multiplier requires coprimality")
    t = s
    for p in primes(s):
        if w - 1 in powers(p, w):
            while t % p == 0:
                t //= p
    h = (
        frozenset(units(w))
        if t == 1
        else frozenset.intersection(*(powers(p, w) for p in primes(t)))
    )
    seen = set()
    orbits = []
    for a in range(w):
        if a in seen:
            continue
        orb = tuple(sorted({a * i % w for i in h}))
        orbits.append(orb)
        seen.update(orb)
    orbits.sort(key=lambda o: (-len(o), o))
    return t, tuple(sorted(h)), tuple(orbits)


def pattern(n, s, w):
    t, h, orb = orbit_data(w, s)
    height = min(t, (n // w) // (s // t))
    return t, height, h, orb


def counter(lengths, t, height, limit):
    k = len(lengths)
    tail = [0] * (k + 1)
    common = [0] * (k + 1)
    for i in reversed(range(k)):
        tail[i] = tail[i + 1] + lengths[i]
        common[i] = gcd(common[i + 1], lengths[i])

    @cache
    def count(i, y, z):
        if z == 0:
            return int(y == 0)
        if (
            i == k
            or z < abs(y)
            or (y - z) % 2
            or y * y > tail[i] * z
            or z > tail[i] * height**2
        ):
            return 0
        if y % common[i] or (y - z) % (2 * common[i]):
            return 0
        a = lengths[i]
        b = min(height, isqrt(z // a))
        q = 0
        for v in range(-b, b + 1):
            q += count(i + 1, y - a * v, z - a * v * v)
            if q > limit:
                return limit + 1
        return q

    def rows(i=0, y=t, z=t * t):
        if z == 0:
            if y == 0:
                yield (0,) * (k - i)
            return
        a = lengths[i]
        b = min(height, isqrt(z // a))
        for v in range(-b, b + 1):
            if count(i + 1, y - a * v, z - a * v * v):
                for rest in rows(i + 1, y - a * v, z - a * v * v):
                    yield (v, *rest)

    return count, rows


def decoded(record):
    n, s, w, _count, a, _, vecs = record
    t, _height, _group, orb = pattern(n, s, w)
    if a != len(vecs):
        raise ValueError("incomplete recorded set")
    rows = []
    for vec in vecs:
        row = [0] * w
        for v, q in zip(vec, orb, strict=True):
            for i in q:
                row[i] = v * (s // t)
        assert sum(row) == s and max(map(abs, row)) <= n // w
        assert sum(v * v for v in row) == s * s
        # Independently test every single cyclic shift of every survivor.
        bits = (s * s).bit_length() + 2
        z = sum(v << (bits * i) for i, v in enumerate(row))
        y = sum(v << (bits * ((-i) % w)) for i, v in enumerate(row))
        assert (z * y - s * s) % ((1 << (bits * w)) - 1) == 0
        # All rows are fixed under the multiplier subgroup. A subgroup
        # with fixed positions can also fix a translated centered row.
        # Only the centered copies are needed before relative alignment.
        if sum(i * v for i, v in enumerate(row)) % w:
            continue
        rows.append(tuple(row))
    assert 0 < len(set(rows)) == len(rows)
    return rows


def proper(row):
    pos = [i for i, v in enumerate(row) if v]
    return gcd(len(row), *(i - pos[0] for i in pos)) == 1


def pack(row):
    return sum((v % 2) << i for i, v in enumerate(row))


def shifted(mask, w):
    for i in range(w):
        yield i, mask
        mask = (mask >> 1) | ((mask & 1) << (w - 1))


def tries(n, s, w, rows, lifts=None):
    # A and B have sum +s after independent changes of sign.
    # This corresponds to translating the two-layer input and/or changing its sign.
    h = n // w
    assert h % 2 == 0 and w % 2
    pairs = 0
    feasible = False
    example = None
    by = {}
    for i, a in enumerate(rows):
        by.setdefault(pack(a), []).append(a)
    for b in rows:
        for j, mask in shifted(pack(b), w):
            if mask not in by:
                continue
            u = b[j:] + b[:j]
            for a in by[mask]:
                pairs += 1
                if any(abs(x) + abs(y) > h for x, y in zip(a, u)):
                    continue
                if h == 2:
                    v = tuple(
                        (a[i % w] + (1 if i % 2 == 0 else -1) * u[i % w]) // 2
                        for i in range(n)
                    )
                    assert (
                        sum(v) == s
                        and sum(z * z for z in v) == s * s
                        and max(map(abs, v)) == 1
                    )
                    if proper(v):
                        return "proper", v, pairs
                    if lifts is not None:
                        lifts.append(v)
                    feasible = True
                    example = v
                else:
                    # Each half-fibre v=(A+B)/2, u=(A-B)/2 needs at least
                    # |v|,|u| nonzeros. At most one slot is lost to parity.
                    m = h // 2
                    low = sum(max(abs(x), abs(y)) for x, y in zip(a, u))
                    top = n - sum(
                        (m - (x + y) // 2) % 2 + (m - (x - y) // 2) % 2
                        for x, y in zip(a, u)
                    )
                    if low <= s * s <= top and (low - s * s) % 2 == 0:
                        return "unknown", None, pairs
    return ("improper-only" if feasible else "none"), example, pairs


def correlation(row, k):
    n = len(row)
    support = [(i, x) for i, x in enumerate(row) if x]
    return all(
        sum(x * row[(i + j) % n] for i, x in support) == (k if j == 0 else 0)
        for j in range(n)
    )


def small_search(n, s, w, t, height, orb, count):
    """Slow reference implementation. Directly test the full correlations."""
    paths, words = counter(tuple(map(len, orb)), t, height, count)
    assert paths(0, t, t * t) == count
    seen = 0
    ok = []
    for word in words():
        seen += 1
        row = [0] * w
        for v, q in zip(word, orb, strict=True):
            for i in q:
                row[i] = v
        if correlation(row, t * t):
            ok.append(word)
    assert seen == count
    paths.cache_clear()
    return [n, s, w, seen, len(ok), 0, ok]


def run_case(d, proc, lifts=None):
    n, k, w = d["n"], d["k"], d["w"]
    s = isqrt(k)
    assert 2 <= w <= n <= 1000 and k <= n and 2 <= s <= 19 and s * s == k
    assert n % w == 0 and gcd(w, s) == 1
    t, h, group, orb = pattern(n, s, w)
    a = [-1] * w
    for i, q in enumerate(orb):
        for v in q:
            assert a[v] == -1
            a[v] = i
    assert -1 not in a
    assert 0 <= d["tested"] < 2**62
    count = d["tested"]
    if proc:
        print(
            n,
            s,
            w,
            t,
            h,
            len(orb),
            count,
            *map(len, orb),
            *a,
            file=proc.stdin,
            flush=True,
        )
        record = json.loads(proc.stdout.readline())
    else:
        record = small_search(n, s, w, t, h, orb, count)
    assert record[:4] == [n, s, w, count]
    survivors = record[4]
    pairs = 0
    example = None
    if survivors == 0:
        outcome, proof = "none", "projection"
    else:
        rows = decoded(record)
        if w == n:
            outcome = "proper" if any(map(proper, rows)) else "improper-only"
            proof = "direct"
            example = rows[0]
            if lifts is not None:
                lifts.extend(rows)
        else:
            assert w % 2 == 1 and n % (2 * w) == 0
            outcome, example, pairs = tries(n, s, w, rows, lifts)
            proof = "parity"
    if outcome not in ("none", "improper-only"):
        raise ArithmeticError((n, k, outcome))
    if outcome == "improper-only":
        assert example and len(example) == n and sum(example) == s
        assert (
            max(map(abs, example)) == 1
            and correlation(example, k)
            and not proper(example)
        )
    expected = {
        "n": n,
        "k": k,
        "w": w,
        "conclusion": outcome,
        "argument": proof,
        "amplitude": h,
        "scale": s // t,
        "subgroup": len(group),
        "orbits": len(orb),
        "tested": count,
        "survived": survivors,
        "parity_matches": pairs,
    }
    assert d == expected, (d, expected)
    return example


def table():
    results = []
    with open(ROOT / "atlas.csv", encoding="utf-8", newline="") as f:
        for record in csv.DictReader(f):
            d = {
                key: (val if key in ("conclusion", "argument") else int(val))
                for key, val in record.items()
            }
            results.append(d)
    keys = [(d["n"], d["k"]) for d in results]
    assert keys and keys == sorted(set(keys))
    return results


def run(rows, proc, args):
    counts = Counter()
    for i, d in enumerate(rows, 1):
        row = run_case(d, proc)
        counts[d["conclusion"]] += 1
        if args.witness and row:
            print("Improper row", d["n"], d["k"], "".join("0+-"[x] for x in row))
        if i % 50 == 0 or i == len(rows):
            print("verified", i, "of", len(rows), flush=True)
    print("Totals", dict(counts), "raw assignments", sum(r["tested"] for r in rows))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--case",
        nargs=2,
        type=int,
        metavar=("N", "K"),
        help="select one order and weight",
    )
    parser.add_argument(
        "--max-raw", type=int, help="only rows with at most this many assignments"
    )
    parser.add_argument(
        "--witness",
        action="store_true",
        help="show a ternary row for each improper-only result",
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--python", action="store_true", help="use only Python, for small cases"
    )
    mode.add_argument(
        "--plain", action="store_true", help="disable the unit-group speedup in C++"
    )
    args = parser.parse_args()
    rows = table()
    if args.case:
        rows = [d for d in rows if [d["n"], d["k"]] == args.case]
    if args.max_raw is not None:
        rows = [d for d in rows if d["tested"] <= args.max_raw]
    if not rows:
        parser.error("no matching row")
    if args.python:
        return run(rows, None, args)
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / ("scan.exe" if os.name == "nt" else "scan")
        cmd = shlex.split(os.environ.get("CXX", "g++")) + ["-std=c++17", "-O3"]
        if not args.plain:
            cmd.append("-DROTATIONS")
        subprocess.run(cmd + [str(ROOT / "scan.cpp"), "-o", str(exe)], check=True)
        with subprocess.Popen(
            [str(exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True
        ) as proc:
            try:
                run(rows, proc, args)
            finally:
                proc.stdin.close()
            assert proc.wait() == 0


if __name__ == "__main__":
    main()

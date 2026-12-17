"""Verify the six affine classes of proper CW(146,64). No input files required."""

import argparse
import json
from hashlib import sha256
from itertools import combinations, permutations, product
from math import gcd

N = 146
W = 73
H = {pow(2, j, W) for j in range(9)}
LABELS = (1, 3, 5, 9, 11, 13, 17, 25)
CELLS = [{u * i % W for u in H} for i in LABELS]
UNITS = [u for u in range(1, N) if gcd(u, N) == 1]
REP = {
    "R": (-1, -1, 1, 0, 2, 0, 0, 0),
    "S": (-1, 1, -1, 0, 0, 0, 2, 0),
    "T": (1, -1, -1, 0, 0, 2, 0, 0),
}
# SHA-256 of the compact JSON pair of signed position lists at CW(146,8).
# The pinned catalogue and exact comparison convention are in note146.md.
KNOWN = "801f4b045c686d36a1466772bc69791d73a1faaeeee9e6df55e306c221eaa511"


def expand(z):
    x = [-1] + [0] * 72
    for v, cell in zip(z, CELLS):
        for j in cell:
            x[j] = v
    return tuple(x)


def dot(x, d):
    return sum(v * x[j - d] for j, v in enumerate(x))


def check(x):
    assert sum(x) == 8
    assert all(dot(x, d) == 64 * (d == 0) for d in range(len(x)))


def table(doubled):
    rows = {}
    for active in combinations(range(1, 8), 3 if doubled else 7):
        for values in product((-1, 1), repeat=len(active)):
            d = 1 - sum(values)
            if abs(d) != (2 if doubled else 0):
                continue
            z = [d] + [0] * 7
            for i, v in zip(active, values):
                z[i] = v
            x = expand(z)
            assert dot(x, 0) == 64 and sum(x) == 8
            rows[tuple(z)] = x
    counts = [len(rows)]
    for lag in (1, 3, 5):
        rows = {z: x for z, x in rows.items() if not dot(x, lag)}
        counts.append(len(rows))
    assert counts == ([140, 28, 8, 3] if doubled else [35, 10, 3, 1])
    restored = {
        tuple(x[j * u % W] for j in range(W)) for x in rows.values() for u in LABELS
    }
    for y in restored:
        check(y)
    return restored


def odd(x):
    return tuple(j for j, v in enumerate(x) if v % 2)


def combine(a, b):
    if odd(a) != odd(b) or any(abs(u) + abs(v) > 2 for u, v in zip(a, b)):
        return None
    x = tuple((a[i % W] + (-1 if i % 2 else 1) * b[i % W]) // 2 for i in range(N))
    assert max(map(abs, x)) == 1 and sum(x[::2]) - sum(x[1::2]) == 8
    check(x)
    return x


def center(x):
    # Positive ordinary sum, zero first moment modulo 73 and positive alternating sum.
    if sum(x) < 0:
        x = tuple(-v for v in x)
    left = sum(i * v for i, v in enumerate(x)) * pow(8, -1, W) % W
    y = x[left:] + x[:left]
    if sum(y[::2]) - sum(y[1::2]) < 0:
        y = y[W:] + y[:W]
    assert sum(y) == 8 and sum(y[::2]) - sum(y[1::2]) == 8
    assert sum(i * v for i, v in enumerate(y)) % W == 0
    return y


def action(x, u):
    return tuple(x[j * u % N] for j in range(N))


def positions(x):
    return tuple(tuple(i for i, v in enumerate(x) if v == sgn) for sgn in (1, -1))


def verify():
    assert len(H) == 9 and pow(2, 9, W) == 1
    assert len(set.union(*CELLS)) == 72
    assert {s * i * h % W for s in (-1, 1) for i in (1, 3, 5, 11) for h in H} == set(
        range(1, W)
    )
    single = table(False)
    double = table(True)
    assert (len(single), len(double)) == (8, 24)
    rows = single | double
    proper = set()
    improper = set()
    for a in rows:
        mask = odd(a)
        assert len(mask) in (28, 64) and sum(mask) % W == 0 and gcd(len(mask), W) == 1
        for b in rows:
            # Explicitly test every relative origin in addition to the centroid argument.
            for d in range(W):
                shifted = b[d:] + b[:d]
                if odd(shifted) != mask:
                    continue
                assert d == 0
                x = combine(a, shifted)
                if x is None:
                    continue
                assert center(x) == x
                used = [i for i, v in enumerate(x) if v]
                divisor = gcd(N, *(i - used[0] for i in used))
                assert divisor in (1, 2)
                (proper if divisor == 1 else improper).add(x)
    assert len(proper) == 48 and len(improper) == 8
    classes = {}
    all_images = set()
    for a, b in permutations(REP, 2):
        x = combine(expand(REP[a]), expand(REP[b]))
        assert x in proper
        check(x)
        images = {action(x, u) for u in UNITS}
        assert len(images) == 8 and images.isdisjoint(all_images)
        all_images.update(images)
        classes[a + b] = x
    assert all_images == proper
    assert (
        sha256(
            json.dumps(positions(classes["RS"]), separators=(",", ":")).encode()
        ).hexdigest()
        == KNOWN
    )
    for name, x in classes.items():
        assert (
            tuple((-1 if j % 2 else 1) * v for j, v in enumerate(x))
            == classes[name[::-1]]
        )
    translated = set()
    for x in proper:
        for j in range(N):
            y = x[j:] + x[:j]
            assert x == center(y) == center(tuple(-v for v in y))
            translated.add(bytes(v + 1 for v in y))
    assert len(translated) == 7008
    return {
        name: dict(zip(("positive", "negative"), positions(x)))
        for name, x in classes.items()
    }


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--json", action="store_true", help="Print all six signed support lists"
    )
    args = parser.parse_args()
    representatives = verify()
    if args.json:
        print(json.dumps(representatives, indent=2))
    else:
        print("175 candidates, 32 centered projections, 56 centered lifts")
        print("48 proper and 8 improper centered lifts")
        print(
            "7008 proper positive-sum rows, 6 affine classes, 3 with the sign character"
        )
        print("The catalogue entry agrees exactly with RS")
        print("Every representative and every correlation verified")


if __name__ == "__main__":
    main()

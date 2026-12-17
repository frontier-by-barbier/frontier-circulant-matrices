"""Exhaust the reduced length-n/2 problem without using the pair classification."""

import sys
from itertools import combinations
from math import gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from weight16_all import counts  # noqa: E402


def shapes(N):
    # Translate the unique minus to zero. Opposite shifts count identically.
    def dist(x):
        return min(x, N - x)

    for a, b, c in combinations(range(1, N), 3):
        if sorted([dist(a), dist(b), dist(c)]) == sorted(
            [dist(b - a), dist(c - a), dist(c - b)]
        ):
            yield ((0, -1), (a, 1), (b, 1), (c, 1))


def valid(row, n):
    if len(dict(row)) != 16 or gcd(n, *(i - row[0][0] for i, x in row)) != 1:
        return False
    corr = [0] * n
    for i, x in row:
        for j, y in row:
            corr[(i - j) % n] += x * y
    assert corr == [16] + [0] * (n - 1)
    return True


def key(row):
    return tuple(sorted(row))


def direct(n):
    assert n % 56 == 0
    M = (n & -n) // 2
    w = n // (2 * M)
    R = w // 7
    N = n // 2
    # Fix the top orientation and center. Use ordinary cyclic indices.
    top = []
    for j in (0, 1, 2, 4):
        x = 1 if j else -1
        a = 2 * M * (pow(2 * M, -1, w) * j * R % w)
        top.extend([(a, x), ((a + N) % n, -x)])
    pool = set()
    for base in shapes(N):
        for off in range(N):
            z = [((j + off) % N, v) for j, v in base]
            full = top + z + [(j + N, v) for j, v in z]
            if valid(full, n):
                pool.add(key(z))
    size = len(pool)
    units = [u for u in range(N) if gcd(u, N) == 1 and u % 7 in (1, 2, 4)]
    affine = extended = 0
    while pool:
        row = pool.pop()
        orbit = {key((i * u % N, x) for i, x in row) for u in units}
        assert row in orbit and orbit - {row} <= pool
        pool -= orbit
        alt = key((i, x * (-1) ** i) for i, x in row)
        if sum(x for i, x in alt) < 0:
            alt = key((i, -x) for i, x in alt)
        mate = {key((i * u % N, x) for i, x in alt) for u in units}
        if mate == orbit:
            affine += 1
        else:
            assert mate <= pool
            pool -= mate
            affine += 2
        extended += 1
    print(n, size, affine, extended, flush=True)
    assert (affine, extended) == counts(n)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print("n normalized affine extended")
    for n in map(
        int,
        sys.argv[1:]
        or [56, 112, 168, 224, 280, 336, 392, 448, 504, 560, 616, 672, 728, 784],
    ):
        direct(n)

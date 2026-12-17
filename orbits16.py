"""Second check by separate vertical and horizontal unit actions. Python >= 3.10."""

import sys
from collections import Counter
from functools import lru_cache
from math import gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from weight16_all import counts  # noqa: E402


@lru_cache(None)
def horizontal(R):
    w = 7 * R
    H = {1, 2, 4}
    forbidden = {0, R, 2 * R, 4 * R}
    U = [u for u in range(w) if gcd(u, w) == 1 and u % 7 in H]
    remaining = {(b, c) for b in range(w) for c in range(w) if gcd(b, c, R) == 1}
    flags = Counter()
    while remaining:
        b, c = remaining.pop()
        orbit = {(b * u % w, c * u % w) for u in U}
        assert orbit - {(b, c)} <= remaining
        remaining -= orbit
        flags[b in forbidden, c in forbidden, b == c] += 1
    # The second type has its own orientation. The first is fixed to H.
    centers = {min(c * u % w for u in U) for c in range(w) if gcd(R, c) == 1}
    return flags, len(centers) * 2


@lru_cache(None)
def vertical(k, extended):
    U = range(1, 2 * k, 2)
    pairs = {(a, b) for a in range(k) for b in range(2 * k) if a % 2 or b % 2}
    flags = Counter()
    while pairs:
        a, b = pairs.pop()
        shifts = [0, k] if extended and (a + b) % 2 else [0]
        orbit = {(a * u % k, (b * u + h) % (2 * k)) for u in U for h in shifts}
        assert orbit - {(a, b)} <= pairs
        pairs -= orbit
        flags[a == 0, b % k == 0, a == b % k] += 1
    return flags


def combined(k, R, extended):
    pairs, centers = horizontal(R)
    V = vertical(k, extended)
    return centers + sum(
        num * count
        for x, num in pairs.items()
        for y, count in V.items()
        if not any(a and b for a, b in zip(x, y))
    )


def verify():
    tested = []
    for r in [*range(1, 32, 2), 35, 45, 49, 63, 77, 105, 147]:
        for j in range(1, 10):
            k = 2**j
            n = 28 * k * r
            result = tuple(combined(k, r, f) for f in (False, True))
            assert result == counts(n), (n, result, counts(n))
            tested.append(n)
    print("Split orbit checks", len(tested), "largest order", max(tested))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify()

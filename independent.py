"""Audit compatible spectra with a different variable order, checking signed distances."""

from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import gcd


def correlation(word, q):
    if sum(word) ** 2 != q * q or sum(x * x for x in word) != q * q:
        return False
    n = len(word)
    hist = Counter()
    for (i, x), (j, y) in combinations(((i, x) for i, x in enumerate(word) if x), 2):
        hist[min(j - i, n + i - j)] += x * y
    return not any(hist.values())


@lru_cache(None)
def all_lifts(p, q):
    n = len(p)
    signed = set()
    # Enumerate all affine multiplier offsets directly instead of translating P.
    for b in range(n):
        if not all(p[i] == p[(3 * i + b) % n] for i in range(n)):
            continue
        unseen = set(range(n))
        groups = []
        while unseen:
            i = unseen.pop()
            g = [i]
            j = (3 * i + b) % n
            while j != i:
                g.append(j)
                unseen.remove(j)
                j = (3 * j + b) % n
            groups.append(g)
        groups.sort(key=lambda g: (p[g[0]] == 0, -len(g)))
        # Every coefficient is residue + three times an integer.
        choices = []
        for g in groups:
            size = len(g)
            choices.append(
                [
                    (x, x * x * size, x * size)
                    for x in range(-q, q + 1)
                    if x % 3 == p[g[0]] and x * x * size <= q * q
                ]
            )

        @lru_cache(None)
        def allowed(i, energy, total):
            if i == len(groups):
                return abs(total) == q and energy == 0
            return any(
                allowed(i + 1, energy - e, total + s)
                for x, e, s in choices[i]
                if energy >= e
            )

        word = [0] * n

        def visit(i, energy, total):
            if i == len(groups):
                if correlation(word, q):
                    signed.add(tuple(word))
                return
            for x, e, s in choices[i]:
                if e <= energy and allowed(i + 1, energy - e, total + s):
                    for j in groups[i]:
                        word[j] = x
                    visit(i + 1, energy - e, total + s)

        visit(0, q * q, 0)
        allowed.cache_clear()
    return frozenset(signed)


def direct(D, q):
    n = len(D)
    spectrum = all_lifts(tuple(x % 3 for x in D), q)
    assert D in spectrum
    proper = set()
    for a in spectrum:
        X = [0] * (3 * n)
        for j in range(n):
            x, r = divmod(a[j] + 2 * D[j], 3)
            assert not r
            for t in range(3):
                X[j + t * n] = x - (D[j] if (j + t * n) % 3 else 0)
        if any(abs(x) > 1 for x in X):
            continue
        assert correlation(X, q)
        start = next(i for i, x in enumerate(X) if x)
        if gcd(3 * n, *(i - start for i, x in enumerate(X) if x)) == 1:
            proper.add(tuple(X))
    conflicts = sum(
        all((x - y) % 9 == 0 for x, y in zip(a, b))
        for a, b in combinations(spectrum, 2)
    )
    return spectrum, proper, conflicts

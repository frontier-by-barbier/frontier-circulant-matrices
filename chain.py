"""Recover candidate vertical spectra above a normalized ternary-prime projection."""

from collections import Counter
from math import gcd, isqrt


def cycles(w, p=3):
    left = set(range(w))
    answer = []
    while left:
        j = min(left)
        g = []
        while j in left:
            left.remove(j)
            g.append(j)
            j = j * p % w
        answer.append(g)
    return sorted(answer, key=len, reverse=True)


def rotate(a, t):
    t %= len(a)
    return a[t:] + a[:t]


def valid(a, q):
    w = len(a)
    return (
        sum(a) ** 2 == q * q
        and sum(x * x for x in a) == q * q
        and all(
            sum(x * a[j - d] for j, x in enumerate(a)) == 0
            for d in range(1, w // 2 + 1)
        )
    )


def representatives(rows):
    if not rows:
        return []
    w = len(next(iter(rows)))
    pending = set(rows)
    out = []
    while pending:
        a = min(pending)
        orbit = {
            tuple(a[(j * u) % w] for j in range(w))
            for u in range(1, w)
            if gcd(u, w) == 1
        }
        assert orbit <= rows
        pending -= orbit
        out.append(a)
    return out


def companions(D, q):
    w = len(D)
    P = tuple(z % 3 for z in D)
    assert any(P)
    groups = cycles(w)
    powers = [1024**j for j in range(w)]
    modulus = 1024**w - 1
    terms = [(sum(powers[j] for j in g), sum(powers[-j] for j in g)) for g in groups]
    seen = {}
    out = set()
    for t in range(w):
        p = rotate(P, t)
        if any(p[i] != p[i * 3 % w] for i in range(w)):
            continue
        if p not in seen:
            solutions = set()
            residue = [p[g[0]] for g in groups]
            lower = [
                sum(len(g) for g, r in zip(groups[i:], residue[i:]) if r)
                for i in range(len(groups) + 1)
            ]
            row = [0] * w

            def rec(i, e, x, y):
                if i == len(groups):
                    if e == 0 and (x * y - q * q) % modulus == 0:
                        assert valid(row, q)
                        solutions.add(tuple(row))
                    return
                g = groups[i]
                maximum = isqrt((e - lower[i + 1]) // len(g))
                for z in range(-maximum + (residue[i] + maximum) % 3, maximum + 1, 3):
                    for j in g:
                        row[j] = z
                    rec(
                        i + 1,
                        e - z * z * len(g),
                        x + z * terms[i][0],
                        y + z * terms[i][1],
                    )

            rec(0, q * q, 0, 0)
            seen[p] = solutions
        out.update(rotate(a, -t) for a in seen[p])
    assert D in out
    return out


def classify(D, q):
    w = len(D)
    assert valid(D, q) and max(map(abs, D)) <= 2
    if max(map(abs, D)) <= 1:
        return "ternary", 0, 0, 0
    S = companions(D, q)
    e1 = 0
    for A in S:
        V = [(a - d) // 3 for a, d in zip(A, D)]
        U = [v + d for v, d in zip(V, D)]
        if not any(V) or max(map(abs, V + U)) > 1:
            continue
        word = [(U if i % 3 == 0 else V)[i % w] for i in range(3 * w)]
        support = [i for i, z in enumerate(word) if z]
        assert valid(word, q)
        if gcd(3 * w, *(i - support[0] for i in support)) == 1:
            e1 += 1
    residues = Counter(tuple(x % 9 for x in a) for a in S)
    collisions = sum(n * (n - 1) // 2 for n in residues.values())
    return "integer", len(S), e1, collisions


def load(path):
    data = []
    rows = set()
    for line in path.read_text().splitlines():
        tag, *values = line.split()
        if tag == "D":
            rows.add(tuple(map(int, values)))
        else:
            assert tag == "END"
            w, t = map(int, values)
            assert all(len(a) == w for a in rows)
            data.append((w, t, rows))
            rows = set()
    assert not rows
    return data

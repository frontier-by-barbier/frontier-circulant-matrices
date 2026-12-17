"""Orbit compression and exact inverse on each projection fibre."""

from collections import Counter
from functools import lru_cache
from math import gcd, isqrt


@lru_cache(None)
def orbits(n, p):
    left = set(range(n))
    out = []
    while left:
        j = min(left)
        g = []
        while j in left:
            left.remove(j)
            g.append(j)
            j = p * j % n
        out.append(tuple(g))
    return tuple(out)


@lru_cache(None)
def partition(n, m, p):
    assert n % m == 0 and gcd(n, p) == 1
    owner = {x: j for j, g in enumerate(orbits(m, p)) for x in g}
    groups = [[] for _ in orbits(m, p)]
    for i, g in enumerate(orbits(n, p)):
        j = owner[g[0] % m]
        groups[j].append((i, len(g) // len(orbits(m, p)[j])))
    return groups


@lru_cache(None)
def options(weights, total, limit, bounds):
    a, b = bounds
    if not weights:
        return ((0, ()),) if total == 0 else ()
    u, *tail = weights
    rem = sum(tail)
    t = isqrt(limit // u)
    result = []
    for z in range(
        max(a, -t, -((b * rem - total) // u)), min(b, t, (total - a * rem) // u) + 1
    ):
        for e, r in options(tuple(tail), total - u * z, limit - u * z * z, bounds):
            result.append((e + u * z * z, (z,) + r))
    return tuple(result)


def fibre(n, m, p, energy, bounds, parent, alternating=False):
    groups = []
    for j, chunk in enumerate(partition(n, m, p)):
        length = len(orbits(m, p)[j])
        items = options(tuple(z for i, z in chunk), parent[j], energy // length, bounds)
        if alternating:
            items = tuple(
                (e, r)
                for e, r in items
                if all(z % 2 == int(i != 0) for z, (i, _) in zip(r, chunk))
            )
        if not items:
            return None
        groups.append(
            (tuple(i for i, z in chunk), tuple((length * e, r) for e, r in items))
        )
    groups.sort(key=lambda t: len(t[1]), reverse=True)
    suffix = [None] * (len(groups) + 1)
    suffix[-1] = {0: 1}
    for i in reversed(range(len(groups))):
        out = Counter()
        for e, c in Counter(a for a, r in groups[i][1]).items():
            for k, v in suffix[i + 1].items():
                if k + e <= energy:
                    out[k + e] += v * c
        suffix[i] = out
    return groups, suffix


def expand(n, p, row):
    a = [0] * n
    for z, g in zip(row, orbits(n, p)):
        for j in g:
            a[j] = z
    return tuple(a)


@lru_cache(None)
def actions(n, p):
    G = orbits(n, p)
    owner = {v: i for i, g in enumerate(G) for v in g}
    return sorted(
        {
            tuple(owner[g[0] * u % n] for g in G)
            for u in range(1, n + 1)
            if gcd(u, n) == 1
        }
    )


def images(row, n, p):
    return {tuple(row[j] for j in a) for a in actions(n, p)}


def reps(rows, n, p):
    todo = set(rows)
    while todo:
        r = min(todo)
        yield r
        todo -= images(r, n, p)


def cost(n, m, p, energy, bounds, parents, alternating=False):
    count = 0
    for r in reps(parents, m, p):
        c = fibre(n, m, p, energy, bounds, r, alternating)
        if c:
            count += c[1][0].get(energy, 0)
    return count


def solve(n, m, p, energy, bounds, parents, off=0, cap=300000, alternating=False):
    result = set()
    seen = 0
    base = 1 << (max(energy, abs(off)).bit_length() + 2)
    mod = base**n - 1
    powr = [base**i for i in range(n)]
    G = orbits(n, p)
    fwd = [sum(powr[j] for j in g) for g in G]
    rev = [sum(powr[-j] for j in g) for g in G]
    want = energy + off * sum(powr[1:])
    for r in reps(parents, m, p):
        c = fibre(n, m, p, energy, bounds, r, alternating)
        if c is None:
            continue
        groups, suffix = c
        seen += suffix[0].get(energy, 0)
        if seen > cap:
            raise OverflowError((n, seen))
        if not suffix[0].get(energy):
            continue
        blocks = []
        for idx, opts in groups:
            mp = {}
            for e, word in opts:
                mp.setdefault(e, []).append(
                    (
                        sum(fwd[i] * x for i, x in zip(idx, word)),
                        sum(rev[i] * x for i, x in zip(idx, word)),
                        word,
                    )
                )
            blocks.append(mp)
        row = [0] * len(G)
        fixed_u = fixed_v = fixed_k = 0
        keep = []
        for (idx, opts), block in zip(groups, blocks):
            if len(opts) == 1:
                e = opts[0][0]
                a, b, word = block[e][0]
                fixed_u += a
                fixed_v += b
                fixed_k += e
                for j, z in zip(idx, word):
                    row[j] = z
            else:
                keep.append((idx, block))
        groups, blocks = zip(*keep) if keep else ((), ())
        suffix = [{0}] * (len(blocks) + 1)
        for i in reversed(range(len(blocks))):
            suffix[i] = {
                e + k
                for e in blocks[i]
                for k in suffix[i + 1]
                if e + k <= energy - fixed_k
            }

        def dfs(i, k, u, v):
            if i == len(blocks):
                if (u * v - want) % mod == 0:
                    result.update(images(row, n, p))
                return
            for e, choices in blocks[i].items():
                if k - e not in suffix[i + 1]:
                    continue
                for a, b, word in choices:
                    for j, z in zip(groups[i], word):
                        row[j] = z
                    dfs(i + 1, k - e, u + a, v + b)

        dfs(0, energy - fixed_k, fixed_u, fixed_v)
    return result, seen

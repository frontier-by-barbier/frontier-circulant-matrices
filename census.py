"""Direct inversion, support tests and unit orbits for the 28R theorem. Python >=3.10."""

import sys
from functools import lru_cache
from itertools import product
from math import gcd


def factors(x):
    for p in range(2, x + 1):
        if x % p == 0:
            yield p
            while x % p == 0:
                x //= p
        if x == 1:
            break


def formula(r):
    assert r > 0 and r % 2 == 1
    if r == 1:
        return (10, 8)
    ps = list(factors(r))
    psi = r
    for p in ps:
        psi = psi // p * (p + 1)
    if 7 in ps:
        ordinary = 28 * psi - 32
        fixed = 4 * (2 ** (len(ps) - 1))
    else:
        ordinary = 34 * psi - 40
        fixed = 6 * 2 ** len(ps)
    return ordinary, (ordinary + fixed) // 2


def projections(gaussian):
    alphabet = (
        [complex(x, y) for x in range(-2, 3) for y in range(-2, 3)]
        if gaussian
        else list(range(-4, 5))
    )
    ans = []
    for a, b in product(alphabet, repeat=2):
        c = 4 - 3 * (a + b)
        if c not in alphabet:
            continue
        row = (c, a, a, b, a, b, b)
        if all(
            sum(row[i] * row[(i + j) % 7].conjugate() for i in range(7))
            == (16 if j == 0 else 0)
            for j in range(7)
        ):
            assert all(z.imag == 0 for z in row)
            ans.append(tuple(int(z.real) for z in row))
    return ans


@lru_cache(None)
def pieces(x, y):
    # x,y are coset tags. Invert all three projections, including odd entries.
    real = projections(False)
    gauss = projections(True)
    assert (len(real), len(gauss)) == (5, 4)

    def variants(group, coset, centers):
        for v in group:
            for d in centers:
                yield {(coset, (i + d) % 7): z for i, z in enumerate(v) if z}

    B = list(variants(real, x, range(7)))
    C = list(variants(gauss, y, range(7)))
    ans = []
    for a, b, c, t in product(variants(real, 0, [0]), B, C, [0, 1]):
        row = []
        for q, j in a.keys() | b.keys() | c.keys():
            u, v, z = [p.get((q, j), 0) for p in (a, b, c)]
            re, im = (z, 0) if t == 0 else (0, z)
            nums = (u + v + 2 * re, u - v + 2 * im, u + v - 2 * re, u - v - 2 * im)
            if any(k not in (-4, 0, 4) for k in nums):
                break
            row.extend((h, q, j, k // 4) for h, k in enumerate(nums) if k)
        else:
            assert len(row) == 16 and sum(k for h, q, j, k in row) == 4
            if len({h % 2 for h, q, j, k in row}) == 2:
                ans.append(row)
    return ans


def canon(row):
    return tuple(sorted(row))


def alternate(row, w):
    # Positive ordinary and alternating sums, first moment of A zero, i-sum 4 or 4i.
    offset = sum(j * k * (-1) ** h for h, j, k in row) * pow(4, -1, w) % w
    phase = sum(k * 1j**h for h, j, k in row)
    assert phase in (4, 4j)
    return canon(
        ((h + 2 * (phase == 4j)) % 4, (j - offset) % w, k * (-1) ** h)
        for h, j, k in row
    )


def check(row, w):
    n = 4 * w
    pos = [((j + w * ((h - j) * pow(w, -1, 4) % 4)) % n, v) for h, j, v in row]
    assert len(dict(pos)) == 16
    assert gcd(n, *(i - pos[0][0] for i, v in pos)) == 1
    diff = {}
    for i, x in pos:
        for j, y in pos:
            d = (i - j) % n
            diff[d] = diff.get(d, 0) + x * y
    assert {d: v for d, v in diff.items() if v} == {0: 16}


def census(r):
    expected = formula(r)
    w = 7 * r
    units = [u for u in range(1, w) if gcd(u, w) == 1]
    pool = set()
    for x, y in product(range(r), repeat=2):
        if gcd(r, x, y) != 1:
            continue
        tags = list(dict.fromkeys([0, x, y]))
        for local in pieces(tags.index(x), tags.index(y)):
            row = canon((h, tags[q] + j * r, k) for h, q, j, k in local)
            assert row not in pool
            pool.add(row)
    amount = len(pool)
    owners = {}
    reps = []
    while pool:
        row = pool.pop()
        check(row, w)
        orbit = {canon((h, u * j % w, v) for h, j, v in row) for u in units}
        assert row in orbit and len(orbit - {row}) == len((orbit - {row}) & pool)
        owners.update(dict.fromkeys(orbit, len(reps)))
        pool -= orbit
        reps.append(row)
    assert len(owners) == amount
    swap = [owners[alternate(row, w)] for row in reps]
    assert all(swap[q] == j for j, q in enumerate(swap))
    got = len(reps), sum(j <= q for j, q in enumerate(swap))
    print(r, 4 * w, amount, *got, flush=True)
    assert got == expected, (got, expected)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print("R n normalized affine extended")
    for r in map(int, sys.argv[1:] or [1, 3, 5, 7, 9, 15, 19, 21, 29, 31, 35, 37, 49]):
        census(r)

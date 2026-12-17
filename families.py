"""Finite computations for the seven pairs of families. Python 3.10+."""

import argparse
from itertools import combinations
from math import gcd

if not __debug__:
    raise RuntimeError("Run without -O.")


def powers(p, q):
    assert gcd(p, q) == 1
    v = 1
    while True:
        yield v
        v = v * p % q
        if v == 1:
            return


def classes(q, p):
    group = list(powers(p, q))
    seen = set()
    for i in range(1, q):
        if i not in seen:
            orbit = {i * j % q for j in group}
            assert len(orbit) == len(group)
            seen.update(orbit)
            yield sum(1 << j for j in orbit)


def units(row, u):
    q = len(row)
    return bytes(row[(i * u) % q] for i in range(q))


def norm(row, a):
    q = len(row)
    x = [(0, 1, -1)[v] for v in row]
    assert sum(x) == a and sum(i * v for i, v in enumerate(x)) % q == 0
    return all(
        sum(v * x[(i + j) % q] for i, v in enumerate(x)) == (a * a if j == 0 else 0)
        for j in range(q)
    )


def bases(q, a, p):
    assert all(q % i for i in range(2, q)) and p in (2, 3, 5) and a in (2, 3, 4, 5, 8)
    z = a
    while z % p == 0:
        z //= p
    assert z == 1
    group = tuple(powers(p, q))
    h = len(group)
    full = list(classes(q, p))
    assert sum(full) == (1 << q) - 2
    # Correlation at a single shift per sign-pair of cosets is sufficient.
    checks = []
    seen = set()
    for j in range(1, q):
        if j in seen:
            continue
        checks.append(j)
        seen.update((i * j) % q for i in group)
        seen.update((-i * j) % q for i in group)
    P = (a * a + a) // 2
    N = P - a
    universe = (1 << q) - 1

    def ok(pos, neg):
        for j in checks:
            p = ((pos << j) & universe) | (pos >> (q - j))
            n = ((neg << j) & universe) | (neg >> (q - j))
            if (p & pos).bit_count() + (n & neg).bit_count() != (
                p & neg
            ).bit_count() + (n & pos).bit_count():
                return False
        return True

    result = set()
    for origin in (-1, 0, 1):
        plus, u = divmod(P - int(origin == 1), h)
        minus, v = divmod(N - int(origin == -1), h)
        if u or v or plus + minus > len(full):
            continue
        assert plus > 0
        # A nonzero positive orbit can always be moved to the orbit of 1.
        for chosen in combinations(full[1:], plus - 1):
            pos = int(origin == 1) + full[0] + sum(chosen)
            left = [x for x in full[1:] if not x & pos]
            for other in combinations(left, minus):
                neg = int(origin == -1) + sum(other)
                if not ok(pos, neg):
                    continue
                row = bytes(((pos >> j) & 1) + 2 * ((neg >> j) & 1) for j in range(q))
                if row in result:
                    continue
                assert norm(row, a)
                for u in range(1, q):
                    result.add(units(row, u))
    assert result and all(norm(row, a) for row in result)
    return sorted(result)


def counts(q, rows):
    b = len(rows)
    fixed = {u: sum(units(x, u) == x for x in rows) for u in range(1, q)}
    square = sum(f * f for f in fixed.values())
    doubled = sum(fixed[u * u % q] for u in fixed)
    assert square % (q - 1) == doubled % (q - 1) == 0
    A = b * b + square // (q - 1)
    F = b + doubled // (q - 1)
    assert (A + F) % 2 == 0
    return b, A, (A + F) // 2, b * b, b * (b + 1) // 2


def example(q, rows, r):
    assert r > 1 and r % 2 == 1
    w = q * r
    n = 2 * w
    # Disjoint supports at residues 0 and 1 modulo r.
    x = {}
    for i in range(n):
        pos = i % w
        if pos % r == 0:
            v = (0, 1, -1)[rows[0][pos // r]]
        elif pos % r == 1:
            v = (0, 1, -1)[rows[-1][(pos - 1) // r]] * (-1 if i % 2 else 1)
        else:
            continue
        if v:
            x[i] = v
    b = min(x)
    assert gcd(n, *(i - b for i in x)) == 1
    a = sum((0, 1, -1)[i] for i in rows[0])
    assert len(x) == 4 * a * a and sum(x.values()) == 2 * a
    corr = {}
    for i, y in x.items():
        for j, z in x.items():
            d = (i - j) % n
            corr[d] = corr.get(d, 0) + y * z
    assert {i: v for i, v in corr.items() if v} == {0: 4 * a * a}
    return sorted(i for i, v in x.items() if v > 0), sorted(
        i for i, v in x.items() if v < 0
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--examples", action="store_true", help="show one row at each order 2q squared"
    )
    args = parser.parse_args()
    print("q k b A_qr extended_qr A_qq extended_qq image_bound")
    cases = [
        (7, 2, 2, (2, 6, 5, 4, 3)),
        (13, 3, 3, (8, 80, 46, 64, 36)),
        (31, 4, 2, (12, 168, 92, 144, 78)),
        (31, 5, 5, (20, 440, 232, 400, 210)),
        (71, 5, 5, (56, 3360, 1712, 3136, 1596)),
        (73, 8, 2, (8, 72, 41, 64, 36)),
        (127, 8, 2, (162, 27702, 13941, 26244, 13203)),
    ]
    assert all(173 % i for i in range(2, 173))
    for q, a, p, expected in cases:
        rows = bases(q, a, p)
        assert q > 2 * a
        image = set(range(1, 173))
        for prime in {2, p}:
            order = len(list(powers(prime, q)))
            assert len(list(powers(prime, q * q))) == q * order
            assert len(list(powers(prime, 173))) == 172
            image.intersection_update(powers(pow(prime, order, 173), 173))
        assert len(image) == (43 if q == 13 else 172)
        assert len(image) > a * (2 * a + 1)
        assert counts(q, rows) == expected
        print(q, 4 * a * a, *expected, len(image), flush=True)
        pos, neg = example(q, rows, q)
        example(q, rows, 173)
        if args.examples:
            print(2 * q * q, "positive", pos, "negative", neg)


if __name__ == "__main__":
    main()

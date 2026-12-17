"""Finite checks for the paper on orders 341 and 682. Python 3.10+."""

from collections import Counter
from itertools import combinations, product
from math import gcd

N = 341


def require(test, what):
    if not test:
        raise ArithmeticError(what)


def subgroup(a, n):
    x = 1
    seen = set()
    while x not in seen:
        seen.add(x)
        x = x * a % n
    require(x == 1, "unit")
    return seen


def cosets(a, n):
    h = subgroup(a, n)
    used = set()
    for i in range(1, n):
        if i not in used and gcd(i, n) == 1:
            block = {i * b % n for b in h}
            used.update(block)
            yield block


def trace(k):
    return (10 if k % 11 == 0 else -1) * (30 if k % 31 == 0 else -1)


def gram(gen, size, modulus, factor):
    blocks = list(cosets(gen, N))
    groups = list(cosets(gen, modulus))
    require(len(blocks) * size == 300, "primitive characters")
    require(all(len(b) == size for b in blocks), "orbit length")
    labels = []
    for b in blocks:
        group = {v % modulus for v in b}
        labels.append(groups.index(group))
        require(
            Counter(v % modulus for v in b) == {j: size // 5 for j in group},
            "multiplicity",
        )
        other = N // modulus
        require({v % other for v in b} == set(range(1, other)), "full coordinate")
    require(set(Counter(labels).values()) == {5}, "groups of five")
    for i, b in enumerate(blocks):
        v = min(b)
        for j, c in enumerate(blocks):
            actual = sum(trace(v - x) for x in c)
            target = N * (i == j) - factor * (labels[i] == labels[j]) - 1
            require(actual == target, "trace matrix")
    return len(blocks) ** 2


def corr(x, s):
    return sum(a * x[(i + s) % len(x)] for i, a in enumerate(x))


def norm(x, k):
    return corr(x, 0) == k and all(corr(x, i) == 0 for i in range(1, len(x)))


def margins(a, n, gen):
    groups = list(cosets(gen, n))

    def visit(i, S, T):
        if i == len(groups):
            if S * S == T:
                yield [S]
            return
        for z in range(-a, a + 1):
            rem = T - len(groups[i]) * z * z
            if rem < 0:
                continue
            for tail in visit(i + 1, S - len(groups[i]) * z, rem):
                yield tail + [z]

    for vector in visit(0, a, a * a):
        v = [vector[0]] + [0] * (n - 1)
        for block, coef in zip(groups, vector[:0:-1], strict=True):
            for j in block:
                v[j] = coef
        require(sum(v) == a and corr(v, 0) == a * a, "margin")
        yield tuple(v)


def finite_bounds():
    require(2**5 % 11 == 10 and 3**15 % 31 == 30, "projection divisibility")
    require(2**8 % 11 == 3 and 3**24 % 31 == 2, "logarithms")
    H, J = subgroup(2, N), subgroup(3, N)
    require(len(H) == 10 and len(J) == 30 and H & J == {1}, "direct product")
    require(
        sum(v % 31 == 1 for v in H) == 2 and sum(v % 11 == 1 for v in J) == 6, "inertia"
    )
    require(gram(2, 10, 31, 62) + gram(3, 30, 11, 66) == 1000, "two Gram matrices")
    blocks = []
    seen = set()
    for i in range(N):
        if i in seen:
            continue
        row = {i * u % N for u in J}
        seen.update(row)
        blocks.append(row)
    require(sorted(map(len, blocks)) == [1, 5, 5] + [30] * 11, "orbits under three")
    possible = {0}
    for b in blocks:
        possible |= {i + len(b) for i in possible}
    require(possible.isdisjoint([9, 81]), "ternary support test")
    for u in product(range(-4, 5), repeat=5):
        d = sum((a - b) ** 2 for a, b in combinations(u, 2))
        require(d == 5 * sum(v * v for v in u) - sum(u) ** 2, "dispersion")
        if d:
            require(d >= 4, "minimum dispersion")
            require(sum(u) % 5 != 0 or d >= 10, "integral mean")
    require(341 * 4 > 600 and 341 * 8 > 2400, "nonconstant group count")
    require(31 * 22**2 > 6 * 2400 and 11 * 16**2 > 6 * 450, "coordinate bounds")
    require(list(margins(2, 31, 2)) == [(2,) + (0,) * 30], "projection at weight four")
    require(41 < N and all(t % 11 or t % 31 for t in range(1, 42)), "single exception")
    print(
        "Galois groups, 1000 trace entries, dispersion bounds and orbit sizes verified."
    )


def classify():
    a = list(margins(3, 11, 3))
    b = list(margins(4, 31, 2))
    require(len(a) == 3 and len(b) == 61, "all margins")
    require(all(c[0] in (-1, 4) and max(map(abs, c[1:])) <= 1 for c in b), "height")
    rows = [r for r in a if max(map(abs, r)) <= 2 and norm(r, 9)]
    cols = [c for c in b if max(map(abs, c)) <= 1 and norm(c, 16)]
    require(len(rows) == 2 and len(cols) == 12, "factors")
    e = subgroup(2, 31)
    sets = [{pow(3, k, 31) * v % 31 for v in e} for k in range(6)]
    table = []
    for i, j in combinations(range(1, 6), 2):
        c = tuple(
            -1 if k == 0 or k in e else int(k in sets[i] | sets[j]) for k in range(31)
        )
        table.append(tuple(corr(c, s) for s in (1, 3, 9)))
        require((c in cols) == ((i, j) in [(1, 4), (2, 3)]), "two classes")
    require(
        [v[0] for v in table] == [0, -1, 0, 2, 0, 2, 4, 3, 4, 4] and table[0][1] == 2,
        "case list",
    )
    normed = {
        tuple(r[i % 11] * c[i % 31] for i in range(N)) for r, c in product(rows, cols)
    }
    require(len(normed) == 24, "centered forms")
    for vector in normed:
        require(norm(vector, 144) and sum(vector) == 12, "weight")
        require(sum(i * v for i, v in enumerate(vector)) % N == 0, "centering")
    remaining = set(normed)
    lengths = []
    while remaining:
        x = min(remaining)
        unit_orbit = {
            tuple(x[i * u % N] for i in range(N)) for u in range(1, N) if gcd(u, N) == 1
        }
        require(unit_orbit <= remaining, "multipliers")
        remaining -= unit_orbit
        lengths.append(len(unit_orbit))
    require(lengths == [12, 12], "two orbits")
    odd_to_double = {}
    seen = set()
    for v in normed:
        for i in range(N):
            t = v[i:] + v[:i]
            require(t not in seen, "translations")
            seen.add(t)
            odd = sum(1 << j for j, x in enumerate(t) if x % 2)
            double = sum(1 << j for j, x in enumerate(t) if abs(x) == 2)
            require(odd.bit_count() == 80 and double.bit_count() == 16, "support sizes")
            require(
                odd_to_double.setdefault(odd, double) == double,
                "double positions determined",
            )
    require(len(seen) == 8184 and len(odd_to_double) == 4092, "classification")
    print("Two affine classes, 8184 positive-sum rows, 4092 parity patterns.")
    print(
        "Equal parity always forces the same 16 double positions. No compatible pair."
    )


if __name__ == "__main__":
    finite_bounds()
    classify()

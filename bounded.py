"""Two exhaustive checks of a necessary condition. Standard library, Python 3.10+."""

from collections import Counter
from functools import lru_cache
from math import gcd, isqrt

# Odd parts grouped by square root of the weight.
TESTS = {
    8: [
        7,
        23,
        35,
        45,
        47,
        49,
        55,
        69,
        71,
        73,
        77,
        79,
        85,
        89,
        91,
        95,
        103,
        115,
        117,
        119,
        133,
        135,
        161,
        165,
        175,
        203,
        219,
        225,
        245,
        127,
    ],
    16: [23, 31, 47, 49, 69, 89, 93, 105, 115, 117, 147, 151, 155],
}


def first(w, q):
    # A. Depth first, descending orbit size, integer correlations per shift.
    todo = set(range(w))
    cycles = []
    while todo:
        g = []
        j = min(todo)
        while j in todo:
            todo.remove(j)
            g.append(j)
            j = 2 * j % w
        cycles.append(g)
    cycles.sort(key=len, reverse=True)
    lengths = list(map(len, cycles))

    @lru_cache(None)
    def feasible(i, total, energy):
        if i == len(cycles):
            return total == energy == 0
        l = lengths[i]
        return any(
            feasible(i + 1, total - l * z, energy - l * z * z)
            for z in range(-2, 3)
            if l * z * z <= energy
        )

    index = {j: i for i, g in enumerate(cycles) for j in g}
    # Equal products have equal multiplicities for all assignments.

    def terms(t):
        counter = Counter(
            tuple(sorted((index[j], index[(j + t) % w]))) for j in range(w)
        )
        return [(i, j, c) for (i, j), c in counter.items()]

    checks = [terms(g[0]) for g in cycles if g[0]]
    x = [0] * len(cycles)
    masks = Counter()
    tried = 0

    def visit(i, total, energy):
        nonlocal tried
        if i == len(cycles):
            tried += 1
            for row in checks:
                if sum(x[j] * x[k] * c for j, k, c in row):
                    return
            masks[sum(1 << j for j in range(w) if x[index[j]] % 2)] += 1
            return
        l = lengths[i]
        for z in range(-2, 3):
            a = total - l * z
            b = energy - l * z * z
            if b >= 0 and feasible(i + 1, a, b):
                x[i] = z
                visit(i + 1, a, b)

    visit(0, q, q * q)
    return tried, masks


def second(w, q):
    # B. Meet in the middle on signed sum and squared length.
    # Encode the periodic product by a single modular multiplication.
    base = 1024
    modulus = base**w - 1
    labels = list(range(w))
    for _ in range(w.bit_length() + 1):
        for j in range(w):
            a, b = j, 2 * j % w
            labels[a] = labels[b] = min(labels[a], labels[b])
    while any(labels[j] != labels[2 * j % w] for j in range(w)):
        labels = [min(labels[j], labels[2 * j % w]) for j in range(w)]
    pieces = []
    for a in sorted(set(labels)):
        group = [j for j in range(w) if labels[j] == a]
        pieces.append(
            (
                sum(1 << j for j in group),
                len(group),
                sum(base**j for j in group),
                sum(base ** ((-j) % w) for j in group),
            )
        )
    pieces.sort(key=lambda t: -t[1])

    def half(items, s=0, e=0, f=0, b=0, mask=0):
        if not items:
            yield s, e, f, b, mask
            return
        (bits, size, p, m), *tail = items
        for z in (0, -1, 1, -2, 2):
            new = e + size * z * z
            if new <= q * q:
                yield from half(
                    tail,
                    s + z * size,
                    new,
                    f + z * p,
                    b + z * m,
                    mask | (bits if z % 2 else 0),
                )

    left = {}
    for s, e, f, b, mask in half(pieces[::2]):
        left.setdefault((s, e), []).append((f, b, mask))
    masks = Counter()
    tried = 0
    for s, e, f, b, mask in half(pieces[1::2]):
        for a, c, h in left.get((q - s, q * q - e), ()):
            tried += 1
            if ((a + f) * (c + b) - q * q) % modulus == 0:
                masks[h | mask] += 1
    return tried, masks


def refine(w, q, mask):
    # Centre A and B using the absence of a nonzero translation period.
    p = [(mask >> j) & 1 for j in range(w)]
    assert all(any(p[j] != p[j - t] for j in range(w)) for t in range(1, w))
    assert all(p[j] == p[(2 * j) % w] for j in range(w))
    owner = {}
    groups = []
    for j in range(w):
        if j in owner:
            continue
        row = []
        while j not in owner:
            row.append(j)
            owner[j] = len(groups)
            j = (2 * j) % w
        groups.append(row)

    # First enumerate signed orbit coefficients directly with norm and sum bounds.
    def enumerate_rows(i, s, e):
        if i == len(groups):
            if abs(s) == q and e == 0:
                yield ()
            return
        g = groups[i]
        m = isqrt(e // len(g))
        for z in range(-m, m + 1):
            if z % 2 == p[g[0]]:
                for row in enumerate_rows(i + 1, s + len(g) * z, e - len(g) * z * z):
                    yield (z,) + row

    direct = set()
    for x in enumerate_rows(0, 0, q * q):
        a = tuple(x[owner[j]] for j in range(w))
        if all(
            sum(a[j] * a[j - t] for j in range(w)) == 0 for t in range(1, w // 2 + 1)
        ):
            direct.add(a)

    # Second build orbits by repeated preimages, ignoring the sum and testing
    # a polynomial product modulo 1024**w-1. Compare complete signed words.
    unused = set(range(w))
    blocks = []
    while unused:
        a = max(unused)
        indices = []
        while a in unused:
            unused.remove(a)
            indices.append(a)
            a = (a + w * (a % 2)) // 2
        blocks.append(indices)
    blocks.sort(key=lambda g: (-len(g), -p[g[0]]))
    powers = [1024**j for j in range(w)]
    modulo = 1024**w - 1
    terms = [(sum(powers[j] for j in g), sum(powers[-j] for j in g)) for g in blocks]
    rest = [sum(len(g) * p[g[0]] for g in blocks[i:]) for i in range(len(blocks) + 1)]
    packed = set()
    word = [0] * w

    def search(i, e, a, b):
        if i == len(blocks):
            if e == 0 and (a * b - q * q) % modulo == 0:
                packed.add(tuple(word))
            return
        g = blocks[i]
        for y in range(p[g[0]], q + 1, 2):
            new = e - len(g) * y * y
            if new < rest[i + 1]:
                break
            for z in [y, -y] if y else [0]:
                for j in g:
                    word[j] = z
                search(i + 1, new, a + z * terms[i][0], b + z * terms[i][1])

    search(0, q * q, 0, 0)
    assert direct == packed
    assert len({tuple(z % 4 for z in a) for a in direct}) == len(direct), (w, q, mask)
    return len(direct)


def test(w, q):
    a = first(w, q)
    b = second(w, q)
    assert a == b, (w, q)
    tried, masks = a
    # Unit changes of the horizontal index preserve the collision test.
    reps = set()
    for mask in masks:
        idx = [j for j in range(w) if mask >> j & 1]
        reps.add(
            min(
                sum(1 << ((u * j) % w) for j in idx)
                for u in range(1, w)
                if gcd(u, w) == 1
            )
        )
    sizes = sorted(refine(w, q, m) for m in reps)
    return (
        w,
        q,
        tried,
        sum(masks.values()),
        len(masks),
        len(reps),
        "-".join(map(str, sizes)) or "none",
    )


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    for q, odds in TESTS.items():
        for w in odds:
            print(*test(w, q), flush=True)


if __name__ == "__main__":
    main()

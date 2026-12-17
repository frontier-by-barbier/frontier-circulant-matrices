"""One universal sparse enumeration, independent of the order parameter."""

from collections import Counter
from itertools import product
from math import gcd, lcm


def search():
    orders = {q for t in range(1, 11) for q in range(1, 2**t) if (2**t - 1) % q == 0}
    n = lcm(*orders)
    orbs = []
    for q in sorted(orders):
        todo = {a * (n // q) for a in range(q) if gcd(a, q) == 1}
        while todo:
            x = min(todo)
            orbit = []
            while x in todo:
                todo.remove(x)
                orbit.append(x)
                x = 2 * x % n
            assert x == orbit[0]
            orbs.append(orbit)
    print("Conductors", sorted(orders), "orbits", dict(Counter(map(len, orbs))))
    vals = [complex(a, b) for a, b in product(range(-4, 5), repeat=2) if a or b]
    choices = {
        k: [
            (z, k * int((z * z.conjugate()).real))
            for z in vals
            if k * (z * z.conjugate()).real <= 16
        ]
        for k in range(1, 11)
    }
    tested = 0
    found = []
    orbs.sort(key=lambda o: -len(o))

    def visit(i, weight, target, row):
        nonlocal tested
        if not weight:
            if target:
                return
            tested += 1
            corr = Counter()
            for a, x in row:
                for b, y in row:
                    corr[(a - b) % n] += x * y.conjugate()
            if any(v != 0 for a, v in corr.items() if a):
                return
            d = n // gcd(n, *(i for i, _ in row))
            found.append((d, sorted((i // (n // d), x) for i, x in row)))
            return
        for j in range(i, len(orbs)):
            o = orbs[j]
            k = len(o)
            if k > weight:
                continue
            for z, cost in choices[k]:
                v = target - z * k
                if cost + abs(v.real) + abs(v.imag) > weight:
                    continue
                visit(j + 1, weight - cost, v, row + [(a, z) for a in o])

    visit(0, 16, 4, [])
    print("Assignments", tested, "survivors", Counter(d for d, _ in found))
    assert tested == 10378 and all(not z.imag for d, v in found for i, z in v)
    return sorted((d, tuple((i, int(z.real)) for i, z in word)) for d, word in found)


if __name__ == "__main__":
    search()

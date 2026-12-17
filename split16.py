"""Independent component enumeration. Integer arithmetic, Python 3.10+."""

from collections import Counter
from math import gcd, lcm


def generate():
    mod = lcm(*(2**k - 1 for k in range(1, 11)))
    # All points fixed by some doubling power through 10.
    points = set()
    cycles = []
    for k in range(1, 11):
        m = 2**k - 1
        for p in range(0, mod, mod // m):
            if p in points:
                continue
            cycle = tuple(p * 2**j % mod for j in range(k))
            assert len(set(cycle)) == k
            points.update(cycle)
            cycles.append(cycle)
    print("cycles", len(cycles), "points", len(points), "modulus", mod)

    # Each component has budgets P=sum x(x+1)/2, N=sum x(x-1)/2.
    def scalar(i, P, N, items):
        if P == N == 0:
            yield items
            return
        for j in range(i, len(cycles)):
            orbit = cycles[j]
            t = len(orbit)
            if t > max(P, N):
                break
            for z in (1, -1, 2, -2, 3, -3, 4, -4):
                a = P - t * z * (z + 1) // 2
                b = N - t * z * (z - 1) // 2
                if min(a, b) >= 0:
                    yield from scalar(j + 1, a, b, items + [(x, z) for x in orbit])

    tested = 0
    survivors = []
    for neg in range(7):
        imag = list(scalar(0, 6 - neg, 6 - neg, []))
        for re in scalar(0, 4 + neg, neg, []):
            for im in imag:
                tested += 1
                even = Counter()
                odd = Counter()
                for comp in (re, im):
                    for i, (p, x) in enumerate(comp):
                        for q, y in comp[:i]:
                            d = abs(p - q)
                            even[min(d, mod - d)] += x * y
                if any(even.values()):
                    continue
                for p, x in im:
                    for q, y in re:
                        d = (p - q) % mod
                        odd[d] += x * y
                        odd[-d % mod] -= x * y
                if any(odd.values()):
                    continue
                assert not im
                scale = gcd(mod, *(p for p, x in re))
                survivors.append(
                    (mod // scale, tuple(sorted((p // scale, x) for p, x in re)))
                )
    print("tested", tested, "survivors", len(survivors))
    assert tested == 10378 and len(set(survivors)) == len(survivors) == 27
    return sorted(survivors)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    generate()

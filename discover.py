"""Induce exact obstruction families for all powers of 3, with no table input."""

import json
from functools import lru_cache
from math import gcd, isqrt


def order(p):
    if p < 2 or p % 3 == 0:
        raise ValueError("order of 3 requires a modulus coprime to 3")
    z = 3 % p
    k = 1
    while z != 1:
        z = z * 3 % p
        k += 1
    return k


def prime_powers(n):
    p = 2
    while p * p <= n:
        if n % p == 0:
            k = 1
            while n % p == 0:
                n //= p
                k *= p
            yield p, k
        p += 1
    if n > 1:
        yield n, n


def lengths(b):
    # totient contributions from elements of each additive order
    values = []
    for f in range(1, b + 1):
        if b % f:
            continue
        size = order(f) if f > 1 else 1
        phi = sum(gcd(j, f) == 1 for j in range(1, f + 1))
        values.extend([size] * (phi // size))
    return tuple(sorted(values))


def triangle(x):
    return x * (x + 1) // 2


@lru_cache(None)
def signatures(lens, d):
    if not lens:
        return frozenset({0})
    prev = signatures(lens[:-1], d)
    if len(prev) == d * d:
        return prev
    size = lens[-1]
    result = set(prev)
    for z in (-2, -1, 1, 2):
        a, b = size * triangle(z), size * triangle(-z)
        result.update(((v // d + a) % d) * d + (v % d + b) % d for v in prev)
    return frozenset(result)


@lru_cache(None)
def trajectory(d):
    r = 3 % (2 * d)
    seen = {}
    while r not in seen:
        seen[r] = len(seen)
        r = (3 * r) % (2 * d)
    return list(seen), seen[r]


def synthesize(max_base=40, max_mod=32):
    primes = [p for p in range(5, 1500) if all(p % j for j in range(2, isqrt(p) + 1))]
    orders = {p: order(p) for p in primes}
    families = []
    for b in range(1, max_base + 1):
        if b % 3 == 0:
            continue
        lens = lengths(b)
        for d in range(2, max_mod + 1):
            reach = signatures(lens, d)
            residues, start = trajectory(d)
            period = len(residues) - start
            forbidden = [
                i + 1
                for i, q in enumerate(residues)
                if triangle(q) % d * d + triangle(-q) % d not in reach
            ]
            if not any(t > start for t in forbidden):
                continue
            witness = next((p for p in primes if b % p and orders[p] % d == 0), None)
            if not witness:
                continue

            # Keep only minimal moduli for the same base when another rule
            # subsumes every exponent, including the nonperiodic prefix.
            def excludes(c, r):
                t = c["start"]
                if r > t:
                    r = t + 1 + (r - t - 1) % c["period"]
                return r in c["blocked"]

            def dominates(c):
                if c["b"] != b or d % c["d"]:
                    return False
                return all(excludes(c, i) for i in forbidden)

            if any(dominates(c) for c in families):
                continue
            families.append(
                dict(
                    b=b,
                    d=d,
                    start=start,
                    period=period,
                    blocked=forbidden,
                    prime=witness,
                    reachable=len(reach),
                )
            )
    return families


def matches(rule, w, r):
    b, d = rule["b"], rule["d"]
    if w % b or gcd(b, w // b) != 1:
        return False
    s = rule["start"]
    if r > s:
        r = s + 1 + (r - 1 - s) % rule["period"]
    return r in rule["blocked"] and all(
        order(p) % d == 0 for p, _ in prime_powers(w // b)
    )


if __name__ == "__main__":
    families = synthesize()
    print(json.dumps(families, indent=2))

"""Standalone direct proof of four inequivalent proper CW(273,81) examples."""

import json
from math import gcd
from pathlib import Path


def canonical(a):
    n = len(a)
    best = None
    for u in range(n):
        if gcd(n, u) != 1:
            continue
        row = bytes(1 + a[j * u % n] for j in range(n))
        for b in (row, bytes(2 - x for x in row)):
            twice = b + b
            low = min(twice[j : j + n] for j in range(n))
            if best is None or low < best:
                best = low
    return best


def check(a, k):
    n = len(a)
    if set(a) - {-1, 0, 1} or a.count(1) + a.count(-1) != k:
        raise ValueError("weight")
    support = [i for i, x in enumerate(a) if x]
    if gcd(n, *(i - support[0] for i in support)) != 1:
        raise ValueError("imprimitive")
    for d in range(n):
        if sum(x * a[j - d] for j, x in enumerate(a)) != (k if d == 0 else 0):
            raise ValueError(f"shift {d}")


def verify(rows):
    classes = set()
    for r in rows:
        a = [0] * 273
        for sign, key in [(1, "plus"), (-1, "minus")]:
            for j in r[key]:
                if type(j) is not int or not 0 <= j < 273 or a[j]:
                    raise ValueError("index")
                a[j] = sign
        check(a, 81)
        classes.add(canonical(a))
    if len(classes) != len(rows) or len(rows) != 4:
        raise ValueError("classes")
    print("4 distinct affine/sign classes, 1092 correlations checked")


if __name__ == "__main__":
    verify(json.loads(Path(__file__).with_name("cw273.json").read_bytes()))

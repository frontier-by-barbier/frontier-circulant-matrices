"""Proper CW(n,16) class counts for every positive order. Python >= 3.10."""

import sys
from math import isqrt


def arithmetic(r):
    psi = r
    t = 0
    p = 3
    while p <= isqrt(r):
        if r % p == 0:
            t += 1
            psi = psi // p * (p + 1)
            while r % p == 0:
                r //= p
        p += 2
    if r > 1:
        t += 1
        psi = psi // r * (r + 1)
    return psi, t


def counts(n):
    if type(n) is not int or n < 1:
        raise ValueError("positive integer required")
    if n in (21, 63):
        return (1, 1)
    if n == 31:
        return (2, 2)
    if n == 62:
        return (2, 1)
    if n < 28 or n % 14:
        return (0, 0)
    r = n // 14
    m = r & -r
    r //= m
    if m == 1:
        return (6, 5) if r % 7 else (4, 3)
    if n == 28:
        return (10, 8)
    psi, t = arithmetic(r)
    if m == 2:
        if r % 7:
            a, f = 34 * psi - 40, 6 * (1 << t)
        else:
            a, f = 28 * psi - 32, 4 * (1 << (t - 1))
        return a, (a + f) // 2
    k = m // 2
    if r % 7:
        return 34 * k * psi - 27, 51 * (k // 2) * psi - 17
    return 28 * k * psi - 22, 21 * k * psi - 14


if __name__ == "__main__":
    print("order affine extended")
    for n in map(
        int, sys.argv[1:] or [21, 28, 31, 42, 56, 62, 63, 112, 168, 224, 392, 784, 1568]
    ):
        print(n, *counts(n))

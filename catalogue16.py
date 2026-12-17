"""One checked proper witness per positive order. Write CSV to stdout."""

import csv
import sys
from math import gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from weight16_all import counts  # noqa: E402

# The odd rows come from split16.py, the first row for 62 from representatives.csv.
exceptions = {
    21: ([0, 5, 9, 10, 13, 15, 17, 18, 19, 20], [1, 2, 4, 8, 11, 16]),
    31: ([3, 6, 7, 12, 14, 17, 19, 24, 25, 28], [0, 1, 2, 4, 8, 16]),
    62: ([5, 9, 22, 26, 41, 42, 44, 49, 51, 52], [0, 7, 19, 25, 45, 59]),
    63: ([0, 9, 13, 18, 19, 26, 36, 38, 41, 52], [1, 2, 4, 8, 16, 32]),
}


def witness(n):
    if n in exceptions:
        pos, neg = exceptions[n]
        return [(i, 1) for i in pos] + [(i, -1) for i in neg]
    # Arasu, Gordon and Zhang, arXiv:1908.08447v3, Theorem 6.2.
    assert n % 14 == 0 and n >= 28
    m = n // 14
    word = []
    for j in (0, 1, 2, 4):
        s = 1 if j else -1
        for t in (0, 1):
            word.extend(
                [
                    ((2 * j * m + 7 * m * t) % n, s * (-1) ** t),
                    ((1 + j * m + 7 * m * t) % n, s),
                ]
            )
    return word


def verify(n, row):
    assert len(row) == len(dict(row)) == 16
    assert gcd(n, *(i - row[0][0] for i, v in row)) == 1
    diffs = {}
    for i, x in row:
        assert 0 <= i < n and abs(x) == 1
        for j, y in row:
            d = (i - j) % n
            diffs[d] = diffs.get(d, 0) + x * y
    assert {d: v for d, v in diffs.items() if v} == {0: 16}


def catalogue(limit):
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        [
            "order",
            "weight",
            "affine",
            "extended",
            "positive_positions",
            "negative_positions",
        ]
    )
    for n in range(1, limit + 1):
        a, e = counts(n)
        assert bool(a) == (n in exceptions or (n % 14 == 0 and n >= 28))
        if a:
            row = sorted(witness(n))
            verify(n, row)
            writer.writerow(
                [
                    n,
                    16,
                    a,
                    e,
                    *(
                        " ".join(str(i) for i, v in row if v == sign)
                        for sign in (1, -1)
                    ),
                ]
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    catalogue(int(sys.argv[1]) if len(sys.argv) > 1 else 1000000)

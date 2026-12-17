"""Verify the finite applications of the high two-part reduction. Python 3.10+."""

import csv
import hashlib
import json
import sys
from itertools import product
from math import gcd
from pathlib import Path

EXCLUSIONS = {
    64: (224, 368, 448, 560, 720, 736, 752, 784, 880, 896),
    256: (736, 992),
}
BLOBS = {
    "cwm.json": "e07edd6cb2ca5a7fd97a15c348818f5c12d05af655c5cb880c8e3082238ee2dd",
    "cw_open.csv": "499094d466d6663498db0b8abb3fe117c0384548aea3dda3a0468e3ac10f63b4",
}


def possible(w, weight):
    if weight > w:
        return None
    # Exhaust normalized doubling-invariant ternary rows, without properness.
    order = []
    todo = set(range(w))
    while todo:
        j = min(todo)
        cycle = []
        while j in todo:
            cycle.append(j)
            todo.remove(j)
            j = 2 * j % w
        assert j == cycle[0]
        if len(cycle) <= 10:
            order.append(cycle)
    assert weight == 16
    for assignment in product((0, -1, 1), repeat=len(order)):
        if sum(z * len(g) for z, g in zip(assignment, order)) != 4:
            continue
        row = [(i, z) for z, g in zip(assignment, order) if z for i in g]
        if len(row) != 16:
            continue
        corr = [0] * w
        for i, x in row:
            for j, y in row:
                corr[(i - j) % w] += x * y
        if corr == [16] + [0] * (w - 1):
            return row
    return None


def lift(n, w, row):
    # Multiplication by the inverse of w maps vertical M to M modulo 2M.
    h = n // 2
    word = {}
    for j, z in row:
        i = (n // w) * (j * pow(n // w, -1, w) % w)
        for t, x in ((0, z), (h, -z), (1, z), (h + 1, z)):
            a = (i + t) % n
            assert a not in word
            word[a] = x
    assert len(word) == 64 and gcd(n, *(i - min(word) for i in word)) == 1
    corr = [0] * n
    for i, x in word.items():
        for j, y in word.items():
            corr[(i - j) % n] += x * y
    assert corr == [64] + [0] * (n - 1)


def verify(folder=None):
    if not __debug__:
        raise SystemExit("Enable assertions")
    if folder:
        src = Path(folder)
        for f, h in BLOBS.items():
            assert hashlib.sha256((src / f).read_bytes()).hexdigest() == h
        table = json.loads((src / "cwm.json").read_bytes())
        with (src / "cw_open.csv").open(newline="", encoding="utf-8-sig") as file:
            gsi = {
                (int(r["n"]), int(r["k"])): r["status"] for r in csv.DictReader(file)
            }
    examined = 0
    positive = []
    for r in (3, 4):
        weight = 4**r
        unresolved = []
        for n in range(weight, 1001, 2 ** (r + 1)):
            examined += 1
            w = n // (n & -n)
            witness = possible(w, weight // 4)
            expected = weight == 64 and (w % 21 == 0 or w % 31 == 0)
            assert bool(witness) == expected
            if witness:
                lift(n, w, witness)
                positive.append(n)
            if n in EXCLUSIONS[weight]:
                assert not witness
                print(
                    "excluded", n, weight, "odd part", w, "required weight", weight // 4
                )
            if folder:
                status = table[f"CW({n},{2**r})"]["status"]
                if status == "Open":
                    assert gsi[n, weight] == "undecided"
                    unresolved.append(n)
                else:
                    assert status == ("Yes" if expected else "No")
        if folder:
            assert tuple(unresolved) == EXCLUSIONS[weight]
    assert examined == 83 and positive == [336, 496, 672, 992]
    print(
        "checked",
        examined,
        "positive controls",
        positive,
        "pinned comparison",
        bool(folder),
    )


if __name__ == "__main__":
    verify(sys.argv[1] if len(sys.argv) > 1 else None)

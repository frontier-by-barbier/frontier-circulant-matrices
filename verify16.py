"""Reproduce the finite tables, using both universal enumerators."""

import sys
from itertools import product
from math import gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fibres  # noqa: E402
import split16  # noqa: E402


def move(a, u=1, c=0):
    d = len(a)
    out = [0] * d
    for j, z in enumerate(a):
        out[(u * j + c) % d] = z
    return tuple(out)


def units(d):
    return [u for u in range(d) if gcd(u, d) == 1]


def parity(a):
    return tuple(z % 2 for z in a)


def verify():
    rows = fibres.search()
    assert rows == split16.generate()
    groups = {}
    for d, word in rows:
        dense = tuple(dict(word).get(i, 0) for i in range(d))
        assert move(dense, 2) == dense and sum(dense) == 4
        odd = [i for i, z in word if z % 2]
        if odd:
            assert gcd(d, *(i - odd[0] for i in odd)) == 1
        groups.setdefault(d, []).append(dense)
    assert sorted(groups) == [1, 7, 15, 21, 31, 63]
    assert set(groups[7]) == {
        move(a, s)
        for s in (1, -1)
        for a in [(-2, 2, 2, 0, 2, 0, 0), (1, -1, -1, 2, -1, 2, 2)]
    }
    seven = [a for a in groups[7] if not any(parity(a))]
    supports = {tuple(map(abs, move(a, 1, c))) for a in seven for c in range(7)}
    assert len(supports) == 14 and all(
        any(x * y for x, y in zip(a, b)) for a, b in product(supports, repeat=2)
    )
    print(
        "d rows even odd-parity-pairs off-diagonal ternary-classes double-classes extended"
    )
    table = []
    for d, block in sorted(groups.items()):
        ternary = {
            min(move(a, u) for u in units(d)) for a in block if max(map(abs, a)) == 1
        }
        pairs = off = 0
        affine = set()
        ext = set()
        for a, b, c in product(block, block, range(d)):
            if not any(parity(a)) or parity(a) != parity(move(b, 1, c)):
                continue
            pairs += 1
            if a == b and c == 0:
                continue
            off += 1
            assert d == 31 and not c
            assert all(abs(x + y) <= 2 and abs(x - y) <= 2 for x, y in zip(a, b))
            orbit = [(move(a, u), move(b, u)) for u in units(d)]
            affine.add(min(orbit))
            ext.add(min(orbit + [(y, x) for x, y in orbit]))
        line = (
            d,
            len(block),
            sum(not any(parity(a)) for a in block),
            pairs,
            off,
            len(ternary),
            len(affine),
            len(ext),
        )
        print(*line)
        table.append(line)
    assert table == [
        (1, 1, 1, 0, 0, 0, 0, 0),
        (7, 4, 2, 2, 0, 0, 0, 0),
        (15, 2, 0, 2, 0, 0, 0, 0),
        (21, 2, 0, 2, 0, 1, 0, 0),
        (31, 12, 0, 24, 12, 2, 2, 1),
        (63, 6, 0, 6, 0, 1, 0, 0),
    ]
    print("Both enumerations agree coefficient by coefficient.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify()

"""Two explicit proper CW(363,81) examples. Standalone, Python 3.10+."""

import json
from math import gcd
from pathlib import Path


def verify(data):
    classes = set()
    n = 363
    for case in data:
        row = [0] * n
        for sign, key in [(1, "plus"), (-1, "minus")]:
            for i in case[key]:
                if type(i) is not int or not 0 <= i < n or row[i]:
                    raise ValueError("position")
                row[i] = sign
        supp = [i for i, z in enumerate(row) if z]
        if len(supp) != 81 or gcd(n, *(i - supp[0] for i in supp)) != 1:
            raise ValueError("support")
        for t in range(n):
            if sum(row[i] * row[i - t] for i in supp) != (81 if not t else 0):
                raise ValueError(f"shift {t}")
        images = []
        for u in range(1, n):
            if gcd(u, n) != 1:
                continue
            for sign in (-1, 1):
                a = bytes(1 + sign * row[(u * j) % n] for j in range(n))
                images.append(min((a + a)[j : j + n] for j in range(n)))
        classes.add(min(images))
    if len(classes) != len(data) or len(classes) != 2:
        raise ValueError("class count")
    print("Two inequivalent proper examples. 726 correlations checked.")


if __name__ == "__main__":
    verify(json.loads(Path(__file__).with_name("cw363.json").read_bytes()))

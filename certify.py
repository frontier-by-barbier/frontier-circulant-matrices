"""Independent finite certificate checker. No imports from the rule generator."""

import json
from math import isqrt
from pathlib import Path


def require(ok):
    if not ok:
        raise ValueError("Invalid rule certificate")


def check(rule):
    b, d, ell = (rule[k] for k in ("b", "d", "prime"))
    require(1 <= b <= 500 and b % 3 != 0 and 2 <= d <= 500)
    require(
        3 < ell <= 100000 and b % ell and all(ell % i for i in range(2, isqrt(ell) + 1))
    )
    order = next(i for i in range(1, ell) if pow(3, i, ell) == 1)
    require(order % d == 0)
    # Work with sum and sum of squares mod 2d instead of triangular coordinates.
    # Equal triangular pairs allow a simultaneous offset by d in both raw coordinates.
    m = 2 * d
    seen = set()
    pairs = {(0, 0)}
    for j in range(b):
        if j in seen:
            continue
        pos = j
        length = 0
        while pos not in seen:
            length += 1
            seen.add(pos)
            pos = 3 * pos % b
        require(pos == j)
        pairs = {
            ((s + length * z) % m, (k + length * z * z) % m)
            for s, k in pairs
            for z in range(-2, 3)
        }
    closure = pairs | {((s + d) % m, (k + d) % m) for s, k in pairs}
    require(len(closure) == 2 * rule["reachable"])
    prefix, period = rule["start"], rule["period"]
    require(0 <= prefix < m and 1 <= period <= m)
    require(pow(3, prefix + 1, m) == pow(3, prefix + 1 + period, m))
    missing = [
        r
        for r in range(1, prefix + period + 1)
        if (pow(3, r, m), pow(3, 2 * r, m)) not in closure
    ]
    require(missing == rule["blocked"] and any(r > prefix for r in missing))
    return len(missing) == prefix + period


def audit(families):
    unique = {(f["b"], f["d"]) for f in families}
    require(len(unique) == len(families) > 0)
    return sum(map(check, families))


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("rules.json").read_bytes())
    print(len(data), "rules checked,", audit(data), "for every positive exponent")

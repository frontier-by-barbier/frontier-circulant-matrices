"""Identify the intrinsic orders of every normalized improper row in the atlas."""

import csv
import os
import shlex
import subprocess
import sys
import tempfile
from collections import defaultdict
from math import gcd
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import verify as v


def census(d, rows):
    n, k = d["n"], d["k"]
    groups = defaultdict(set)
    assert rows and len(set(rows)) == len(rows)
    for x in rows:
        positions = [i for i in range(n) if x[i]]
        g = gcd(n, *(i - positions[0] for i in positions))
        assert g > 1 and positions[0] % g == 0
        y = x[::g]
        assert len(y) == n // g and sum(y) == sum(x)
        assert v.proper(y) and v.correlation(y, k) and v.correlation(x, k)
        groups[g].add(y)
    for g, words in sorted(groups.items(), reverse=True):
        m = n // g
        seen = set()
        reps = 0
        for word in sorted(words):
            if word in seen:
                continue
            orbit = {
                tuple(word[i * u % m] for i in range(m))
                for u in range(1, m)
                if gcd(u, m) == 1
            }
            assert not seen.intersection(orbit) and orbit <= words
            seen.update(orbit)
            reps += 1
        assert seen == words
        yield [n, k, d["argument"], g, m, len(seen), reps]


def main():
    computed = []
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / ("scan.exe" if os.name == "nt" else "scan")
        args = shlex.split(os.environ.get("CXX", "g++"))
        args += ["-std=c++17", "-O3", "-DROTATIONS", str(ROOT / "scan.cpp")]
        subprocess.run(args + ["-o", str(exe)], check=True)
        with subprocess.Popen(
            [exe], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True
        ) as proc:
            try:
                for d in v.table():
                    if d["conclusion"] == "improper-only":
                        lifts = []
                        v.run_case(d, proc, lifts)
                        computed.extend(census(d, lifts))
            finally:
                proc.stdin.close()
            assert proc.wait() == 0
    with (ROOT / "suborders.csv").open(encoding="utf-8", newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == [
            "n",
            "k",
            "argument",
            "support_gcd",
            "reduced_order",
            "normalized_rows",
            "affine_classes",
        ]
        assert [list(map(str, r)) for r in computed] == list(reader)
    print("Verified", sum(r[5] for r in computed), "normalized improper rows")
    for r in computed:
        print(*r)


if __name__ == "__main__":
    main()

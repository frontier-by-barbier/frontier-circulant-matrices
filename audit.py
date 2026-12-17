"""Independent, offline verifier for atlas.csv. Luis Barbier (FRONTIER)."""

import argparse
import csv
import io
import json
import os
import shlex
import shutil
import subprocess
import tempfile
from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path
from time import monotonic

ROOT = Path(__file__).resolve().parent
FIELDS = (
    "n",
    "k",
    "w",
    "conclusion",
    "argument",
    "amplitude",
    "scale",
    "subgroup",
    "orbits",
    "tested",
    "survived",
    "parity_matches",
)


def require(condition, error):
    if not condition:
        raise ValueError(error)


def case(row):
    return int(row["n"]), int(row["k"]), int(row["w"])


def claims():
    data = (ROOT / "atlas.csv").read_bytes()
    print("atlas.csv SHA-256", sha256(data).hexdigest(), flush=True)
    table = csv.DictReader(io.StringIO(data.decode("utf-8-sig")))
    require(tuple(table.fieldnames) == FIELDS, "Unexpected column names")
    rows = list(table)
    require(
        rows and len({case(r)[:2] for r in rows}) == len(rows),
        "Empty or duplicate cases",
    )
    for r in rows:
        n, k, w = case(r)
        s = isqrt(k)
        require(
            1 < w <= n <= 2000
            and n % w == 0
            and 0 < k <= n
            and s * s == k
            and gcd(w, s) == 1,
            case(r),
        )
        require(r["conclusion"] in ("none", "improper-only"), case(r))
        require(r["argument"] in ("projection", "parity", "direct"), case(r))
    return rows


def compare(row, actual):
    triple = case(row)
    require(triple == case(actual), "Wrong instance returned")
    for key in FIELDS[3:]:
        want = row[key]
        if key not in ("conclusion", "argument"):
            want = int(want)
        got = actual[key]
        if key == "survived":
            # The input counts H-invariant rows before moment centering.
            got *= actual["translate_factor"]
        require(got == want, f"{triple} {key} expected {want!r}, obtained {got!r}")
    if actual["conclusion"] == "improper-only":
        require(
            actual["lifts"] and not actual["proper"] and min(actual["gcd"]) > 1, triple
        )
    else:
        require(not actual["lifts"], triple)


def brute(n, k, w):
    """Enumerate ternary rows directly, without multipliers or contraction."""
    s = isqrt(k)
    good = proper = 0
    divisors = set()
    for pos in combinations(range(n), k):
        total = sum(pos)
        for neg in combinations(pos, (k - s) // 2):
            if (total - 2 * sum(neg)) % w:
                continue
            x = [0] * n
            for i in pos:
                x[i] = 1
            for i in neg:
                x[i] = -1
            if n == 2 * w and sum(x[::2]) - sum(x[1::2]) != s:
                continue
            if any(sum(x[i] * x[i - d] for i in pos) for d in range(1, n // 2 + 1)):
                continue
            divisor = gcd(n, *(i - pos[0] for i in pos))
            divisors.add(divisor)
            good += 1
            if divisor == 1:
                proper += 1
    return good, proper, sorted(divisors)


def controls(exe):
    small = [(n, 4, n) for n in (7, 9, 13, 21)]
    small.extend(
        (n, s * s, n // 2)
        for n in (6, 10, 14, 18)
        for s in range(2, isqrt(n) + 1)
        if gcd(n // 2, s) == 1
    )
    expected = [brute(*c) for c in small]
    require(
        any(p for _, p, _ in expected) and any(t and not p for t, p, _ in expected),
        "Insufficient controls",
    )
    request = "".join("%d %d %d\n" % c for c in small)
    for extra in ([], ["--plain"]):
        lines = subprocess.run(
            [exe, *extra], input=request, capture_output=True, check=True, text=True
        ).stdout.splitlines()
        require(len(lines) == len(small), "Control count mismatch")
        for c, line, want in zip(small, lines, expected):
            r = json.loads(line)
            got = r["lifts"], r["proper"], r["gcd"]
            require(case(r) == c and got == want, ("control", c, want, got))
    print(len(small), "direct ternary controls passed in both search modes", flush=True)


def compile_audit(tmp):
    cxx = (
        os.environ.get("CXX")
        or shutil.which("c++")
        or shutil.which("g++")
        or shutil.which("clang++")
    )
    require(cxx, "Use a C++17 compiler or supply --binary")
    compiler = [cxx] if Path(cxx).is_file() else shlex.split(cxx, posix=os.name != "nt")
    exe = Path(tmp) / ("audit.exe" if os.name == "nt" else "audit")
    subprocess.run(
        [*compiler, "-std=c++17", "-O3", str(ROOT / "audit.cpp"), "-o", str(exe)],
        check=True,
    )
    return str(exe)


def replay(exe, rows, plain, record):
    controls(exe)
    start = monotonic()
    counts = Counter()
    totals = Counter()
    command = [exe] + (["--plain"] if plain else [])
    process = subprocess.Popen(
        command, stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True
    )
    try:
        for i, row in enumerate(rows, 1):
            triple = case(row)
            process.stdin.write("%d %d %d\n" % triple)
            process.stdin.flush()
            line = process.stdout.readline()
            require(bool(line), ("Checker stopped", triple))
            obj = json.loads(line)
            compare(row, obj)
            if record:
                record.write(line)
                record.flush()
            counts[obj["conclusion"], obj["argument"]] += 1
            for name in (
                "tested",
                "centered",
                "enumerated",
                "survived",
                "parity_matches",
                "capacity_fail",
                "min_fail",
                "max_fail",
                "lifts",
                "proper",
            ):
                totals[name] += obj[name]
            if i % 50 == 0 or i == len(rows):
                print("Verified", i, "of", len(rows), flush=True)
        process.stdin.close()
        require(process.wait() == 0, "Checker execution failed")
    finally:
        if process.poll() is None:
            process.kill()
            process.wait()
    for key, value in sorted(counts.items()):
        print(*key, value)
    print("Totals", json.dumps(totals, sort_keys=True))
    print(
        "All assertions and claimed counts agree. Elapsed seconds",
        round(monotonic() - start, 2),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, help="Precompiled audit.cpp executable")
    parser.add_argument(
        "--plain", action="store_true", help="Disable unit and residue reductions"
    )
    parser.add_argument(
        "--only",
        type=int,
        nargs=2,
        metavar=("ORDER", "WEIGHT"),
        help="Check one specified case",
    )
    parser.add_argument(
        "--record", type=Path, help="Create a fresh JSON Lines transcript"
    )
    args = parser.parse_args()
    rows = claims()
    if args.only:
        rows = [r for r in rows if case(r)[:2] == tuple(args.only)]
        require(len(rows) == 1, "Unknown case")
    with tempfile.TemporaryDirectory() as tmp:
        exe = str(args.binary.resolve()) if args.binary else compile_audit(tmp)
        if args.record:
            with args.record.open("x", encoding="utf-8", newline="\n") as record:
                replay(exe, rows, args.plain, record)
        else:
            replay(exe, rows, args.plain, None)


if __name__ == "__main__":
    main()

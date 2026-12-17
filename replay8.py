"""Two independent complete enumerations for the eleven remaining order tests."""

import argparse
import json
import os
import shlex
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

D = Path(__file__).resolve().parent
sys.path.insert(0, str(D))
import primary8
import verify363


def secondary(folder):
    states = {}
    for path in (folder / "proof8.log", folder / "proof11.log"):
        rows = set()
        count = None
        for line in path.read_text().splitlines():
            tag, *xs = line.split()
            if tag == "STEP":
                n, count, tests = map(int, xs)
                assert not rows
            elif tag == "W":
                assert len(xs) == n
                rows.add(tuple(map(int, xs)))
            elif tag == "END":
                assert count == len(rows) and int(xs[0]) == n and n not in states
                states[n] = rows
                rows = set()
                count = None
            else:
                raise ValueError("unrecognized transcript")
        assert not rows and count is None
    return states


def compare(folder, cached=False):
    results = json.loads((folder / "fold_results.json").read_bytes())
    plans = json.loads((folder / "fold_plans.json").read_bytes())
    other = secondary(folder)
    assert primary8.digest(other[121]) == plans["121"]["intermediate_sha256"]
    assert sorted(map(int, results)) == [
        80,
        104,
        121,
        160,
        182,
        208,
        242,
        260,
        280,
        320,
    ]
    for key, s in results.items():
        w = int(key)
        rows = other[w]
        if w == 121:
            rows = {v for v in rows if max(map(abs, v)) <= 2}
        assert primary8.digest(rows) == s["sha256"] and len(rows) == s["rows"]
        if cached:
            check, _ = primary8.classify(w, rows)
            assert check == s
    for name in ("fold_plans.json", "fold_results.json", "cw363.json"):
        assert json.loads((folder / name).read_bytes()) == json.loads(
            (D / name).read_bytes()
        )
    verify363.verify(json.loads((folder / "cw363.json").read_bytes()))
    for n in [240, 363, 480, 546, 624, 720, 726, 780, 840, 936, 960]:
        w = n
        while w % 3 == 0:
            w //= 3
        s = results[str(w)]
        if s["rows"] == 0:
            status = "none"
        elif n // w == 3:
            status = "proper" if s["lifts"] else "no proper"
        elif s["collision_pairs_on_representatives"] == 0:
            status = "no proper"
        else:
            status = "undecided"
        assert status == ("proper" if n == 363 else "none" if n == 840 else "no proper")
        print(n, status)
    print(
        "MATCH",
        len(results),
        "horizontal sets",
        "cached replay" if cached else "fresh enumeration",
    )


def run(folder):
    def cpp(name):
        compiler = shlex.split(os.environ.get("CXX", "g++"))
        exe = folder / name
        subprocess.run(
            [*compiler, "-std=c++17", "-O3", str(D / (name + ".cpp")), "-o", str(exe)],
            check=True,
            timeout=120,
        )
        return exe

    def primary():
        exe = cpp("prime")
        with (folder / "prime.log").open("wb") as file:
            subprocess.run([exe], check=True, stdout=file, timeout=900)
        primary8.run(folder)

    def alternative():
        exe = cpp("second")
        for file, data in [
            ("proof8.log", (D / "routes.txt").read_bytes()),
            (
                "proof11.log",
                b"3 9 2 11 -9 9 81 0 121 -4 4 81 0 3 9 3 11 -9 9 81 0 121 -4 4 81 0 242 -2 2 81 0\n",
            ),
        ]:
            with (folder / file).open("wb") as stream:
                subprocess.run(
                    [exe], input=data, stdout=stream, check=True, timeout=1200
                )

    with ThreadPoolExecutor(2) as pool:
        jobs = [pool.submit(f) for f in (primary, alternative)]
        for job in jobs:
            job.result()
    compare(folder)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    p = argparse.ArgumentParser()
    p.add_argument("--cached", action="store_true", help="local transcript audit only")
    opt = p.parse_args()
    if opt.cached:
        compare(D, True)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            run(Path(tmp))

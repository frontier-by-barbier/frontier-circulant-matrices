"""Check source statuses for the paper and the atlas. Python 3.10+."""

import argparse
import csv
import hashlib
import io
import json
from collections import Counter
from math import isqrt
from pathlib import Path
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parent
PAPER = {(341, 36), (341, 144), (682, 36), (682, 144), (682, 324)}


def main():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    p = argparse.ArgumentParser(description=__doc__)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "--local",
        type=Path,
        metavar="DIR",
        help="directory with cwm.json and cw_open.csv",
    )
    source.add_argument(
        "--download",
        action="store_true",
        help="read the two pinned raw GitHub files into memory",
    )
    a = p.parse_args()
    files = {}
    for name, d in json.loads((ROOT / "sources.json").read_bytes()).items():
        assert name in {"cwm.json", "cw_open.csv"}
        if a.local:
            b = (a.local / name).read_bytes()
        else:
            assert d["url"].startswith("https://raw.githubusercontent.com/")
            with urlopen(d["url"], timeout=60) as resp:
                b = resp.read()
        assert hashlib.sha256(b).hexdigest() == d["sha256"]
        assert (
            hashlib.sha1(f"blob {len(b)}\0".encode() + b).hexdigest() == d["git_blob"]
        )
        files[name] = b
    reference = {}
    for key, v in json.loads(files["cwm.json"]).items():
        assert key.startswith("CW(") and key.endswith(")")
        n, s = map(int, key[3:-1].split(","))
        assert (n, s * s) not in reference
        reference[n, s * s] = v["status"]
    prior = list(csv.DictReader(io.StringIO(files["cw_open.csv"].decode("utf-8"))))
    gsi = {(int(x["n"]), int(x["k"])): x["status"] for x in prior}
    assert len(gsi) == len(prior)
    with (ROOT / "atlas.csv").open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    atlas = {(int(x["n"]), int(x["k"])) for x in rows}
    assert len(rows) == len(atlas) and atlas.isdisjoint(PAPER)
    for n, k in sorted(atlas | PAPER):
        assert isqrt(k) ** 2 == k
        assert reference[n, k] == "Open" and gsi[n, k] == "undecided", (n, k)
    print("Both snapshots match their Git IDs and SHA-256.")
    print("Gordon", len(reference), dict(Counter(reference.values())))
    print("Kumar", len(gsi), dict(Counter(gsi.values())))
    print(
        "Open and undecided",
        len(PAPER),
        "in the paper and",
        len(atlas),
        "in the atlas. No duplicate.",
    )


if __name__ == "__main__":
    main()

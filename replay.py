"""Check the manifest and replay the mathematical checks. No network access."""

import argparse
import hashlib
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def check_manifest():
    manifest = (ROOT / "SHA256SUMS").read_text(encoding="ascii")
    found = set()
    for line in manifest.splitlines():
        digest, name = line.split("  ", 1)
        if not name or Path(name).name != name or name in found:
            raise ValueError(f"Invalid manifest entry {name!r}")
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"SHA-256 mismatch for {name}")
        found.add(name)
    if not found:
        raise ValueError("Empty manifest")
    print("Verified", len(found), "file hashes", flush=True)


def run(script, *args):
    print("Running", script, *args, flush=True)
    subprocess.run(
        [sys.executable, "-I", "-S", "-B", str(ROOT / script), *args],
        cwd=ROOT,
        check=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true", help="Python-only subset")
    parser.add_argument(
        "--local", type=Path, help="directory with both pinned source files"
    )
    args = parser.parse_args()
    check_manifest()
    source = []
    catalogue = []
    if args.local:
        data = args.local.resolve()
        run("compare.py", "--local", data)
        source = ["--local", data]
        catalogue = ["--catalogue", data / "cwm.json"]
    run("check341.py")
    run("families.py")
    run("classify146.py")
    run("verify.py", "--case", "390", "324", "--python")
    if args.quick:
        print("Python-only subset passed. Full enumerations omitted.")
        return
    run("verify.py")
    run("audit.py")
    run("suborders.py")
    run("classify.py", *source)
    run("classaudit.py", "--rows", "representatives.csv", *catalogue)
    if not args.local:
        print(
            "Offline run used embedded reference fingerprints. Add --local for source comparison."
        )
    print("Full replay passed.")


if __name__ == "__main__":
    main()

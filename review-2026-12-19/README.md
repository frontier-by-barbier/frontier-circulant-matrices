# Circulant weighing matrices · 18 cases for independent review

Luis Barbier · FRONTIER by Barbier · 19 December 2026

These computer-assisted arguments concern **13 exclusions of all matrices** and **5 exclusions of proper matrices only**. All six packages were rerun locally within FRONTIER. External review and priority remain open. OpenAI Codex assisted with development and verification.

In CW(n,k), k is the weight. A proper row has support differences generating the entire cyclic group. An embedded row can exist when no proper row exists. [Case-by-case index](cases.csv) · [SHA-256 checksums](SHA256SUMS)

| Package | No matrix | Only embedded rows | Entry point |
| --- | --- | --- | --- |
| [Nine cases](CW-nine.zip) | (244,169), (420,121), (610,169), (640,289), (720,361) | (456,49), (855,49), (912,49), (915,169) | `verify.py` |
| [Five cases](CW-five.zip) | (684,121), (714,169), (765,361), (816,169) | (684,49) | `Round14/five.py` |
| [Two projection chains](CW-840-121.zip) | (840,121) | — | `verify.py` |
| [Paired projections](CW-960-289.zip) | (960,289) | — | `verify.py` |
| [Paired projections](CW-576-289.zip) | (576,289) | — | `verify.py` |
| [Joint projection chain](CW-840-169.zip) | (840,169) | — | `verify.py` |

## Reproduce one case

Use Linux with Python 3.12 and GNU C++17. The nine-case package also uses Lean 4.24.0 with Std for a local inequality. The full proofs have not been formalized in Lean. Inspect the sources first. From this directory in a fresh checkout, run

```sh
sha256sum -c SHA256SUMS
python3 -m zipfile -e CW-840-169.zip review-840-169
cd review-840-169
python3 -I -S -B verify.py
```

For each other package, extract into a separate empty directory and invoke its entry point with the same Python flags from the extraction root. Keep assertions enabled. Check for a zero exit status and the final PASS line. The five-case run instead prints four “No matrix” lines and ends with “CW(684,49) has embedded rows only.” An interrupted run is inconclusive.

For the nine cases, read `Round13/proof.md` together with `Round12/proof.md`. For the five cases, start with `Round14/FIVE.md`. The remaining packages each contain a proof note. A rerun verifies the computation under its stated assumptions. Independent checks of multiplier normalization, orbit coverage and completeness of each projection would be especially helpful.

[Report a discrepancy](https://github.com/frontier-by-barbier/.github/issues/new?template=verification.yml) with the case, commit, compiler and first divergent step. Earlier review packages cover [six weight-121 cases](https://github.com/frontier-by-barbier/frontier-circulant-matrices/issues/2) and [fifteen further cases](https://github.com/frontier-by-barbier/frontier-circulant-matrices/issues/3).


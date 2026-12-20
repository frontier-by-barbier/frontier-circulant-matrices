# CW(635,361) · Computational nonexistence argument

Luis Barbier · FRONTIER by Barbier · 20 December 2026  
Computational work with OpenAI Codex. Locally checked. External mathematical review is requested. No claim of priority.

[Read the argument](Proof635.md) · [Download the verification archive](FRONTIER-CW-635-361.zip)

The projection of length 127 has 152 relevant classes under multiplication of the indices by units. The comparison between two evaluations at fifth roots gives 2,401 candidate constraints on the outer slices. Each of the 364,952 combinations fails a necessary ternary condition.

To reproduce the calculation, extract the archive in an empty directory on Linux. Use Python 3.11 or newer and a C++17 compiler. The verifier compiles the included source locally. Read the source before running it.

    sha256sum -c SHA256SUMS
    python3 -I -S -B audit635.py

The final line should report 364952 pairs with no locally compatible ternary columns. The archive includes the proof, input tables, verification code and file hashes. The local runs share the mathematical argument. In particular, scrutiny of the valuation bounds and the reduction at 5 would be welcome.

Archive SHA-256

    1316db64c6fa478ef837a5c1355a5e37225ac5bf3bc5cd020a1c0d08a61de5fe

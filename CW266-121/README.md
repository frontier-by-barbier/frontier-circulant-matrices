# A proper circulant weighing matrix CW(266,121)

Luis Barbier · FRONTIER by Barbier · 20 December 2026

**Result.** A proper circulant weighing matrix of order 266 and weight 121 exists. This is a locally verified construction. Independent review is welcome. No claim of priority is made.

## Construction

Use [row.json](row.json) as the first row. Its 266 entries comprise 66 positive ones, 55 negative ones and 145 zeros. [sets.txt](sets.txt) lists the zero-based indices of the positive and negative entries. Define W by W[i,j] = row[(j − i) mod 266].

The inner product of the row with itself is 121. Every other cyclic shift has inner product zero with the first row. It follows that W times its transpose is 121 times the identity. Both 0 and 1 belong to the support. Their difference generates the entire cyclic group, so the support cannot fit into a coset of a proper subgroup.

## Verification

Run `python3 -I -B verify.py` in this directory with Python 3.10 or later. The standard-library verifier constructs all 266 rows and checks all 70,756 entries of the Gram matrix using exact integer arithmetic. To verify the file checksums on Linux run `sha256sum -c SHA256SUMS`.

## Discovery

The search combined integer projections on the cyclic group of order 133. For two projections of matching parity, the half-sum and half-difference define the two slices by parity of the index. The displayed row suffices for the existence proof independently of how the projections were found or whether the search is exhaustive.

The search and verification code were developed with assistance from OpenAI Codex. The [La Jolla repository](https://dmgordon.org/circulant-weighing-matrices/) describes the properness convention.

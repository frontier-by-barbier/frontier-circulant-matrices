# A proper circulant weighing matrix of order 366 and weight 169

Luis Barbier · FRONTIER by Barbier · 20 December 2026  
Computational work with OpenAI Codex. Locally checked. External review and priority remain open.

[The data](matrix.json) give the first row in order from 0 through 365, plus the sets P and N of indices with entries +1 and −1 respectively. Each subsequent row is a cyclic shift by one place. Run the following in the extracted directory with Python 3.9 or later.

    python -I -S -B verify.py
    python -I -S -B gram.py

The signed difference count at t is the number of ordered pairs at difference t with the same sign minus the number with opposite signs. This is the cyclic autocorrelation. The counts are 169 at zero and zero at all 365 other differences. Consequently the matrix W satisfies WWᵀ = 169 I. The support includes 0, 3 and 5, so its differences generate the full cyclic group. In particular the row is proper.

## How the row was found

A ternary row x of length 183 and weight 169 was obtained from a finite-field trace construction. The search found a second row z with identical support and the same autocorrelation by varying signs on orbits of multiplication by 13. In C₁₈₃ × C₂ put (x+z)/2 on the even coordinate and (x−z)/2 on the odd coordinate. These are ternary because x and z have the same support. Their sum and difference are x and z. Evaluating at the two characters of C₂ gives the required correlation identity on the product, which is cyclic of order 366.

The explicit row suffices for verification. The scripts need no external packages or network access. The result concerns order 366 only.

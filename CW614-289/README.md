# A proper circulant weighing matrix of order 614 and weight 289

Luis Barbier · FRONTIER by Barbier · 20 December 2026  
Computational work with OpenAI Codex. Locally checked. External review and priority remain open.

[The data](matrix.json) give the first row in order from 0 through 613, plus the sets P and N of indices with entries +1 and −1 respectively. Each subsequent row is a cyclic shift by one place. Run the following in the extracted directory with Python 3.9 or later.

    python -I -S -B verify.py
    python -I -S -B gram.py

The signed difference count at t is the number of ordered pairs at difference t with the same sign minus the number with opposite signs. This is the cyclic autocorrelation. The counts are 289 at zero and zero at all 613 other differences. Consequently the matrix W satisfies WWᵀ = 289 I. The support includes 0, 2 and 3, so its differences generate the full cyclic group. In particular the row is proper.

## How the row was found

A ternary row x of length 307 and weight 289 was obtained from a finite-field trace construction. The search found a second row z with identical support and the same autocorrelation by varying signs on orbits of multiplication by 17. In C₃₀₇ × C₂ put (x+z)/2 on the even coordinate and (x−z)/2 on the odd coordinate. These are ternary because x and z have the same support. Their sum and difference are x and z. Evaluating at the two characters of C₂ gives the required correlation identity on the product, which is cyclic of order 614.

The explicit row suffices for verification. The scripts need no external packages or network access. The result concerns order 614 only.

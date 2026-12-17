# Four proper CW(273,81) classes and a projection method for powers of three

**Luis Barbier (FRONTIER)** · Computational research note · External review pending

There are exactly **four classes** of proper $CW(273,81)$ under affine index changes and overall sign. For the existence and inequivalence part alone, save [cw273.json](cw273.json) and [witness273.py](witness273.py) together and run the latter with Python 3.10+. This tiny check needs no search, data download or external package. It does not by itself prove completeness.

Here $CW(n,k)$ means a row on $C_n$ with entries $0,\pm1$ satisfying $XX^*=k\delta_0$. Multiplication is cyclic convolution, star conjugates and reverses indices, $k$ is the actual weight. Proper means the differences of occupied indices generate $C_n$. We identify positions by $j\mapsto uj+c$ for units $u$ modulo $n$ and allow a global sign. No assertion about general matrix equivalence is intended.

The [60 applications](applications.csv) were marked open in the [La Jolla snapshot](https://github.com/dmgordo/circulant-weighing-matrices/blob/27614ed6170fe2138fa05e2a40ddfda6fd782f89/cwm.json) and undecided in the [comparison data](https://github.com/Generalised-Superintelligence/Circulant-Weighing-Matrices/blob/f77835d8fcf76b713dc121c42c4807c4b11a841f/checks/gsi-r-0025/data/cw_open.csv), excluding our [earlier atlas](atlas.csv). The La Jolla JSON uses the square root of the weight as its second parameter. Of these 60, our computation rules out every row in 44 cases and proper rows at 429, 615, 819 and 858. Order 273 admits proper rows. Eleven cases exceed the chosen search budget. These are comparisons with snapshots, without a claim of priority.

## Reduction

Let $q=3^r$ with $r\ge1$, $n=3^e w$, $e\ge1$, $3\nmid w$. Work in CRT coordinates $(h,j)$ modulo $3^e$ and $w$. The cyclic layers are $X_h$.

**Projection lemma.** Let $V$ be the evaluation of $X$ in the first coordinate at a primitive $3^i$-th root $\zeta$, for $1\le i\le e$. A common sign and power of $\zeta$ make the sum of the coefficients $q$ and all coefficients rational integers, even for even $w$.

Indeed $VV^*=q^2\delta_0$ and the coefficient sum $v$ satisfies $v\bar v=q^2$. The prime 3 is totally ramified in $\mathbb Z[\zeta]$, so $v/q$ is integral. Every conjugate has absolute value one. By Kronecker's theorem it is a root of unity, hence a signed power of $\zeta$. Normalize the sum.

For any automorphism of the coefficient field choose a simultaneous exponent inducing it on $\zeta$ and equal to one modulo $w$. It fixes every prime over 3 in the compositum, since all $3^i$-th roots reduce to one and the $w$-th roots are fixed. Apply [M. M. Tan, Group Invariant Weighing Matrices, Theorem 3.4](https://arxiv.org/abs/1610.01914v4). The norm parameter $q^2$ is coprime to $w$. Each automorphism therefore acts on this word by a translation, the scalar being fixed to one by the sum. A translation period must be zero by the autocorrelation. Thus the subgroup of order $3^{i-1}$ fixing the cube roots acts trivially, since its shifts have order dividing both $w$ and $3^{i-1}$.

The coefficients now lie in the Eisenstein integers. Conjugation can act only by a shift of order one or two. In the latter case the entries pair off with their conjugates, making the sum of their squared absolute values even, since each squared absolute value is an integer. This contradicts $q^2$ odd. This parity step removes a potential obstruction for even horizontal order. Compare [Tan, Theorem 4.3 and Corollary 4.5](https://arxiv.org/abs/1610.01914v4) for related odd-order restrictions.

**Top projection.** Normalize at order $3^e$ by a global sign and vertical translation. Write $M=3^{e-1}$. On reducing powers via $1+\zeta^M+\zeta^{2M}=0$, the basis of length $2M$ gives
$$
X_M=X_{2M},\quad D=X_0-X_{2M},\qquad X_h=X_{h+M}=X_{h+2M}\quad(0<h<M).
$$
Thus $D$ has sum $q$, coefficients between $-2$ and $2$ and $DD^*=q^2\delta_0$. Every integral word with that autocorrelation on $C_w$ is carried to a translate by multiplication of indices by three, by the multiplier theorem with Frobenius at 3. A sign is excluded by its nonzero sum. If the shift is $b$, translating by $t$ changes it to $b+2t$. To see that centering is always possible, set the first moment $\sum jD_j$ to zero modulo $w$ by translation. The sum $q$ is a unit modulo $w$, so this moment normalization is unique. Multiplication by three preserves the zero moment, forcing the shift to vanish. The same argument works for signed sum $-q$. Our searches allow all words fixed by tripling, including redundant translates at even $w$.

**Other projections.** If $D$ is ternary, its $q^2$ occupied positions already account for all of the weight of $X$, each with exactly one nonzero entry in layer zero. Thus a proper row requires at least one double. Write $P=D\bmod3$, which is nonzero. The folded layers $S_h=X_h+X_{h+M}+X_{h+2M}$ reduce to $P$ at zero and vanish elsewhere modulo three.

For any nontrivial vertical character of $C_M$, the projection of $S$ is integral without an additional phase. Indeed its reduction has nonzero constant coordinate and zero other coordinates in the integral power basis. A power of a primitive root of order $3d$ outside this basis reduces to the negative sum of two different basis vectors, using $1+z^d+z^{2d}=0$. Hence only a signed constant phase can work with the projection lemma. Every projected word is consequently congruent to $D$ modulo three.

For $e=1$ the only additional word is $A=S(1)$. The exact inverse is
$$
X_0=(A+2D)/3,\qquad X_1=X_2=(A-D)/3.
$$
Test ternarity, autocorrelation and properness directly. Conversely these formulas recover every normalized row. For $e\ge2$ write $A=S(1)$ and $B=S(\exp(2\pi i/3))$. At each order, conjugate roots give identical integral projections. For $3\nmid h$ the terms of order at least nine cancel in Fourier inversion by grouping roots differing by cube roots of unity. Hence
$$
X_h=(A-B)/3^e\quad (3\nmid h).
$$
A proper row requires two distinct integral words of that norm congruent to $D$ modulo three and congruent to one another modulo nine. In particular **$e\le r$** for every proper row, since each entry difference has magnitude at most $2q$. A collision alone would not prove existence.

## Exhaustiveness and reproducibility

Use Python 3.10+ and a C++17 compiler on Linux or WSL. Run from a checkout of this repository with assertions enabled.

~~~bash
python3 -I -S -B witness273.py
python3 -I -S -B certify.py
python3 -I -S -B regression.py
python3 -I -S -B frontier7.py
~~~

[frontier7.py](frontier7.py) compiles both backends in a temporary directory, reruns the enumeration and compares all four reference files. Set CXX if needed. The default budget is 1,500,000,000 projected assignments per distinct horizontal order and 900 seconds per backend. A timeout aborts the run. The optional cached mode checks supplied transcripts only. To try other admissible orders or larger rule domains use a fresh directory, for example

~~~bash
python3 -I -S -B frontier7.py --base 50 --mod 36 --add 1092 1365 --out trial
~~~

* [tri_search.cpp](tri_search.cpp) enumerates constants on tripling orbits. It prunes infeasible residual sums of $T(z)=z(z+1)/2$ and $T(-z)$, and keeps the lexicographic minimum under units. A branch is discarded only at a first known strict comparison with all preceding pairs assigned. Correlation is constant on each orbit of shifts. All unit images are restored.
* [tri_audit.cpp](tri_audit.cpp) groups positions by union-find, visits every assignment of the required sum and sum of squares without the unit reduction, and checks coordinate products for shifts up to reversal. The sets of surviving words must be identical. See [tests.csv](tests.csv). The last order-eight test is a positive control for weight nine.
* [chain.py](chain.py) enumerates signed companions by translating residue patterns and centering. Its integer correlation test encodes the product modulo $1024^w-1$, with the second word reversed. After subtracting the peak, each coefficient is bounded in absolute value by 81 by Cauchy–Schwarz. The encoded difference has magnitude below the modulus and vanishes only if each coefficient does, by successive reduction modulo 1024. [independent.py](independent.py) instead enumerates the orbits of each affine multiplier $j\mapsto 3j+b$ and tests signed distances. Both signed sets and the lift and collision counts must agree.
* At $w=91$ there are 61,867,520 assignments, 120 surviving projections and 48 normalized proper rows. Since 91 is odd a tripling-fixed translate is unique. The sign and vertical shift giving top sum $+9$ are also unique. A unit acts by permuting horizontal indices and possibly interchanging the two equal vertical layers. The 48 rows give four orbits of size 12. The verifier also canonicalizes all 48 directly under all affine permutations of 273 positions and both signs. The same horizontal computation excludes proper rows for $w=91$ and every $e\ge2$.

## Generating infinite exclusion families

[discover.py](discover.py) searches over base orders $b$ coprime to 3 and moduli $d\ge2$. The template is $w=bm$ with $\gcd(b,m)=1$ and $3\nmid w$. Require $d\mid\operatorname{ord}_\ell(3)$ for each prime $\ell\mid m$. Every orbit outside the subgroup of order $b$ has length divisible by $d$, by projection onto a nontrivial prime-power component of its additive order.

For every tripling orbit of length $L$ in that subgroup, independently select one of the five pairs
$$
L(T(z),T(-z))\pmod d,\qquad z\in\{-2,-1,0,1,2\}.
$$
If the pair $(T(q),T(-q))$ is missing from their sum set, **no matrix exists**, since the outside orbits contribute zero. Computing the complete trajectory of $3^r\bmod 2d$ proves a rule for infinitely many exponents. The [354 rule records](rules.json) may overlap. The field `blocked` contains positive exponent indices in the prefix and one cycle. After the first `start` indices repeat the next `period` indices. The field `prime` gives an admissible prime for $m$ whose arbitrary powers show that the order family is infinite.

[certify.py](certify.py) rebuilds the subgroup orbits directly and computes raw sums and squares modulo $2d$ instead. Two raw pairs map to identical triangular pairs exactly when their difference modulo $2d$ is $(0,0)$ or $(d,d)$. The independent computation checks each missing set and the periodicity identity. **34 records exclude all positive exponents.** [regression.py](regression.py) tests corruptions of certificates and examples.

For instance take $b=5,d=6$. The subgroup has one fixed position and one orbit of length four. Modulo three the required sum of squares is zero, forcing both orbit coefficients to vanish modulo three, hence to be zero. Their sum cannot then equal $3^r$ modulo six. This excludes every $CW(3^e\cdot 5m,3^{2r})$ under the stated conditions for all $e,r\ge1$. One may take $m=7^a73^c$ for arbitrary nonnegative $a,c$ since the orders are 6 and 12. Compare Tan's Corollary 4.5 for the related case with primes 3, 5 and 7.

**Methods.** Luis Barbier (FRONTIER) used OpenAI Codex for derivation, implementation, checks and writing. The two computations were developed in the same project. This is a mathematical argument with reproducible finite checks, without formal proof-assistant certification. Corrections and references to prior work are welcome.

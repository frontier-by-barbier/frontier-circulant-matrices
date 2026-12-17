# Bounded projections and a parity test for weights 64 and 256

**Luis Barbier (FRONTIER)** · Computational proof · External review pending

We give exclusions for all orders $2^e w$ with the odd parts specified below. In some cases this rules out even imprimitive rows. In the rest it rules out proper rows for $e\ge2$. The computation only involves odd parts, so a single test handles infinitely many orders.

## First test

Put $q=8$ or $16$ and $2M=2^e$ with $e\ge1$. Suppose $X$ is a ternary circulant row on $C_{2M}\times C_w$ of weight $q^2$ with zero off-peak periodic autocorrelation, where $w$ is odd. Properness means its support differences generate the group. Use the [projection lemma and normalization](dyadic.md) at a primitive $2M$-th root. The horizontal row

$$
D=X_0-X_M
$$

has sum $q$, satisfies $DD^*=q^2\delta_0$ and has coefficients in $[-2,2]$. All other differences $X_h-X_{h+M}$ vanish for $0<h<M$.

On $C_w$, doubling carries any integral word with that convolution norm to a translate, by [Tan, Theorem 3.4](https://arxiv.org/abs/1610.01914v4) with multiplier 2, using Frobenius at 2 in the odd cyclotomic field. A possible sign is positive since the sum is nonzero. If doubling gives a shift by $b$, translating the row by $-b$ makes it fixed. Apply the corresponding horizontal translation to the whole matrix. Thus $D$ is constant on doubling orbits. Enumerate these constants with the required sum, squared length and correlations. If no such $D$ exists then no matrix exists at any $e\ge1$.

## Second test

Assume now $e\ge2$. Set $S_h=X_h+X_{h+M}$ for $0\le h<M$ and $P=D\bmod 2$. For the surviving projections in this note, the code checks that $P$ has no nonzero translation period. In particular $P$ is nonzero.

The two words $A=S(1)$ and $B=S(-1)$ have the same norm condition as $D$, signed sum $\pm q$ and parity $P$ because $S_h$ is even for $h\ne0$. They satisfy two additional conditions.

1. Both are fixed by doubling. Indeed they are fixed up to translation by the multiplier theorem. Any shift must preserve $P$, which is already fixed by doubling. Thus it is zero.
2. They agree modulo four, since $A-B=2\sum_{h\text{ odd}}S_h$.

Enumerate **all** doubling-fixed signed words of parity $P$ and convolution norm $q^2\delta_0$, allowing every coefficient between $-q$ and $q$. In the cases below, reduction modulo four is injective on this set. Thus $A=B$.

For clarity, at any root of order at least four dividing $M$ the projection of $S$ is integral by the [parity argument](dyadic.md). Only the constant basis coordinate can survive because it is nonzero modulo two, and the projection lemma allows at most one coordinate. The values at a root and its negative therefore agree. Fourier inversion gives $M S_h=A-B=0$ at every odd $h$. Together with the vanishing differences, both layers in each such pair are zero. Since $M$ is even, the matrix cannot be proper.

## How to reproduce

Run [bounded.py](bounded.py) using Python 3.10+ without optimization. No downloads or extra packages are needed. Output columns are the odd part, square root of the weight, number of first-test assignments with the required sum and energy, number passing correlation, number of distinct parity patterns, number of representatives under multiplication of indices by units, and sorted sizes of the signed sets for these representatives. Unit actions permute the coordinates and commute with doubling, so they preserve every test.

One computation uses a depth-first orbit search and integer correlations, with one shift per doubling orbit. Another splits assignments into halves and uses a cyclic integer product. With $L=1024$ it evaluates the two words at $L$ and $L^{-1}$ modulo $L^w-1$. The product gives the encoded correlation. After subtracting the required peak, each coefficient has magnitude at most $q^2\le256$ by Cauchy–Schwarz. The encoded difference has magnitude strictly less than the modulus, and if zero each coefficient vanishes successively by reduction modulo $L$. Thus this comparison is exact. The two searches agree on totals and multiplicity of each surviving parity pattern. At the second stage, separate coefficient and polynomial searches compare the full signed sets before testing injectivity.

## Results

| Weight | No matrix for any $e\ge1$, odd parts | No proper matrix for any $e\ge2$, odd parts |
|---|---|---|
| 64 | 7, 23, 35, 45, 47, 49, 55, 69, 71, 77, 79, 89, 91, 95, 103, 115, 117, 119, 133, 135, 161, 165, 175, 203, 225, 245 | 73, 85, 127, 219 |
| 256 | 23, 31, 47, 49, 69, 89, 93, 105, 115, 117, 147, 155 | 151 |

The 43 distinct tests examine 10,218,759 first-stage assignments and find 334 survivors before the parity test. The scope of the second conclusion matters. A matrix of order 73 and weight 64, for example, embeds in order 292 without being proper there.

The [62 table applications](matched.csv) have orders divisible by four and weights 64 or 256. They were marked open in the [La Jolla snapshot](https://github.com/dmgordo/circulant-weighing-matrices/blob/27614ed6170fe2138fa05e2a40ddfda6fd782f89/cwm.json), undecided in the [second snapshot](https://github.com/Generalised-Superintelligence/Circulant-Weighing-Matrices/blob/f77835d8fcf76b713dc121c42c4807c4b11a841f/checks/gsi-r-0025/data/cw_open.csv), and absent from our [earlier atlas](atlas.csv). The JSON keys use the square root of the weight. The CSV repeats a test when several orders have the same odd part. The column `also_dyadic` marks the twelve cases already addressed by the [general reduction](dyadic.md). The total includes those twelve once. The conclusions `none` and `no proper` distinguish the two columns above. No priority claim is intended.

Method note. Luis Barbier (FRONTIER) used OpenAI Codex for derivation, implementation and checks. Both computational approaches were developed within the same project. External verification is welcome.

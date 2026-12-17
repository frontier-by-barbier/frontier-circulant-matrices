# Classification of proper rows at 73 parameter pairs

Luis Barbier (FRONTIER) · 17 December 2026

[Counts](classes.csv) · [One row per affine class](representatives.csv) · [A worked example at order 146](note146.md) · [Periodicity preprint](periodicity.pdf)

## The objects being counted

Throughout, $n=2w$ with $w$ odd, $k=s^2$ and $\gcd(w,s)=1$. The first row $X$ is indexed from 0 to $n-1$. Its entries are $0,1,-1$, its squared norm is $k$ and its cyclic autocorrelations are zero at every nonzero displacement. Properness means that all differences between occupied indices together generate $C_n$.

An **affine class** allows all transformations

$$X_i\longmapsto \varepsilon X_{ui+v},\qquad \varepsilon\in\{1,-1\},\quad \gcd(u,n)=1,\quad v\in C_n.$$

The **extended** relation also allows multiplication by $(-1)^i$. General equivalence of weighing matrices under arbitrary signed row and column permutations is outside the scope of these counts.

## Why the enumeration is exhaustive

Write $P_r$ and $Q_r$ for the entries of $X$ at the even and odd indices congruent to $r\bmod w$. Let $A=P+Q$ and $B=P-Q$. By the [two-character projection](method.md), both are integral rows of weight $k$ and height at most two on $C_w$. Conversely if both projected equations hold and $(A+B)/2,(A-B)/2$ are ternary, they give a row of weight $k$ on $C_n$. At each residue this last condition is exactly

$$A_r\equiv B_r\pmod 2,\qquad |A_r|+|B_r|\le 2.$$

1. Use a global sign to make the sum of $X$ positive. It is then $s$. Translation by $w$ flips the sign of the alternating sum without changing $A$. Require that alternating sum to be $s$ as well.
2. Center $A$ by requiring $\sum r A_r=0\bmod w$. Translation by an even index $j$ adds $js$ to this moment and preserves the alternating sum. There is a unique such translation modulo $n$ since $s$ and 2 are invertible modulo $w$. Thus every orbit under translations and global sign has one normalized row and exactly $n$ members of positive sum.
3. Enumerate all centered projections using the multiplier theorem and the sum, square sum and correlation tests in [the method](method.md). Take every ordered pair of projections, allowing repetitions. Keep $A$ centered and try all $w$ rotations of $B$. Recover the ternary row whenever the two local conditions hold. Keep precisely the proper rows by a gcd test. The projections of each recovered row determine the pair and rotation uniquely.
4. Units modulo $n$ preserve normalization. Their orbits on the resulting finite set give the affine classes. For an extended count, alternate the signs of one representative per affine class and normalize again. This induces an involution on the classes since every unit is odd and a translation can change the alternating factor only by a global sign. Each fixed point or pair is one extended class.

No assumption about large order is used here. In particular we allow overlapping supports for $A,B$ when the local conditions permit them.

## Two implementations

The first search uses `scan.cpp`, `verify.py` and `classify.py`. It encodes $0,+1,-1$ by the bytes $0,1,2$ and takes the lexicographically least normalized row per unit orbit. It recomputes the signed autocorrelations of each representative.

The second search uses `audit.cpp`, `classaudit.cpp` and `classaudit.py`. It works with positive and negative supports on each parity layer, enumerates its own projections and groups bit sets into orbits. With `--rows representatives.csv` it assigns each published row to an independently generated orbit and checks the bijection, multiplicities and alternating partners. The two searches need no shared rule for choosing representatives.

## Reading the data

Each row of `classes.csv` concerns one parameter pair. The file specifies the exact scope. The 73 cases come from affirmative entries of the [pinned catalogue](sources.json) with $s\ge4$, the hypotheses above, at most 150 multiplier orbits and a raw assignment budget of $10^9$ per case. The results classify these cases individually.

| Column | Meaning | Sum |
| --- | --- | ---: |
| `n`, `k` | Order and actual weight | |
| `assignments` | Integer orbit assignments satisfying sum and square sum before symmetry reduction | 487,382,279 |
| `projections` | Distinct centered projections with positive sum | 1,178 |
| `normalized` | Distinct normalized proper rows | 454,782 |
| `positive_sum` | Proper rows with sum $s$ | 300,552,724 |
| `affine` | Affine classes | 2,622 |
| `with_alternation` | Extended classes | 1,546 |
| `listed` | Examples in Gordon's pinned data | 121 |
| `represented` | Affine classes containing one or more of those examples | 101 |

In `representatives.csv` the pair `n,k` and the one-based `id` identify a class. The `row` field is a string in the alphabet `0+-`, beginning at index 0. Read this field as text. The `multiplicity` is the number of normalized rows in its unit orbit. Multiply it by $n$ to count the positive-sum rows of that class. The `partner` is the class ID after alternating signs and normalizing within the same parameter pair.

At 68 of the 73 pairs there are more affine classes than are represented by the listed examples. For instance, for $(n,k)=(434,64)$ there are 170 affine classes, 93 extended classes and two examples representing two affine classes. This comparison uses the precise relation defined here. It makes no claim that the catalogue intended to enumerate these orbits, or that a class absent from the sample is new in the literature.

## Reproduction

Run in this directory with Python 3.10 or later, assertions enabled, and a C++17 compiler.

~~~sh
python3 -B classify.py --case 146 64 --show
python3 -B classaudit.py --only 146 64 --rows representatives.csv
python3 -B classify.py
python3 -B classaudit.py --rows representatives.csv
~~~

For a source-level comparison, put the pinned `cwm.json` from [sources.json](sources.json) in a directory called `data`, then run

~~~sh
python3 -B classify.py --local data
python3 -B classaudit.py --catalogue data/cwm.json --rows representatives.csv
~~~

The second program also includes fingerprints of all 121 normalized examples for offline comparison. The first omits the last two columns when `--local` is absent. See [the main note](README.md) for attribution and limits.

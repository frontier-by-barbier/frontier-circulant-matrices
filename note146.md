# Six affine classes of proper CW(146,64)

Luis Barbier (FRONTIER)

## Scope and known existence

[Dan Gordon’s circulant weighing matrix catalogue](https://dmgordon.org/circulant-weighing-matrices/) already records existence. In the [pinned catalogue data](https://raw.githubusercontent.com/dmgordo/circulant-weighing-matrices/27614ed6170fe2138fa05e2a40ddfda6fd782f89/cwm.json), the entry `CW(146,8)` uses the square root of the weight as its second parameter. It has status “Yes” and gives an explicit example. Its positive and negative positions agree exactly with the representative $RS$ below. This note gives a reproducible classification under specified actions. No priority claim is made.

A ternary row $X$ on $C_{146}$ is required to satisfy $XX^*=64e_0$, with cyclic convolution and index reversal. It is proper if its support is not contained in a coset of a proper subgroup.

**Result.** There are 7,008 proper rows of sum 8. Allowing both signs, there are exactly six classes under the affine action

$$
 X(x)\longmapsto \pm x^a X(x^u),\qquad \gcd(u,146)=1.
$$

If the alternating sign change $X(x)\mapsto X(-x)$ is added, there are exactly three classes. Equivalence under arbitrary signed row and column permutations of the full matrix is outside the scope of this count.

## Normalization

Use $C_{146}=C_2\times C_{73}$. Add and subtract the two layers to obtain $A,B$. Both have entries of magnitude at most 2 and autocorrelation $64e_0$. At each position their parities agree and $|A_i|+|B_i|\le2$. Conversely, these conditions reconstruct a unique ternary solution

$$
 X_j=\tfrac12\left(A_{j\bmod73}+(-1)^jB_{j\bmod73}\right).
$$

The two characters of $C_2$ give the autocorrelation equivalence in both directions. A global sign change and a translation by 73 allow the two sums to be set to 8. A translation of a projection by $a$ changes its first moment modulo 73 by $8a$. Hence each projection has a unique centered translate with moment zero.

For a centered projection $Y$, the multiplier 2 fixes $Y$. Here is a short justification. The reduction of $(\mathbb Z/64)[C_{73}]$ modulo 2 is a product of fields since $x^{73}-1$ is separable. The corresponding idempotents lift uniquely one power of 2 at a time because $2e-1$ is invertible at an idempotent. Substitution $\sigma:x\mapsto x^2$ fixes each lifted idempotent, as it is ordinary squaring modulo 2. In each factor every nonzero element is a power of 2 times a unit. Thus $\sigma$ preserves the order of divisibility by 2 there. From $YY^*=0\bmod64$ we get $\sigma(Y)Y^*=0\bmod64$. The integral quotient $\sigma(Y)Y^*/64$ has sum 1 and squared norm 1, so it is a single translate of $e_0$. Multiplying by $Y$ gives $\sigma(Y)=x^aY$. The zero moment implies $8a=0\bmod73$, as required.

## A check with 175 candidates

Let $H=\langle2\rangle\bmod73$, of order 9. Index the eight nonzero cosets $iH$ in the order

$$
 i=1,3,5,9,11,13,17,25.
$$

The coefficient at zero is $-1$, since it is in $[-2,2]$ and is congruent to 8 modulo 9. The eight coset values satisfy $\sum v_i=1$ and $\sum v_i^2=7$. There are only two types.

* Seven entries have magnitude 1, four of them positive. The single zero can be moved to $H$ by a unit. This leaves $\binom74=35$ choices.
* One entry has magnitude 2 and three have magnitude 1. Move the double entry to $H$. There are four sign patterns on each choice of three single entries, giving $4\binom73=140$ choices.

Put $D_h=\sum_jY_jY_{j-h}$. The four orbits of nonzero shifts under $\pm H$ have representatives $1,3,5,11$. They have equal size. Since $\sum_{h\ne0}D_h=(\sum Y_j)^2-\sum Y_j^2=0$, the first three equations force the last.

| Fixed coset $H$ | Candidates | After $D_1=0$ | After $D_3=0$ | After $D_5=0$ |
|---|---:|---:|---:|---:|
| Zero | 35 | 10 | 3 | 1 |
| Double | 140 | 28 | 8 | 3 |

The four remaining coset vectors are

~~~
 0  1  1  1 -1 -1  1 -1
 2 -1  0  0  0 -1  1  0
 2  0  1 -1  0 -1  0  0
 2  0 -1  0 -1  0  0  1
~~~

Restoring all units gives eight centered projections of the first type and 24 of the second.

## Assembly of all representatives

Each odd support has size 64 or 28 and sums to zero modulo 73, since every nonzero coset sums to zero. A relative shift $a$ matching two such supports must satisfy $64a=0$ or $28a=0\bmod73$. In either case $a=0$. The two separately centered projections therefore share the same origin.

For the first type, the odd support determines the projection. Thus $A=B$, yielding eight improper centered solutions supported on just one layer.

For the second type, multiplication by a unit can move the odd support to $\{0\}\cup H\cup3H\cup5H$. The three resulting vectors, with the coefficient at zero always $-1$, are

~~~
R = -1 -1  1  0  2  0  0  0
S = -1  1 -1  0  0  0  2  0
T =  1 -1 -1  0  0  2  0  0
~~~

Their double entries occupy disjoint cosets. Hence exactly the six ordered pairs $RS,RT,SR,ST,TR,TS$ are permitted. Every one uses both layers. With 64 occupied positions it cannot lie in a coset of a subgroup of order 1 or 2 either. Each is proper.

The units modulo $H$ act regularly on the eight cosets. The stabilizer of the three active odd cosets must have order dividing both 8 and 3. It is trivial. Thus the six ordered pairs give distinct affine classes, each containing eight centered solutions. A positive-sum row has a unique translation with first moment zero modulo 73 and alternating sum 8. This yields $6\cdot8\cdot146=7008$ proper rows of positive sum. Alternating signs interchange $A$ and $B$, pairing the six classes into three.

## Reproduction

The independent Python checker uses the standard library. It verifies all correlations of every representative, every relative shift of projection pairs, all unit images, all signed translates of the proper centered solutions and the exact positions of Gordon’s catalogue example.

~~~sh
python3 -B classify146.py
python3 -B classify146.py --json
~~~

The second command prints the positive and negative positions of each of the six representatives.

The comparison uses commit `27614ed6170fe2138fa05e2a40ddfda6fd782f89` and Git blob `cdf59053127108c4591a1e842a89cfd024a14b4e`. For the entry `CW(146,8)`, serialize the first member of `sets` as a JSON pair of two integer arrays, positive positions first, with no spaces or final newline. Its SHA-256 is `801f4b045c686d36a1466772bc69791d73a1faaeeee9e6df55e306c221eaa511`. The checker regenerates this fingerprint from the independently constructed row $RS$.

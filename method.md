# A projection test for circulant weighing matrices

Luis Barbier (FRONTIER) · 17 December 2026

This note gives the mathematical reduction behind `atlas.csv` and describes the implementation in `verify.py` and `scan.cpp`. The [second verification](audit.md) derives the multiplier step in a finite ring and enumerates its own coefficient assignments. Neither implementation depends on the proof for orders 341 and 682.

## 1. What a row of the atlas proves

Use the group ring of $C_n$ with generator $x$. Multiplication is cyclic convolution and the star sends $x$ to $x^{-1}$. A circulant weighing matrix of order $n$ and weight $k=s^2$ is determined by a first row $X$ with entries $0,1,-1$ and

$$XX^*=s^2 e_0.$$

Evaluation at one gives a sum of $s$ or $-s$. We choose the positive sum. A row is proper when the differences between its occupied indices generate $C_n$. If $b$ is occupied, the test is $\gcd(n,\{i-b:X_i\ne 0\})=1$.

The conclusion `none` excludes all such rows. The stronger distinction in `improper-only` requires an example and a proof that every row fails the support test. In particular these two conclusions must be kept separate.

## 2. Projection and divisibility

Choose a divisor $w>1$ of $n$ with $\gcd(w,s)=1$. Add the coefficients by index modulo $w$. The map is a homomorphism commuting with the star. The resulting integer row $A$ has sum $s$, absolute entries at most $m=n/w$ and $AA^*=s^2 e_0$.

If a prime $p$ divides $s$ and some power of $p$ is $-1$ modulo $w$, then every entry of $A$ is divisible by $p$. In fact, in characteristic $p$, the star on the group ring is this iterate of Frobenius. The autocorrelation equation gives a positive power of $A$ equal to zero. Since $p$ does not divide $w$, the polynomial $x^w-1$ has no repeated factor there, so the ring has no nonzero nilpotents. Divide by $p$ and repeat. Let $c$ be the product of the full prime powers removed this way, $Y=A/c$ and $t=s/c$. We obtain

$$YY^*=t^2e_0,\qquad \sum_iY_i=t,\qquad |Y_i|\le h=\min(t,\lfloor m/c\rfloor).$$

The bound by $t$ follows from the sum of squares.

## 3. Multipliers and a common origin

Let $H$ be the intersection of the subgroups generated modulo $w$ by each prime divisor of $t$. Use the full unit group when $t=1$. The contracted multiplier theorem of McFarland, in the form of Theorem 4.1 of [Arasu, Gordon and Zhang](https://arxiv.org/abs/1908.08447v3), gives a translation for each $u\in H$. Here is a derivation for this setting.

Let $Y^{(u)}$ be the image under $x\mapsto x^u$. Define

$$Z=Y^{(u)}Y^*/t^2.$$

At a character of order $d\mid w$, write $y$ for the value of $Y$. Then $y\overline y=t^2$ and the character value of $Z$ is $\sigma_u(y)/y$ in the cyclotomic field of conductor dividing $d$. For each $p\mid t$, we have $p\nmid d$. The map $\sigma_u$ is a power of the Frobenius at $p$ and fixes each prime ideal over $p$, since the field is abelian. Thus the valuation of the ratio is zero at all these primes. At other primes the expression with denominator $t^2$ is integral. This includes the trivial character. Consequently every character value of $Z$ is an algebraic integer.

By Fourier inversion, each coefficient of $w Z$ is a rational algebraic integer and hence an integer. Also $t^2 Z$ has integer coefficients by construction. Coprimality gives integrality of $Z$. Since $ZZ^*=e_0$ and its sum is one, $Z=x^b$ for some $b$ and $Y^{(u)}=x^bY$.

Now center $Y$ by requiring $\sum_i iY_i=0\bmod w$. Translation by $j$ adds $jt$ to this moment, so exactly one translation is centered. Multiplication by a unit preserves zero moment. Every translation $b$ above vanishes at this origin. The same row therefore works for every multiplier, including multipliers fixing several residues.

## 4. Complete enumeration

For every orbit $O_i$ of $H$ on residues modulo $w$ assign an integer $v_i$ between $-h$ and $h$. Write $m_i=|O_i|$. The first search enumerates the solutions of

$$\sum_i m_i v_i=t,\qquad \sum_i m_i v_i^2=t^2.$$

The directed graph in `scan.cpp` stores the orbit index, remaining sum and remaining square sum. Assigning $v$ removes $m_i v$ and $m_i v^2$. If the suffix has length $L$, its sum $S$ and square sum $E$ must satisfy $|S|\le E$, $S^2\le LE$ and $E\le Lh^2$. With $g$ the gcd of the remaining orbit sizes, $g$ divides $S$ and $2g$ divides $S-E$ since $v-v^2$ is even. Each of these checks discards only impossible states. The empty suffix works exactly at $(0,0)$. Adding the counts of children counts all assignments.

For each surviving assignment test zero periodic autocorrelation at nonzero shifts. Equalities are shared by shifts in the same multiplier orbit and by opposite shifts. Grouping identical products of two orbit values gives the integer equations used by the engine.

By default, the search skips a prefix only if known entries already make it lexicographically smaller than an image under a unit. The ordering of a value $a$ uses the key $2|a|+[a<0]$. Comparisons stop at an unknown coordinate. Every full orbit has a greatest member and all unit images of each surviving member are restored in a set. A counter adds the exact number of skipped leaves and checks the total. Running `--plain` removes this reduction.

The default search also applies Section 2 to every further projection of $Y$ to a proper divisor of $w$ larger than one. Each forced divisibility of a projected coefficient gives a linear congruence in the orbit values. A congruence is checked when its last variable is known. Again the full number of discarded leaves is recorded. The plain search omits this step too.

The C++ search returns every survivor in this data set. The driver rejects a truncated survivor list. As a cross-check it packs each recovered row as a signed base-$B$ integer with $B>2s^2+1$ and checks the product with its reversal modulo $B^w-1$. The coefficient differences have absolute value at most $s^2$ by Cauchy's inequality. Their packed sum has absolute value less than the modulus, and reduction successively modulo $B$ gives zero in every position. The second program checks these correlations by direct summation.

An empty list proves `none` by projection. If $w=n$ all survivors are ternary and can be tested for properness directly. Otherwise we proceed to the next test only when $w$ is odd and $2w$ divides $n$. Keep the centered survivors with scale $c$ restored.

## 5. The parity test

Project $X$ by index modulo $w$ and parity. There are $l=n/(2w)$ entries in each of the $2w$ fibers. Write $P$ for the even sums and $Q$ for the odd sums. The two characters of $C_2$ give

$$A=P+Q,\qquad B=P-Q.$$

Both are rows satisfying the projected equation in Section 2. Translation by $w$ interchanges the two layers, flipping the sign of $B$ alone. Together with a global sign, this lets us take both sums positive. We can center $A$ by an even translation since $w$ is odd. The origin of $B$ may differ. The search tries all ordered pairs of centered survivors, including repeats, and every relative rotation. A bit mask groups pairs with the same parity at all positions, as required to recover $P$ and $Q$ by halving.

If $|A_i|+|B_i|>2l$, some half-fiber sum exceeds $l$ in absolute value, which is impossible. Otherwise each half-fiber sum $z$ allows a number of occupied entries ranging in steps of two from $|z|$ to $l-((l-|z|)\bmod 2)$. The total must include $s^2$ in the corresponding range. When $l>1$, a pair passing these necessary conditions leaves this test inconclusive and cannot support an entry in the atlas.

When $l=1$, the two half-fiber sums give the unique ternary lift. Its autocorrelation equation holds because the two character maps together are injective over the rationals. We test every such lift for properness. For each `improper-only` conclusion `--witness` displays a row with sum $s$ and checks every shift directly. The second implementation checks every lift.

## 6. Example at order 390

For $(n,k,w)=(390,324,65)$ the scale is two. The 3,388 assignments leave eight projected rows. Restoring the scale gives nine entries of absolute value six and 56 zeroes in each row. Two shifted rows therefore have at least 47 joint zeroes. At each such index the two half-fibers have size three and sum zero, so at most four of the six positions can be occupied. The total is at most $47\cdot4+18\cdot6=296<324$. Thus no pairing works. The verifier also performs the full pair check.

## 7. A short proof for order 803 and weight 36

The raw orbit count here is 4,015,943,616. It is also possible to exclude the case by hand.

Use $C_{803}=C_{11}\times C_{73}$ and write the centered row as an array $X_{ij}$ with $0\le i<11$ and $0\le j<73$. Its sum is six. The orders of $2,3$ modulo 11 are 10 and 5, and modulo 73 they are 9 and 12. The subgroups generated by 2 and 3 therefore both contain the subgroup of order five acting on the first coordinate alone. Indeed one can take powers $2^{18}$ and $3^{12}$, each trivial on the second coordinate and of order five on the first. These actions fix the centered array by Section 3.

In column $j$ the nonzero indices $i$ form two orbits of size five. Thus the column sum $C_j$ is congruent to $X_{0j}$ modulo five. The column sums form the projection of weight 36 at order 73. Since $3^6\equiv-1\pmod{73}$ they are multiples of three by Section 2. They have absolute value at most six. Neither $3$ nor $-3$ is congruent to a ternary entry modulo five, leaving only $0,6,-6$. Sum six and square sum 36 now force just one entry $6$ with all others zero. Consequently row zero of the array contains just one $+1$ and otherwise zeroes. This contradicts the projection at order 11, whose row sums must all be even because $2^5\equiv -1\pmod{11}$.

## 8. Fields in the CSV

| Field | Meaning |
| --- | --- |
| `n`, `k` | Order and actual weight. Gordon's JSON key instead uses the square root of the weight. |
| `w` | Projection order. |
| `conclusion` | `none` or `improper-only`, as defined in Section 1. |
| `argument` | Empty projection list, direct full-order check or parity test. |
| `amplitude`, `scale` | The height bound $h$ on the reduced row and the factor $c$. |
| `subgroup`, `orbits` | Size of $H$ and its number of orbits on residues. |
| `tested` | Count of all sum and square-sum assignments before centering or unit reduction. |
| `survived` | Number satisfying every correlation, with all unit images restored, before centering. |
| `parity_matches` | Number of ordered, relatively aligned pairs with equal parity after centering, prior to fiber tests. Zero for other arguments. |

A zero in `tested` is possible. It means the orbit sizes, height, sum and square sum already contradict one another. Each row records a sufficient projection. Other projections of the same parameters do not count as additional results.

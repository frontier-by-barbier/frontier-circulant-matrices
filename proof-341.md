# Five nonexistence results for circulant weighing matrices of orders 341 and 682

Luis Barbier (FRONTIER) · 17 December 2026 · Preprint

**Abstract.** We classify the integer sequences of length 341 and height at most two with zero periodic autocorrelation at all nonzero shifts and weights 36, 144 or 324. Only weight 144 occurs. Its two classes have a common obstruction to lifting to a ternary sequence of length 682. The proof uses a factorization in the cyclotomic field of conductor 341, a trace bound and reduction at the two ramified primes.

## 1. Statement and projections

We write a vector as an element of the group ring of a cyclic group, with convolution as multiplication. The star reverses indices and $e_0$ is unit mass at zero. A $CW(n,k)$ corresponds to a vector with entries in $\{0,1,-1\}$ satisfying $XX^*=k e_0$. Height means maximum absolute entry. Properness requires that the support be contained in no coset of a proper subgroup.

**Theorem.** No circulant weighing matrix exists for the following five pairs, even without imposing properness.

$$(341,36),\quad (341,144),\quad (682,36),\quad (682,144),\quad (682,324).$$

These parameters have status Open in the snapshot of the La Jolla repository in [1]. They also appear as undecided in the supporting file of [2]. Earlier aggregate computational evidence [3] may overlap these cases. We make no priority claim. The approach extends the separation of factors used for order 91 in [4].

Write $341=11\cdot31$. We study integer vectors $X$ on $C_{341}$ with height at most two and $XX^*=a^2 b^2 e_0$, where

$$(a,b) \in \{(2,3),(4,3),(2,9)\}.$$

We may fix the sum to be $ab$. Use the coordinates $(i,j)=(k\bmod 11,k\bmod 31)$. Denote the row sums by $R$ and the column sums by $C$. Both have weight $a^2 b^2$ since projection commutes with the star.

The entries of $R$ are multiples of $a$. Indeed, modulo 2 the star on $R$ is the power $2^5$ since $2^5 \equiv -1 \pmod{11}$. Thus $R$ is nilpotent modulo 2 and hence zero, since the polynomial $z^{11}-1$ is separable in characteristic 2. Repeat on the quotient when $a=4$. Likewise $3^{15} \equiv -1 \pmod{31}$ gives divisibility of $C$ by $b$, iterating for $b=9$. Put $r=R/a$ and $c=C/b$. Their sums are $b,a$ and their weights are $b^2,a^2$.

---

## 2. Separation at the primitive character

Let $\zeta$ have order 341, $K=\mathbb Q(\zeta)$ and $x=X(\zeta)$. Put $\sigma(\zeta)=\zeta^2$ and $\tau(\zeta)=\zeta^3$. Their subgroups $H,J$ have orders 10 and 30 and intersect trivially. Indeed, the respective orders modulo 11 are 10 and 5, and modulo 31 they are 5 and 30. Modulo 11 we have $3=2^8$, and modulo 31 we have $2=3^{24}$. An equality $2^i=3^j$ therefore gives $i \equiv 8j \pmod{10}$ and $j \equiv 24i \pmod{30}$. Substitution gives $i \equiv 0 \pmod{10}$. Hence the Galois group is $H \times J$.

**Lemma.** After a cyclic translation we have $x=uv$ with algebraic integers $u,v$ fixed by $H,J$ respectively, where $uu^*=a^2$ and $vv^*=b^2$. The star on the field is complex conjugation.

**Proof.** Put $B=a^2\tau(x)/x$ and $D=b^2\sigma(x)/x$. Away from 3 the expression $B=\tau(x)x^*/b^2$ is integral. At 3 the Frobenius $\tau$ fixes every prime above 3, giving valuation zero in the first expression. Likewise $D$ is integral. The automorphisms commute. Thus the common quotient $\sigma(B)/B=\tau(D)/D$ is integral because $BB^*=a^4$ and $DD^*=b^4$ are coprime. In detail, its denominators divide both $a^4$ and $b^4$ after multiplying the respective fractions by the conjugates of their denominators. All conjugates have absolute value one. By Kronecker's theorem this algebraic integer is a root of unity, hence $\pm \zeta^j$ since the conductor is odd.

A translation by $t$ multiplies the quotient by $\zeta^{2t}$, so we may eliminate the exponent since 2 is invertible modulo 341. A minus sign would give $\sigma^5(B)=-B$, impossible modulo a prime above 11. There $\sigma^5$ acts trivially, since 32 is 1 modulo 31, and $BB^*$ is prime to 11.

Now $\tau(x)/x$ lies in $K^H$. Expand $x$ in a rational basis of $K^J$, also a basis of $K$ over $K^H$ since the fixed fields are linearly disjoint. All nonzero coefficients have the same quotient under $\tau$, so their ratios in $K^H$ are fixed by $J$ as well and are rational. This gives $x=qUV$, with $q$ rational and $U,V$ integral and primitive in $K^H,K^J$ respectively. Primitive means not divisible in that ring by a rational prime. We obtain this normalization by clearing denominators in integral bases and dividing out the two contents. Both $UU^*$ and $VV^*$ are rational since their product is rational and the two fields intersect in $\mathbb Q$.

For $p$ outside 2 and 3, valuations of $U$ at the primes above $p$ in $K$ are constant. They are invariant under $H$ and, by the factorization of $x$ as a unit there, also under $J$. Likewise for $V$. With ramification index $e$, primitivity puts both constants in $[0,e)$ and their doubles are multiples of $e$. Their sum is divisible by $e$ since it is the negative valuation of $q$. Hence both vanish or both equal $e/2$.

---

## 3. A trace identity

To finish the lemma, only 11 and 31 ramify. At 11 we have $e=10$. The intersection of inertia with $H$ has order 2, forcing the valuation of $U$ to be even. At 31 we have $e=30$ and inertia intersects $J$ in order 6, forcing the valuation of $V$ to be divisible by 6. Thus neither prime allows $e/2$. Here we use the relative ramification index in a fixed field, given by the order of the inertia subgroup in the fixing group [5].

At 2 all valuations of $V$ are equal by $J$ and Frobenius $\sigma$, hence zero. Similarly at 3 for $U$. The other factor has minimum valuation zero at each such prime by primitivity. Consequently $q$ is a signed product of nonnegative powers of 2 and 3. Assign its powers of 2 to $U$, its powers of 3 to $V$, and its sign to either factor. The resulting norms are positive rational integers supported on 2 and 3 respectively. Their product is $a^2 b^2$, which proves the lemma.

**Period coordinates.** Set $\xi=\zeta^{155}$ and $\rho=\zeta^{187}$. Then $\zeta^k=\xi^i\rho^j$. The 300 products with both indices nonzero span the ring of integers $\mathbb Z[\zeta]$ by the two geometric sums. They form an integral basis by the field degree. The coefficients of $u$ are constant on the 30 orbits of $H$, and those of $v$ on the ten orbits of $J$.

For $u$, group the orbits by their nonzero column class under multiplication by 2. For $v$, group by their nonzero row class under multiplication by 3. There are $g=6$ or $g=2$ groups, each of five coefficients. Write $T_i$ for their group sums, $S$ for the grand total and $D$ for the sum, over groups, of squared differences over unordered pairs within each group. The letter $D$ is now used only for this dispersion.

$$341D+\ell\sum T_i^2-5S^2 =25gh,$$

where $(\ell,h)=(31,a^2)$ for $u$ and $(11,b^2)$ for $v$.

Indeed the trace of $\zeta^k$ is the product over 11 and 31 of the factor $p-1$ if $p$ divides $k$, and $-1$ otherwise. Divide the trace of the squared modulus by the orbit length. For $u$, one index in each orbit agrees with a given row and two agree with a column in the right group. For $v$, one agrees with a given column and six agree with a row in the right group. Agreement in both coordinates occurs precisely on the diagonal. Writing $d$ for the list of coefficients, this yields

$$341\sum d_i^2-f\sum T_i^2-S^2=5gh,$$

with $f=62$ or $66$ respectively. Multiply by five and use $D=5\sum d_i^2-\sum T_i^2$ to obtain the identity.

---

## 4. Every group for the first factor is constant

Use subscripts $u,v$ to distinguish the totals. At 31, setting $\rho=1$ sends each $H$-orbit sum to $-1$, because its row coordinates run through all nonzero residues. Similarly at 11 we set $\xi=1$ for the $J$-orbits. The norm equations define signs by

$$-S_u \equiv a\epsilon \pmod{31},\qquad -S_v \equiv b\eta \pmod{11}.$$

Reducing $x=uv$ with these substitutions and removing the constant by the geometric sum gives the following differences on the nonzero column and row classes.

$$c_j-c_0 \equiv 2\eta T^u_j \pmod{11},\qquad r_i-r_0 \equiv 6\epsilon T^v_i \pmod{31}.$$

Here a group sum at a residue means the sum for its class. For example, modulo 11 work in the quotient by the cyclotomic polynomial of order 31. Each orbit of $u$ contributes two of each column in its class and $v$ reduces to $b\eta$. Cancel $b$ and compare the coefficients of the 30 nonconstant powers. Here the 30 nonconstant powers give a basis even if the reduced polynomial splits, by its degree and the invertibility of its variable. The other congruence is analogous.

As $|c_j| \le 4$ and $|r_i| \le 9$, distinct entries cannot differ by 11 or 31 respectively. Both lists are therefore constant on their classes. Their sums and weights imply $c_0=2$ for $a=2$ and $c_0=4$ or $-1$ for $a=4$. Indeed $c_0$ is congruent to $a$ modulo 5 and lies between $-a$ and $a$. In all cases $|c_j|\le 1$ for $j$ nonzero. If $c_0=a$, the other entries vanish. Otherwise a single nonzero class of magnitude two would already use up 20 units of the weight, exceeding 16.

**Dispersion bound.** Write $Q=\ell\sum T_i^2-5S^2$. Since $\ell=5g+1$, Cauchy's inequality gives $Q\ge \sum T_i^2$. Fixing one coordinate and minimizing over the others also gives $Q\ge \ell T_i^2/6$. The minimum has each remaining coordinate $5T_i/6$. A nonconstant group contributes at least 4 to $D$, since at least four pairs differ within it.

For $a=2$ we have $25ga^2=600$, so every group is constant. For $a=4$ the value is 2,400, so at most one group is nonconstant. In a constant group, $T^u_j=5d$ with $|d|\le 4$ by the second bound. The column congruence is then the equality $d=-\eta(c_j-c_0)$ since both sides have absolute value at most 4.

---

## 5. Excluding the exception and the two even lifts

Suppose an exceptional group remains. Then $a=4$ and $b=3$. For $v$ the right side of the trace identity is 450, so its groups are constant. For each coefficient $d$ in one such group the bound $Q \ge 11 T_i^2/6$ gives $|d|\le 3$. The row congruence becomes the equality $d=-\epsilon(r_i-r_0)$. Thus $S_v=-\epsilon(3-11r_0)$ and comparison at 11 gives $\epsilon=\eta$.

For $u$ set $T'_j=-5\eta(c_j-c_0)$ over the six classes and let $S'$ be the sum of these six numbers. By Section 4 the actual sums and these proposed sums can differ at just one group. There the difference is a multiple of 11 by the column congruence. It is also a multiple of 31, since

$$S'=-\eta(4-31c_0),\qquad S_u \equiv -4\epsilon \pmod{31}.$$

But $|T^u_j|\le 21$ by the bound on $Q$ and $|T'_j|\le 20$. Thus the difference is zero. A nonconstant list of five integers with sum divisible by five has dispersion at least ten, since subtracting its mean leaves at least two nonzero integers. This contradicts $341D\le 2400$.

It follows in every case that $u=\eta c(\rho)$. Indeed, for each fixed nonzero column, summing over the nonzero row powers multiplies its common coefficient by $-1$. The geometric sum in the other coordinate restores the missing constant. Reducing at 31 also gives $\epsilon=\eta$.

**The two cases with an even lift.** Take $a=2$. Then $c=2e_0$ and $u=2\eta$. In particular $x$ is even and is fixed by $\tau$. The column sums and row sums are even as well. In the primitive basis the coefficients of $x$ are

$$X_{ij}-X_{i0}-X_{0j}+X_{00}.$$

Consequently the grid modulo 2 is a sum of row constants and column constants. Its row and column sums vanish there. As both dimensions are odd, the grid is identically zero modulo 2.

The row sums are fixed under multiplication by 3, as are the column sums. Together with the primitive value these sums determine the vector. Indeed a difference with zero primitive value is a sum of row and column constants, and zero margins force it to vanish. Thus $X/2$ is a ternary vector fixed by multiplication by 3. Outside column zero all its orbits have length 30. Inside it their sizes are 1, 5 and 5. Neither 9 nor 81 can be the support size, by reduction modulo 30.

---

## 6. Weight 144 and the obstruction at order 682

Let $a=4$, $b=3$. The argument of Section 5 for $v$ applies and gives $v=\epsilon r(\xi)$. As $\epsilon=\eta$, the product $r\otimes c$ has primitive value $x$ and the required margins. The uniqueness argument shows $X=r\otimes c$. Undoing the translation merely translates the two factors independently.

The case $c_0=4$ violates height two. Thus $c_0=-1$, and the six nonzero classes have values $1,1,-1,0,0,0$ in some order by the sum and weight. The support has size 16. The length-11 factor has sum 3 and weight 9. Again using the two nonzero classes of size five gives either $3e_0$, impossible, or $-2$ at zero with five ones on a class of $\langle 3\rangle$ and zeros elsewhere. In particular every product has an entry of absolute value two. This rules out a ternary row of length 341.

At length 682 write the two layers over $C_2 \times C_{341}$ as $P,Q$. Evaluating the $C_2$ coordinate at the two signs gives $A=P+Q$ and $B=P-Q$. Both rows have height at most two and satisfy the same weight condition. Their sums can be made positive separately without affecting the following tests. They agree in parity at every index and cannot both have absolute value two there. The cases $a=2$ have already been excluded. For weight 144, the odd positions form a rectangle consisting of five rows and 16 columns. Its five row indices uniquely determine the row of the double entries. This row is the average of those five indices modulo 11, because a multiplicative subgroup of order five sums to zero. This argument also applies to the translated cosets. The 16 columns are the projections of the same rectangle. Hence the double entries coincide in all 16 columns for both products, violating the bound $|A_j|+|B_j| \le 2$. This proves the theorem.

**Class count.** The two possible row factors have zero correlation at shift one and hence at all nonzero shifts by multiplication by 3 and reversal. On the column side fix the negative nonzero class $E=\langle 2\rangle$ by multiplication by a unit. Number the classes $3^j E$ for $j=0,\ldots,5$. For the ten possible pairs of positive classes in order

$$12,\ 13,\ 14,\ 15,\ 23,\ 24,\ 25,\ 34,\ 35,\ 45,$$

the correlations at shift one are respectively $0,-1,0,2,0,2,4,3,4,4$. At shift three the first pair has correlation two. For 14 and 23 both remaining tests at shifts three and nine give zero. These three shifts suffice by multiplication by 2 and reversal, since $3^3E=-E$.

---

## 7. Counting and checking the solutions

Both products obtained above are valid, since convolution and reversal factor on the two coordinates. We count up to translations, multiplication of indices by units and a global sign. Use positive sum throughout.

Every normalized product has first moment zero modulo 341. On each coordinate this follows by summing a nontrivial multiplicative subgroup. A translation by $t$ changes the moment by $12t$, so the normalized origin is unique. The margins recover both factors. Once the negative nonzero class is fixed, a column multiplier preserving that class belongs to $E$ and cannot exchange the two pairs of positive classes. Thus there are exactly two affine classes.

The negative nonzero class on the column side can be any of six classes and the row class any of two. There are 12 normalized choices per affine class. Including translations gives $2\cdot12\cdot341=8184$ distinct sequences of sum 12. All sequences of sum $-12$ are their negatives.

The accompanying Python checker uses integer arithmetic to verify the subgroup orders, trace matrices, possible margins, small correlation calculations and support obstruction for the complete product list. The argument for factorization and completeness is the mathematical one in Sections 2 through 6.

## Sources

[1] D. M. Gordon. [La Jolla Circulant Weighing Matrices Repository](https://github.com/dmgordo/circulant-weighing-matrices/tree/27614ed6170fe2138fa05e2a40ddfda6fd782f89). The second index in cwm.json is the square root of the weight.

[2] K. Kumar. [The rows of the La Jolla circulant weighing matrix table marked Open](https://generalised.si/research/circulant-weighing-matrix-table). GSI-R-0025 and its supporting CSV, accessed 17 December 2026.

[3] K. Kumar. [Circulant weighing matrices against the La Jolla tables](https://generalised.si/research/circulant-weighing-matrices). GSI-R-0005, section on uncertified nonexistence among open entries, accessed 17 December 2026.

[4] L. Barbier. [Nonexistence of a circulant weighing matrix of order 182 and weight 144](https://github.com/luixbarbier-ship-it/cw-182-144). Preprint, 17 December 2026.

[5] L. C. Washington. [Introduction to Cyclotomic Fields](https://link.springer.com/book/10.1007/978-1-4612-1934-7). Second edition, Springer, 1997, Chapter 2.

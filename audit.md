# Independent offline check of the projection atlas

Luis Barbier (FRONTIER)

The verifier takes an order $n$, a weight $k=s^2$ and a divisor $w$ from each row of `atlas.csv`. It computes the result and all claimed counts from these three integers. The search executable never receives the expected verdict or any expected count. The Python driver compares its answers with the table.

## Running the check

Keep `atlas.csv`, `audit.py`, `audit.cpp` and `audit.md` together. Python 3.9 or newer and a C++17 compiler suffice. There is no network access and no third-party package is needed. A fresh run builds a temporary executable using a compiler named by the environment variable `CXX`, or a locally available GCC-compatible compiler.

~~~sh
python3 -B audit.py
~~~

A prebuilt executable works as well. Assertions must remain enabled.

~~~sh
c++ -std=c++17 -O3 audit.cpp -o check
python3 -B audit.py --binary ./check
python3 -B audit.py --binary ./check --plain --only 390 324
python3 -B audit.py --binary ./check --record transcript.jsonl
~~~

The default search exploits the unit action and necessary congruences at smaller projection orders. `--plain` disables both reductions and visits every signed budget assignment. An optional transcript is written to a new file, one result per input row. Without the single-case option, success requires agreement on every row. At startup both modes are checked against direct ternary enumeration in eleven small cases. These controls include proper solutions, improper solutions and nonexistence.

## What the two conclusions mean

A circulant weighing matrix is determined by a ternary row $X$ on the cyclic group $C_n$ satisfying $XX^*=k e_0$. Multiplication is cyclic convolution and the star reverses indices. Its support is the set of nonzero entries. A row is improper when its support is contained in a coset of a proper subgroup. For any occupied position $b$, compute

$$
 D=\gcd(n,\{j-b:X_j\ne0\}).
$$

A row is proper exactly when $D=1$. The conclusion `none` rules out every row. The conclusion `improper-only` asserts that rows exist and every one is improper. The second conclusion is obtained only by complete reconstruction at full order or by the two-layer construction with singleton fibers. No database or claim of priority enters either decision.

## Reduction to a shorter integral row

Map the group generator to a generator of $C_w$, where $w\mid n$ and $\gcd(w,s)=1$. The projected row $A$ still satisfies $AA^*=s^2 e_0$, has $|A_i|\le n/w$ and has sum $s$ after a possible sign change.

For a prime $p\mid s$ with $-1\in\langle p\rangle\bmod w$, reduction modulo $p$ identifies the star on this group ring with an iterate of Frobenius. The identity $AA^*=0\bmod p$ therefore makes the reduction of $A$ nilpotent. Since $p\nmid w$, the polynomial $x^w-1$ is separable modulo $p$. The ring has no nonzero nilpotents. Every coefficient is divisible by $p$, so division can be repeated until the entire $p$-part of $s$ is removed.

Let $c$ be the product of the removed prime powers. Put $Y=A/c$ and $t=s/c$. Then $YY^*=t^2e_0$, $\sum_iY_i=t$, and $|Y_i|\le\lfloor n/(wc)\rfloor$. Form the group

$$
 H=\bigcap_{p\mid t}\langle p\rangle\ \subseteq\ (\mathbb Z/w)^\times .
$$

An empty intersection gives the full unit group.

## The common origin and the multiplier property

For $u\in H$, let $\sigma_u$ denote substitution $x\mapsto x^u$. We show that $\sigma_u(Y)Y^*/t^2$ is integral. Fix $p\mid t$ and $a=v_p(t^2)$. In the ring $(\mathbb Z/p^a)[C_w]$, reduction modulo $p$ is a product of fields. Its coordinate idempotents lift uniquely one power of $p$ at a time because the derivative $2e-1$ of $e^2-e$ is invertible at an idempotent. The lifted idempotents are orthogonal and sum to one by uniqueness. The map $\sigma_p$ fixes each one, as its reduction is ordinary Frobenius.

In each factor, an element nonzero modulo $p$ is a unit, since the kernel of reduction is nilpotent and the residue ring is a field. Every nonzero element is consequently a power of $p$ times a unit. The automorphism $\sigma_u$, a power of $\sigma_p$, preserves these orders in every factor. Therefore $YY^*=0\bmod p^a$ implies $\sigma_u(Y)Y^*=0\bmod p^a$. This proves the claimed integrality for every prime divisor of $t$.

The integral quotient $Z=\sigma_u(Y)Y^*/t^2$ satisfies $ZZ^*=e_0$ and has sum 1. Its norm forces $Z=x^b$ for some $b$, and hence $\sigma_u(Y)=x^bY$.

The first moment $M(Y)=\sum_i iY_i\bmod w$ changes by $jt$ under multiplication by $x^j$. There is a unique translation giving moment zero. At that common origin the multiplier identity gives $bt=0\bmod w$. Thus every $u\in H$ fixes the same centered row. The search may enumerate one integer per orbit of $H$.

The distinction between centered and uncentered counts is useful. Write $g=\gcd(w,\{u-1:u\in H\})$. The $H$-fixed translations form a group of order $g$. The moment of every invariant row is fixed by $H$. As multiplication by $t$ is invertible, precisely one of the $g$ translates has moment zero. This argument also applies before the nonzero correlations are tested. Accordingly, the table's uncentered survivor count is $g$ times the number of centered survivors in the transcript.

## Independent finite enumeration

Let $m_i$ be the size of orbit $i$ and let $a_i$ be its common value. The sum and squared norm constraints are equivalent to two nonnegative integer budgets

$$
 \sum_i m_i a_i(a_i+1)/2=t(t+1)/2,\qquad
 \sum_i m_i a_i(a_i-1)/2=t(t-1)/2.
$$

A backwards dynamic program counts suffix assignments for each pair of remaining budgets. At an orbit it tries all allowed coefficients, subtracts their two contributions and keeps every transition with a nonempty completion. Only a chain of forced zero choices can be bypassed. The initial count equals `tested` in the input table. A count beyond the executable's supported range stops the run.

For the optional speedup, group the orbits by the gcd of their positions with $w$. Units act transitively on each such class of residues. This follows by reducing units modulo $w/d$ for a fixed gcd $d$, which is a surjection by prime power decomposition. In the first nonempty class a unit can move an entry of greatest rank $2|a|+[a>0]$ to the first orbit. Earlier classes stay empty. Therefore this restriction retains at least one member of every unit orbit of solutions. All unit images are restored and deduplicated before any pairing test. Taking one unit per coset modulo $H$ suffices because the row is $H$-invariant.

The second reduction tests necessary coefficient congruences. For each intermediate order $1<d<w$ dividing $w$, compress $Y$ to $C_d$. For a chosen orbit $O_i$, take a fiber meeting it and let $b_j$ count the elements of $O_j$ in that fiber. The projected entry $z=\sum_j b_j a_j$ must satisfy three restrictions.

1. Apply the same prime-power divisibility argument as above at order $d$, now with the reduced sum $t$. Its resulting factor divides $z$.
2. The image of $O_i$ has size $|O_i|/b_i$. The fibers over this image have equal intersection sizes by transitivity of $H$. The projected row is constant on the image, so $(|O_i|/b_i)z^2\le t^2$.
3. We must have $z\equiv b_i a_i\pmod{\gcd_{j\ne i} b_j}$. A zero modulus requires equality.

A nonzero value of $a_i$ is discarded only if no such integer $z$ exists. Changing the signs of both $a_i$ and $z$ leaves the test unchanged. This filter preserves the original budget count in the table.

During enumeration the checker also applies a necessary norm identity for an intermediate divisor $d\mid w$, when available. It sums $2Y_iY_j$ over $i<j$ with $i\equiv j\bmod d$. This is the change in squared norm under compression to $C_d$, which must vanish. It then tests all required nonzero correlations. Shifts in the same orbit under $H$ and negation have equal correlation. Every retained row, with the factor $c$ restored, is rechecked by direct summation at every shift.

When no row survives, the projection proves nonexistence. At $w=n$, each surviving row is ternary and its support divisor directly decides properness.

## Two layers for an odd projection order

If $w$ is odd and $2w\mid n$, write $h=n/(2w)$. Compress the original row by both its index modulo $w$ and its parity. Each resulting fiber contains $h$ entries. Let the even and odd sums be $P_i,Q_i$. Evaluation at the two characters of $C_2$ gives $A=P+Q$ and $B=P-Q$, both with autocorrelation $s^2e_0$. A global sign change and a translation by $w$ allow both sums to be positive.

The two centered projections can have different origins. The verifier tries every ordered pair, including equal rows, and every relative cyclic shift. `parity_matches` counts all aligned pairs with equal coordinate parities. The half-fiber sums are then $P_i=(A_i+B_i)/2$ and $Q_i=(A_i-B_i)/2$. Both must have absolute value at most $h$.

A fiber of size $h$ with signed sum $z$ can have between $|z|$ and $h-((h-|z|)\bmod2)$ occupied positions, in steps of two. The verifier adds the lower and upper limits for all fibers and tests the required total $k$. At $h>1$ an unexcluded pair gives an inconclusive outcome, which cannot validate an exclusion claim. At $h=1$ the two layers determine every entry exactly. The checker recomputes every autocorrelation and tests the support divisor of every reconstruction.

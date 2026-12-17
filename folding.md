# Two proper CW(363,81) classes and the remaining eleven weight 81 tests

**Luis Barbier (FRONTIER)** · Computational proof · External review pending

There are exactly two classes of proper $CW(363,81)$ under affine index changes and overall sign. For the existence and inequivalence part, save [cw363.json](cw363.json) and [verify363.py](verify363.py) together and run the latter with Python 3.10+. It tests all cyclic shifts and computes affine representatives directly. Completeness requires the larger calculation below.

This supplements the [projection argument for powers of three](triadic.md). The eleven cases were marked pending in [applications.csv](applications.csv), against the [La Jolla snapshot](https://github.com/dmgordo/circulant-weighing-matrices/blob/27614ed6170fe2138fa05e2a40ddfda6fd782f89/cwm.json) and [comparison data](https://github.com/Generalised-Superintelligence/Circulant-Weighing-Matrices/blob/f77835d8fcf76b713dc121c42c4807c4b11a841f/checks/gsi-r-0025/data/cw_open.csv). Here 81 denotes the actual weight. The JSON keys in the former database use 9. There is no claim of priority or adoption in either data source.

| $n$ | $w$ after removing all factors of 3 | Number of bounded projections | Conclusion |
|---:|---:|---:|---|
| 240 | 80 | 256 | No proper row |
| 363 | 121 | 880 | Two proper classes |
| 480 | 160 | 256 | No proper row |
| 546 | 182 | 384 | No proper row |
| 624 | 208 | 96 | No proper row |
| 720 | 80 | 256 | No proper row |
| 726 | 242 | 2992 | No proper row |
| 780 | 260 | 32 | No proper row |
| 840 | 280 | 0 | No row at all |
| 936 | 104 | 96 | No proper row |
| 960 | 320 | 256 | No proper row |

The table counts all tripling-fixed projections with sum 9, including equivalent ones. The same calculation serves 240 and 720. A statement about proper rows alone leaves imprimitive existence undecided by this test.

## Why the enumeration suffices

Write $n=3^e w$, $3\nmid w$. A proper ternary row has zero off-peak periodic autocorrelation and its support differences generate $C_n$. As shown in the [preceding note](triadic.md), using [Tan's multiplier theorem](https://arxiv.org/abs/1610.01914v4), its normalized top projection $D$ on $C_w$ satisfies
$$
D_{3j}=D_j,\quad |D_j|\le 2,\quad \sum_j D_j=9,\quad DD^*=81\delta_0 .
$$
Here products are cyclic convolutions and star reverses indices. For properness some coefficient must have magnitude two. We generate the full projected set before imposing that last test.

### Derivation of shorter searches

For a divisor $m$ of $w$ let $F_m$ sum coefficients with the same residue modulo $m$. It commutes with star, multiplication and tripling. Each folded row thus has the same sum and autocorrelation equation, and every entry is bounded by $\min(9,2w/m)$. Start at order one with the entry 9.

For a step from $m$ to a multiple $k$ dividing $w$, group the tripling orbits at $k$ by their images at $m$. An orbit of length $L$ above one of length $l$ meets each position in that image exactly $L/l$ times by cyclicity. For an image with value $s$, enumerate precisely the allowed integer orbit values $x_i$ satisfying
$$
\sum_i (L_i/l)x_i=s.
$$
Combine these local lists subject to total squared length $\sum_i L_i x_i^2=81$. The remaining exact correlation test gives all the children. This is exhaustive by induction, even when some intermediate fold solutions have no descendants.

[synthesis.py](synthesis.py) searches the divisor graph and compares the numbers of feasible assignments using these local counts before testing correlations. The program may skip an expensive **route**. It only concludes after one complete derivation reaches the target. An unreachable target raises an error. For $w=80$ the chosen sequence is $1,2,4,20,40,80$. It uses 36,580 assignment checks along that path and 36,613 across all evaluated paths in the primary planner. The earlier unfurled estimate was 130,148,147,052 assignments. These are counts of different search procedures, not a time ratio. See [derivations](fold_plans.json) and [outputs](fold_results.json).

[lift.py](lift.py) works with one representative per unit orbit of parents and restores all unit images of the children. This loses nothing since units modulo $k$ map onto units modulo $m$ by the Chinese remainder theorem. The exact product check packs the coefficients in base $B$, a power of two greater than twice the energy, modulo $B^k-1$. The product with the reverse word encodes all correlations. For the matrix calculation, every difference from the target is bounded by 81 in magnitude by Cauchy–Schwarz. The encoded difference has magnitude below the modulus. Its vanishing implies each coefficient vanishes, by reduction modulo $B$ and division.

### Special step at 121

A specialized join handles the expensive transition $11\to121$. It allows coefficients of magnitude four to cover the intermediate fold for 242 as well. Filtering to height two gives the list for 363. The orbits are represented by
$$
0,\ 11,\ 22,\qquad 1+11j,\quad 2(1+11j)\pmod {121}\qquad(0\le j<11).
$$
All but the first have size five. The lists are disjoint and cover the group, as can be checked by multiplying by 3. Let the first three values be $z,s,t$. The projection to 11 has orbit values $y=z+5(s+t), u,v$, where $u,v$ are the respective sums in the two remaining lists. Thus $y+5(u+v)=9$ and $y^2+5(u^2+v^2)=81$. In particular $|u|,|v|\le3$, since a magnitude four would force the other to vanish and $|y|=1$, incompatible with the sum.

[prime.cpp](prime.cpp) joins lists by these sums and by squared length. It tests a first correlation using a quadratic polynomial in one list with the other fixed, then directly checks the remaining shifts up to reversal. Multiplication by $1+11j$ rotates the two lists together, so one may choose the first list lexicographically minimal among rotations. All unit images are restored. There are 1,014 projected rows at height at most four, 880 at height at most two.

### Second implementation and reconstruction

[second.cpp](second.cpp) generates the orbits by connected components and builds a decision diagram on individual coefficients, remaining squared length and the residual coefficient of the current fold. It checks ordinary integer correlations. It uses no unit reduction except at 121, where only units fixing each parent position are used. A partial word is discarded only if a fully known leading comparison excludes it as a lexicographic maximum. All images are restored. The [alternative routes](routes.txt) often pass through different divisors. We compare sorted row digests at every target and separately at height four for 121.

For $e=1$, enumerate all integral signed companions $A$ of the same convolution norm and congruent to $D$ modulo three. Test the actual rows with CRT layers $(A+2D)/3,(A-D)/3,(A-D)/3$. For $e=2$, properness requires distinct companions congruent to one another modulo nine. None occur in the two relevant searches. The implementations in [chain.py](chain.py) and [independent.py](independent.py) compare signed sets and counts for each representative. The tests are invariant under multiplication of horizontal indices by units.

At $w=121$ this gives 44 normalized proper rows. Since 121 is odd, the tripling-fixed translate is unique. The sign and vertical shift giving top sum 9 are unique as well. Every original row therefore has a normalized representative. Full affine and sign canonicalization on 363 coordinates gives two classes with 22 normalized representatives each. The two examples in the small file are representatives of those classes.

## Reproduction

In a checkout with Python 3.10+ and a C++17 compiler on Linux or WSL run the following from the repository root with assertions enabled.

~~~bash
python3 -I -S -B verify363.py
python3 -I -S -B replay8.py
~~~

[replay8.py](replay8.py) runs the two searches in a temporary directory, including the [primary reconstruction](primary8.py). It uses CXX if set. The optional cached mode is for local transcripts only. No external data or network access is required for the proof.

**Methods.** Luis Barbier (FRONTIER) used OpenAI Codex for derivation, implementation, checks and writing. The two implementations were developed in the same project. The search planner uses a bounded collection of exact transformations and a separately programmed prime-square step. This work has not been formally verified by a proof assistant. Independent review is welcome.

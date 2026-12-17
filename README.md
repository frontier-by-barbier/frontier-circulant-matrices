# Circulant weighing matrices

**Luis Barbier (FRONTIER)** · 17 December 2026 · Preprints, data and reproducible computations · External review pending

A circulant weighing matrix $CW(n,k)$ is determined by a row of $n$ entries from $\{0,1,-1\}$ with squared norm $k$ and zero cyclic autocorrelation at every nonzero shift. A row is proper when its occupied indices lie in no coset of a proper subgroup. Here $k$ is the **weight**, so the catalogue key `CW(341,12)` corresponds to $CW(341,144)$.

## Main results

1. **Five exclusions by a common argument.** [The proof for 341 and 682](CW-341-682.pdf) ([web version](proof-341.md)) excludes $(341,36),(341,144),(682,36),(682,144),(682,324)$, even without properness. The key intermediate classification gives 8,184 positive-sum integral rows of length 341, height at most two and weight 144. Whenever two have matching parity, their sixteen entries of absolute value two coincide in position, preventing a ternary lift.
2. **Eventual periodicity.** [The counting theorem](periodicity.pdf) ([LaTeX source](periodicity.tex)) treats proper $CW(2w,s^2)$ with $s\ge 2$ fixed and $w$ odd and coprime to $s$. Once $2w>2^{s^2-1}$ the number of affine classes and the count allowing alternating signs are periodic in $w$ on the stated domain. The proof gives an effective period and an orbit formula. A separate local argument gives exact counts from the first exponent in fourteen families. For instance there are 27,702 affine classes and 13,941 extended classes at order $254\cdot173^j$ and weight 256 for every $j\ge 1$.
3. **Computational exclusions.** The [atlas](atlas.csv) covers a further 431 distinct parameter pairs across 227 orders. Two implementations agree on all entries. The [method](method.md) includes short hand arguments at orders 390 and 803. The [second derivation](audit.md) gives a finite-ring proof of the multiplier step.
4. **Positive classifications.** The [counts](classes.csv) and [representatives](representatives.csv) cover 73 parameter pairs already known to admit proper matrices. There are 2,622 affine classes, or 1,546 when alternating signs are allowed. The [definitions and proof of completeness](classes.md) specify these equivalences. See also [the worked classification of order 146 and weight 64](note146.md).

The separate [order 182, weight 144 preprint](https://github.com/luixbarbier-ship-it/cw-182-144) is excluded from all counts here.

## How to interpret the atlas

| Conclusion | Cases | What is certified |
| --- | ---: | --- |
| `none` by projection | 354 | No integral projection can satisfy the necessary equations. |
| `none` by parity | 70 | No pair of projected rows passes the fiber tests. |
| `improper-only` | 7 | Matrices exist, and every solution is supported in a proper subgroup coset. |

Together the first two rows give 424 exclusions of every matrix. The [smaller orders](suborders.csv) account for all 574 normalized improper rows in the last row, including their support divisors and affine class counts. In `suborders.csv` each row groups solutions of a single parent parameter pair by the gcd of their support differences with $n$. Dividing positions by this gcd after centering yields a proper row of order `reduced_order`. The parent unit group maps onto the units at that order. Translation and sign have already been normalized.

The atlas spans 47,048,901,149 assignments satisfying the two initial integer budgets. This is the size before reductions. Both searches can avoid whole subtrees by symmetry and necessary congruences. No timing or record claim is based on that number.

## Reproduce the results

Use Python 3.10 or later with assertions enabled. All Python dependencies are in the standard library. The larger checks build temporary C++17 programs with `g++` or a GCC-compatible compiler set in `CXX`. Run from this directory. The checks are offline except for the explicit `--download` option.

**Single-command replay**

~~~sh
python3 -B replay.py
~~~

This checks the file manifest and runs both complete enumerations. Add `--quick` for the Python-only subset or `--local data` to check the pinned sources as well. To run individual checks use the commands below.

**Small checks using only Python**

~~~sh
python3 -B check341.py
python3 -B families.py
python3 -B classify146.py
python3 -B verify.py --case 390 324 --python
~~~

The paper checkers cover the finite computations. The general theorems also require the mathematical arguments in the manuscripts.

**Full checks with a compiler**

~~~sh
python3 -B verify.py --witness
python3 -B audit.py
python3 -B suborders.py
python3 -B classify.py
python3 -B classaudit.py --rows representatives.csv
~~~

The first two commands should agree on 431 cases, with 424 `none` and seven `improper-only`. The fifth separately verifies the class, multiplicity and alternating partner of every published representative. In both atlas programs `--plain` disables the main search reductions. Try a single row first with `verify.py --case 803 36` and `audit.py --only 803 36`.

**Reference data**

~~~sh
python3 -B compare.py --download
~~~

Alternatively, save the two files specified in [sources.json](sources.json) in a directory called `data`. The comparison checks the SHA-256 and Git blob identifiers and verifies the two status fields for the five paper cases and 431 atlas cases. The last two commands also check the source examples for the positive classifications.

~~~sh
python3 -B compare.py --local data
python3 -B classify.py --local data
python3 -B classaudit.py --catalogue data/cwm.json --rows representatives.csv
~~~

[SHA256SUMS](SHA256SUMS) covers the other files in this release. Use `sha256sum -c SHA256SUMS` on a byte-preserving checkout or the source archive.

## Source status and prior work

The 436 distinct paper and atlas pairs have status `Open` in the pinned [La Jolla snapshot maintained by Daniel M. Gordon](https://github.com/dmgordo/circulant-weighing-matrices/tree/27614ed6170fe2138fa05e2a40ddfda6fd782f89) and `undecided` in [Kishan Kumar's GSI-R-0025 CSV](https://github.com/Generalised-Superintelligence/Circulant-Weighing-Matrices/blob/f77835d8fcf76b713dc121c42c4807c4b11a841f/checks/gsi-r-0025/data/cw_open.csv). These are **snapshot comparisons**. The number of previously unresolved cases in the literature is unknown. We make no priority claim.

* Two explicit controls illustrate the distinction. [Arasu, Gordon and Zhang, Proposition 4.2](https://arxiv.org/abs/1908.08447v3) already excludes $CW(132,81)$. [Gordon's introductory note](https://dmgordon.org/circulant-weighing-matrices/) reports a proof for $CW(434,256)$ in his manuscript. Both pairs occur in the atlas.
* [Kumar, GSI-R-0005](https://generalised.si/research/circulant-weighing-matrices) reports aggregate evidence on an earlier table for 2,342 nonexistence cases and 30 improper-only cases. The extent of overlap is unknown. [GSI-R-0025](https://generalised.si/research/circulant-weighing-matrix-table) gives a separate row-level comparison used here. Other overlapping work is possible.
* The multiplier method, the bound on finite supports, orthogonal families and many existence constructions have antecedents. The papers and [method](method.md) identify the results used, in particular the work of [Leung and Schmidt (2011)](https://doi.org/10.1016/j.jcta.2010.10.004) and [Leung and Schmidt (2018)](https://doi.org/10.1016/j.jcta.2017.08.016).
* The La Jolla catalogue data are credited to Daniel M. Gordon under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The comparisons select entries, square the weight parameter, normalize example rows, compute fingerprints and count represented classes. The enumerations generate the representatives from the equations. No endorsement by the catalogue maintainers is implied.

## Methods and attribution

OpenAI Codex assisted FRONTIER with mathematical derivations, programming, separately written computational checks and preparation of the manuscripts. Separate implementations provide internal cross-checks. The manuscripts and computations remain subject to external mathematical review. Corrections with a parameter pair or a reproducible example are welcome.

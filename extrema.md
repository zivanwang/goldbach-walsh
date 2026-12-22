# How far are two prime-pair rows from exact independence?

**Research note · v1.2 · 22 December 2026.** Human-directed research with OpenAI Codex. Unrefereed. [中文导读](zh-v12.md) · [General constructions](critical.md) · [Isolated failures](isolation.md)

Consider **all** words $x$ in $[0,2^b)$ with $p=2x+1$ and $n-p$ prime, where $b=\lfloor\log_2 n\rfloor-2$. Bit 0 is the least significant bit of $x$, and $X_i=(-1)^{\mathrm{bit}_i(x)}$. Give the words arbitrary probabilities, possibly zero. For each nonempty $T$ of at most $t$ positions, the moment is the expectation of $\chi_T=\prod_{i\in T}X_i$.

## 1. A conflict that disappears on every proper projection

The six rows below fail order three. Each admits a common distribution satisfying all 136 moments of orders one and two. Each also meets the following stronger tests.

| $n$ | Words | Bits | Passing subsystems certified |
|---:|---:|---:|---:|
| 262,144 | 1,314 | 16 | 33 |
| 263,372 | 1,276 | 16 | 33 |
| 263,374 | 1,332 | 16 | 33 |
| 268,882 | 1,322 | 16 | 33 |
| 268,904 | 1,306 | 16 | 33 |
| 268,934 | 1,367 | 16 | 33 |

Fix **any** one of the 16 positions $i$. Split the 560 triples into 455 avoiding $i$ and 105 containing $i$. In each row there is a strictly positive law satisfying

* all singles, all pairs and the 455 triples avoiding $i$,
* or all singles, all pairs and the 105 triples containing $i$,
* or all singles and all 560 triples, with no pair constraints.

Each line is a separate feasibility statement. The third is independent of $i$, giving $2\cdot16+1=33$ tests. Yet pairs and triples alone are infeasible, even if all single-bit conditions are removed.

Consequently every projection onto 15 positions passes order three. A strict separator of degree at most three with zero constant coefficient must include both pairs and triples. Its triples must collectively involve all 16 positions, and no one position can belong to every triple in it. The tests imply neither that every individual equation is essential nor that this happens for every failing even integer.

For the older example $n=24{,}476$ with 12 bits, deleting bit 7 still leaves a failure at order two. Deleting any other single bit gives feasibility. Thus there is a unique inclusion-minimal failing coordinate set for order two, consisting of the 11 positions other than bit 7.

**Verification.** [check_subsets.py](check_subsets.py) uses [subsets.json](subsets.json) for seven explicit integer separators, one per row. It verifies a minimum of at least 1 over each entire support. At order two the coefficients are on all nonconstant terms avoiding bit 7. At order three they are on pairs and triples only. In both cases terms are in increasing degree and then lexicographic tuple order. For the $6\cdot33+11=209$ feasible subsystems the script checks [the integer residual criterion](isolation.md) using the stated rows of the character matrix, including the constant. All these positive laws can give every word positive probability.

## 2. Sharp defects for the original two examples

Write $A$ for the matrix of nonconstant characters through order $t$, with words as columns. The defect is the smallest possible worst **absolute sign moment** over all laws on these words,

$$
 \Delta_t=\min_{w\ge0,\ \sum w_j=1}\|Aw\|_\infty.
$$

It is not the probability of missing a representation. A Walsh moment $a$ means the corresponding sign product is positive with probability $(1+a)/2$.

| $n$ | $t$ | Words | Constraints | $\Delta_t$ (rounded) | Positive optimal weights | Tight moments by degree |
|---:|---:|---:|---:|---:|---:|---|
| 24,476 | 2 | 140 | 78 | 0.010142316919302 | 74 | 11, 63 |
| 268,904 | 3 | 1,306 | 696 | 0.0020530880069251 | 672 | 15, 118, 539 |

Both optimal laws are **unique**. The 12-bit defect is $3476721519185/342793618740939$. The 16-bit row has a 203-digit numerator and a 206-digit denominator. Both exact fractions are stored under **ratio** in [extrema.json](extrema.json). The earlier separator for 268,904 gave only the lower bound $1/17111$ by this norm. The sharp value improves that bound by a factor of about 35.

**Proof by matching certificates.** Let $I$ index moments and $J$ index words, with equal cardinalities. Write $M=A[I,J]$ and $\sigma\in\{-1,1\}^{I}$. The checker verifies nonsingularity and constructs integers $h,d>0$, $w>0$ on $J$ and $z$ on $I$ with signs $\sigma$, satisfying

$$
 Mw=h\sigma,\qquad M^\top z=d\mathbf1.
$$

Extend both vectors by zeros. Direct integer evaluation verifies

$$
 |(Aw)_i|<h\quad(i\notin I),\qquad
 (A^\top z)_j>d\quad(j\notin J).
$$

The law $w/\sum w_j$ bounds the optimum above by $h/\sum w_j$. For every probability vector $v$ we have $d\le z^\top Av\le\|z\|_1\|Av\|_\infty$, giving a lower bound $d/\|z\|_1$. The two bounds coincide by computing $z^\top Aw$ in both orders. Equality forces $v$ to vanish off $J$ and to have the prescribed signed moments on $I$. Invertibility makes $v$ unique. The same argument interchanging the roles of the two vectors gives uniqueness of the separator maximizing the minimum on the support at coefficient norm 1.

**Sensitivity.** All 634 unused words at 268,904 can be deleted together without changing the optimum. Removing even one of the 672 used words strictly worsens it, by uniqueness and compactness. All 24 slack equations can likewise be removed together with no change, by retaining the dual bound. Removing any one tight equation strictly improves the optimum. Indeed, for $i\in I$ perturb $w_J$ by $\epsilon M^{-1}(\sigma_i e_i)$ before normalization, with $e_i$ the coordinate vector within $I$. This increases its mass by $\epsilon |z_i|/d$. For sufficiently small positive $\epsilon$ positivity and the strict slack inequalities persist, while all other tight evaluations are unchanged. After normalization the maximum over the remaining moments drops. Improvement need not mean zero defect.

## 3. How to check or reuse the data

~~~sh
python -B check_extrema.py
python -B check_subsets.py
~~~

Run from the repository root with Python 3.10+, NumPy and assertions enabled. [check_extrema.py](check_extrema.py) rebuilds the two prime supports with a sieve and checks them independently by trial division. Word indices **J** are zero-based in increasing $p$. Row indices **I** are zero-based in increasing degree and lexicographic order, excluding the constant. **sign** gives $\sigma$, **w_scale** and **z_scale** give $h,d$.

The checker rounds an approximate inverse to an integer matrix $K$ and verifies $\|MK-2^{22}I\|_1<2^{22}$ with the maximum column-sum norm. This proves nonsingularity. It recovers the integer vectors by numerical proposals with integer residuals, then checks the equations and strict inequalities directly with arbitrary-precision integers. All fixed-width integer products used in the proof have range checks. Failed recovery would be inconclusive. Successful recovery needs no assumption about floating-point accuracy. The function **verify** returns the exact defect and the nonzero integer weight and coefficient dictionaries. Divide the former dictionary by its total to recover probabilities.

All seven rows are finite tests on full primes within the stated first-prime range. None contradicts the order-two question starting at $2^{20}$ or settles a large-integer propagation claim.

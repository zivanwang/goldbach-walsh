# Exact experiments with the two signs

[中文导读](zh-v18.md) · [Full signs](liouville.md) · [Prescribed factors](fixed.md) · [Moving the target](flips.md)

Use Python 3.10+ with NumPy, assertions enabled, in the repository root.

    python check_switches.py
    python sample_switch.py 268904 8 --seed 7
    python sample_switch.py 1048576 8 --seed 7

The [checker](check_switches.py) reads [the integer vectors](switches.json). The [sampler](sample_switch.py) computes its own exact integer weights. The finite certificates concern specific sets. They cannot check the asymptotic claims.

For each $n$ use the largest power of two $X\le n$, $3\le p<X/2$ odd, $q=n-p$, and the $\log_2(X/4)$ bits of $x=(p-1)/2$. An order-$t$ law makes all choices of up to $t$ bits jointly fair using one probability vector. A positive-law check uses [integer residual bounds](check_subsets.py) on a floating proposal or an exact integer solution. A failure certificate gives a polynomial with zero constant Walsh coefficient and strictly positive values on the whole support. A fair law would integrate it to zero. No infeasibility claim is inferred from an unsuccessful numerical search.

## 1. Where the Liouville sign stops helping

Here $p$ must be prime. Partition by $q$ into even $\Omega$, odd $\Omega$ with $q$ composite, and prime. The last two together give the negative Liouville sign. Numbers in parentheses give the order-two result.

| $n$ | Even | Odd composite | Prime | All odd |
|---:|---:|---:|---:|---:|
| 1024 | 39 (fails) | 35 | 22 | 57 (passes) |
| 24476 | 504 (passes) | 383 (passes) | 140 (fails) | 523 (passes) |
| 65536 | 1739 (passes) | 1337 (passes) | 435 (passes) | 1772 (passes) |

The entries without a pass or fail label are counts only. For 1024 the product of bit signs at positions 2, 4 and 6, multiplied by $\lambda(q)$, sums to $-30$ over the 96 first primes. Its log-weighted average is below $-1/(8\cdot37)$ by rational log enclosures. This illustrates [the inverse test](liouville.md) directly. The asymptotic implication has no asserted onset at this size.

For 24476 the two whole signs admit exactly the same fair two-bit law, yet the prime subset fails. This isolates a genuine gap between controlling the sign and selecting a prime. The earlier [two-addition result](parity.md) describes how this last support can be repaired. It does not make the new entries prime pairs.

## 2. Two independent choices on a single equation

Use $P$ for a prime and $S$ for a product with the smaller prime between the powers $1/4$ and $\mathrm e/(3+\mathrm e)$ of that product. The columns give the two types of $(p,q)$ in that order.

| $n$ | $PP$ | $PS$ | $SP$ | $SS$ |
|---:|---:|---:|---:|---:|
| 268904 | 1306 | 1216 | 1200 | 1031 |
| 1048576 | 4239 | 3980 | 3817 | 3573 |

All eight supports admit order two with positive rational probabilities of ratio below 36. On one support form the matrix $V$ of Walsh characters through degree two on the columns, constant row first. Let $G=VV^\top$. The sampler uses fraction-free elimination for $Ga=d e_0$ with $d=\det G$. It checks the equations again over arbitrary-precision integers. The weights $w=V^\top a$ satisfy $Vw=d e_0$ and the code checks them directly as well. Two independent fair choices of type followed by an integer draw from the selected cumulative weights implement the law. The checks concern exact probabilities, regardless of the empirical frequencies in a sample run.

For $S$ with smaller prime $\ell$ and larger prime $r$ the inequalities reduce to $r\le\ell^3$ and $3\log\ell\le\mathrm e\log r$. Rational enclosures from the exponential series and [the log routine](check_chen_constants.py) certify the binary-search comparisons. An unresolved comparison stops the checker.

## 3. Two shifted equations with the same prime

Here $p$ is prime. The ordered columns concern $(n-h-p,n+h-p)$.

| $n$ | $h$ | $PP$ | $PS$ | $SP$ | $SS$ |
|---:|---:|---:|---:|---:|---:|
| 268904 | 2 | 278 | 273 | 275 (fails) | 215 (fails) |
| 268904 | 4 | 358 | 317 | 340 | 278 |
| 1048576 | 2 | 692 | 683 | 649 | 566 |

All unmarked entries here pass order two. The two failures use the vectors named right and both, respectively. Moving the target by just two additional units on either side changes feasibility at the first center.

## 4. Fixing the smaller prime itself

Use the [fixed-center definition](fixed.md) with $p$ prime or a product of distinct primes, all factors at least $n^{1/10}$. Label 1 means $q$ prime. Label $\ell$ means $q=\ell r$ with $r$ prime.

| $n$ | Label 1 | Other labels |
|---:|---:|---|
| 24476 | 422 | 240 at 3 |
| 268904 | 3562 | 973 at 5 |
| 4194304 | 41176 | 11156 at 5 and 7658 at 7 |

All pass order two. At 268904 label 1 also passes order three, while label 5 fails it. With **only prime** $p$, dropping the lower cutoff on $p$, the following labels all pass order two.

| $n$ | Label 1 | Other labels |
|---:|---:|---|
| 268904 | 1306 | 410 at 5 |
| 1048576 | 4239 | 1272 at 5 |
| 4194304 | 13705 | 4096 at 5 and 2749 at 7 |

These particular small primes are finite examples. The fixed-center estimate allows exceptional labels.

## 5. Two bits and a quadratic threshold give very different answers

Fix 24476 in Section 4. Draw label 1 or 3 fairly. Within each label use the supplied positive integers weights1 or weights3 in increasing $p$ order, normalized separately. Both ratios are below 15. On each side all 66 pairs have four exactly equal weighted counts. Any adaptive two-bit strategy therefore gets exactly 50 percent success when it must guess a label.

But $p\equiv2\bmod3$ holds precisely at label 3 on these 662 words. For $z=\sum_{i=0}^{11}(-1)^i x_i$ we have $z\equiv x\bmod3$. Guess label 3 if
$$
 1/4-(z+1)^2>0 .
$$
This tests just $z=-1$, one of the possible values giving that residue. It has no false positives and succeeds with probability $0.79771113\ldots$ under **the very same weights**.

**The least degree for perfect threshold classification is four.** Let $\sigma=1$ on label 3 and $-1$ on label 1. Use Walsh characters in increasing degree then lexicographic order of sets of positions, starting at bit zero.

* For the upper bound the vector quartic gives 794 coefficients for $F$ with $\sigma F\ge9$ on every word.
* For the lower bound construct a different positive law on the 662 words. Its constraint matrix has constant row, then $\sigma\chi_S$ for $0\le |S|\le3$, then the twelve unsigned singletons. The checker certifies all nonconstant rows have mean zero. In particular any cubic $F$ has $\mathbb E\sigma F=0$. A perfect threshold would give a strictly positive mean after choosing its orientation and perturbing the intercept to remove ties on this finite set. This contradicts the certificate.

**Why change the weights?** One can match the two classes through degree three with fair singletons. Matching all triples while keeping **both** classes pairwise fair is impossible. The vector triple acts on the 299 signed rows through degree three followed by the 78 unsigned rows of degrees one and two. It gives pointwise values at least 5. With equal priors and pairwise fairness on each side, only the signed degree-three terms can contribute to its expectation. Their coefficient absolute sum is 22406. Thus for some triple,
$$
 |\mathbb E\sigma\chi_S|\ge5/22406.
$$
This distinguishes matching each other from matching the fair cube, and distinguishes a bounded number of bit queries from low-degree calculations on all the bits.

The other negative vectors even, prime, fixed, right and both use unsigned nonconstant Walsh rows in the same ordering. All sign tests and integer residual checks are reproducible locally.

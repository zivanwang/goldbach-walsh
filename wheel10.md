# When two or three residue tests cooperate

**Finite research note · v1.15 · 23 December 2026.** Human-directed work developed with OpenAI Codex. Unrefereed. [中文导读](zh-v115.md) · [General criterion](joint-criterion.md) · [Alternating bits](alternating.md)

Throughout $x=0,\ldots,1023$, $p=2x+1$, $q=n-p$ and $n$ is even in $[4096,8192)$. We use every odd first label below 2048 in this fixed window. A fair law makes the ten bits of $x$ pairwise uniform. With $z_i=(-1)^{x_i}$ this means 10 single and 45 distinct pair products have expectation zero under one law. Zero weights are allowed.

The first experiment uses all genuine pairs in this window, with no bit filter. The second deliberately uses a band and tries one additional point. The distinction between a unit test and a test for **proper** divisibility matters for small primes.

## 1. Full window, no band

Start with labels $p>1$ and require neither summand to have a **proper** prime divisor among $11,13,\ldots,89$, taking primes only. Keep this background throughout. For $D\mid105$, also exclude proper divisibility on either side by every prime dividing $D$. A tested prime is allowed as a summand itself. With all three extra tests this is exactly the full prime row, by trial division since $\sqrt{8191}<91$.

Call $D$ a minimal failure when the resulting set fails fairness and every proper divisor of $D$ passes. As $D$ increases under divisibility, candidate sets shrink. The list of minimal failures fully determines all eight answers.

| Entire list of minimal failures | Number of centers |
|---|---:|
| None, even the full prime row passes | 400 |
| 3 alone | 135 |
| 15 alone | 148 |
| 21 alone | 55 |
| 15 and 21 | 1,009 |
| 105 alone | 301 |

Thus **301 centers pass every two-test relaxation and fail on the genuine row**. One is 4,862, coprime to 105. For every center in the window dropping the test at 3 suffices for a pass, even with all other tested primes retained. A relaxed pass may use composite summands.

By contrast, omit the background and keep every word with $\gcd(pq,105)=1$, including $p=1$ when it meets this rule. All 105 center residues then admit fairness. This is a separate unit-residue observation. Describing the 301 failures as an effect of the three congruences in isolation would lose the background assumption.

### The exceptional genuine row at 7,840

Of the 400 passing prime rows, 399 have $3\mid n$. Among the 1,365 centers with $3\nmid n$, exactly **7,840** passes.

It has 78 genuine labels. Set aside 1571, 1787 and the following set $B$ of 22 first primes.
$$
\begin{aligned}
 B=\{&17,23,83,137,293,317,509,593,653,821,839,857,\\
 &881,1013,1061,1103,1259,1511,1709,1913,2027,2039\}.
\end{aligned}
$$
Let $C$ be the remaining 54. A subset supports a fair law exactly when it contains **all of $C$**, together with either 1571 or both 1787 and some element of $B$.

In fact all laws form a 22-dimensional simplex. The [integer data](pivot7840.json) give strictly positive weights on $C\cup\{1571\}$ and on each $C\cup\{1787,p\}$ with $p\in B$. Use ascending order on $C$, then the additional labels in the indicated order, and normalize each list. The 23 laws are affinely independent since each has a private coordinate in $\{1571\}\cup B$. The constant and 55 moment rows have rank 56 on these 78 labels, checked by elimination modulo 1009. Hence the affine space has dimension 22 and the given laws span it. In any feasible affine combination, each private coordinate forces its coefficient nonnegative. This proves the simplex and the subset criterion.

One mass is forced by a short calculation. Put $A=\sum_{i=0}^9(-1)^i z_i$. Then $p\equiv1-A\bmod3$. At this center $p$ must be 2 modulo 3, since neither summand can be 3 on the actual list. Thus $A$ can only be $-10,-4,2,8$. On this row $-10$ is absent and only $p=1367$ has $A=8$. A fair law has $\mathbb E A=0$ and $\mathbb E A^2=10$. Averaging $(A+4)(A-2)$ gives
$$
 72\,\Pr(p=1367)=10-8=2.
$$
Every fair law therefore assigns **exactly $1/36$** to $1367+6473=7840$.

## 2. One-point repairs under a unit sieve

Now take $S=1+\sum z_i$. Allow the old labels with $|S|\le3$ and $\gcd(pq,D)=1$, with **no background** and no special exemption for small prime summands. For the added point take $|S|\in\{7,9,11\}$, precisely the levels that work in the unfiltered [band theorem](single-band.md). Restrict the new label to $\gcd(pq,105)=1$ even when testing smaller $D$. Thus the following losses all arise from removing **other** points.

There are 1,344 pairs of a center residue $n\bmod105$ and an eligible new label. For each pair list all minimal failures.

| Minimal products | Cases | Minimal products | Cases |
|---|---:|---|---:|
| None | 173 | 3 | 381 |
| 7 | 28 | 15 | 239 |
| 21 | 22 | 105 | 7 |
| 3 and 7 | 112 | 3 and 35 | 131 |
| 7 and 15 | 84 | 15 and 21 | 36 |
| 15 and 35 | 13 | 21 and 35 | 22 |
| 15, 21 and 35 | 96 | | |

Exactly seven inputs fail for the first time at the full product. For residue 75 the new labels are 67, 73, 521, 577, 2039. For residue 90 they are 73 and 577. The [checker](check_joint.py) obtains the table using 1,180 distinct certificates, sharing proofs across center residues and using monotonicity.

### Separate roles of 5 and 7

With these unflipped signs there is no minimal failure 5 among the 1,344 eligible inputs. A simple change makes 5 active. For $n=4122$, $p=11$, first reverse the signs at bit positions 2 and 3, counted from zero. This is the mask 12. With the altered band the candidate works before congruence filtering but fails for 5 alone. With the original mask, $n=6900$, $p=37$ fails for 7 alone. Both displayed additions are genuine prime labels.

For the **unflipped** band at 4122, the very same $11+4111$ works with each single test and fails with **any two**. This says which points may be used in the enlarged-support model. The full prime row at 4122, with no band, has minimal failure 105 in the first experiment.

### Why covering all patterns can still be insufficient

At level $c=7$ orient all 11 signs, including the anchor, to positive sum. Global sign reversal preserves edge products. Let $E$ be the two negative positions of the candidate and $U$ the sum on $E$. Fairness forces $\mathbb E S^2=11$, so candidate mass is at least $1/20$. The polynomial $U^2-2SU/3$ is nonnegative on old points, equals $40/3$ on the candidate and has required expectation $2/3$. Thus mass is exactly $1/20$ and old points have $S=3$ and $U=0$ or 2.

The negative signs on an old point give a four-element subset of the 11 vertices that cannot contain both of $E$. Give the candidate 3 units out of 60 and spread 57 units over these four-element blocks. The required total weight covering each edge is

| Number of its endpoints in $E$ | Demand |
|---|---:|
| 0 | 7 |
| 1 | 5 |
| 2 | 0 |

To derive the demands, write $s_i$ for the candidate sign at a vertex. Fairness gives $\mathbb E(Sy_i)=1$ and the old weighted sign sum is $20-7s_i$. The old weighted product on an edge is $-3s_i s_j$. Expand $(1-y_i)(1-y_j)/4$. Conversely the edge totals determine vertex totals by summing incident demands and dividing by three. Substitution recovers every required correlation, so the block formulation is exact.

For $4122$ with candidate 11 and unflipped signs, each positively demanded edge lies in many allowed blocks. The certificate assigns integer prices to the 55 edges so every allowed block has nonnegative total price. Yet the demand vector has negative price.

| Product | Available blocks | Least count per required edge | Total price of demand |
|---:|---:|---:|---:|
| 15 | 130 | 8 | $-17$ |
| 21 | 152 | 9 | $-36$ |
| 35 | 139 | 7 | $-24$ |

The prices in [special10.json](special10.json) are in lexicographic edge order, anchor first. Each row uses its own prices. Block counts refer to the old support passing the given unit tests.

## 3. What changes on the actual primes at 6,900?

At this center all five special additions for residue 75 are genuine. On the 303 old words satisfying the band and the 105-unit test, each fails individually and **all ten pairs succeed**. On the genuine row the answer changes.

| Absolute sum | 1 | 3 | 5 | 7 | 9 | 11 |
|---|---:|---:|---:|---:|---:|---:|
| Genuine pairs | 51 | 44 | 26 | 10 | 1 | 0 |

Take all 95 genuine old words. Adding **all eleven** genuine points from levels 7 and 9 still fails. Adding the 26 points of level 5 without the higher levels succeeds. Each level-5 point is individually useless even on the unfiltered old band. Thus ranking points solely by how well each does on its own can discard an entire necessary level.

## 4. Verification

Use Python 3.10+ with assertions enabled and NumPy. Keep the files together.

~~~sh
python -B check_window10.py
python -B check_joint.py
~~~

[check_window10.py](check_window10.py) reconstructs all prime flags and verifies the minimal failure lists in [centers10.json](centers10.json), in ascending order of the even centers. By nesting it suffices to check every minimal failure and maximal success. A negative certificate is an integer linear combination of the 55 nonconstant moments strictly positive on every allowed word. Positive certificates are either direct integer weights or an integer residual test. The latter uses the [window method](window12.md) with 56 rows. Numerical iteration only proposes candidates. [exceptions10.json](exceptions10.json) contains direct certificates for 162 difficult cases, including boundary optima. The rank and simplex check also uses [pivot7840.json](pivot7840.json).

[check_joint.py](check_joint.py) checks [sieve10.json](sieve10.json), keyed by product, center residue at that product and first label. Each positive record lists zero-based column indices and integer weights, normalized by their sum. The old columns are in ascending label order and the candidate is last. A negative record gives the 55 integer coefficients. It expands each certificate by divisibility and checks there are no gaps or contradictions. It also checks the block prices, the flipped signs, the actual prime labels and the two different tests at 6900 using [special10.json](special10.json). No optimization package is required for either verifier.

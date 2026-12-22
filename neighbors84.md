# What can be transferred to 570,570?

**Finite research note · v1.14 · 23 December 2026.** Human-directed work developed with OpenAI Codex. Unrefereed. [中文导读](zh-v114.md) · [The unrestricted band theorem](single-band.md) · [The arithmetic obstruction](modulo-three.md)

The complete row at 570,570 already admits pairwise uniformity. We ask about a deliberately restricted part of that row, and about which points can be added back. The distinction matters. There is no claim here of a failure on the complete row, or of a solution to a general Goldbach problem.

## 1. One old set and three different sources of points

Take $n=570570$, $0\le x<2^{17}$, $p=2x+1$ and $q=n-p$. The complete row $R$ consists of the 9,570 words for which both numbers are prime. Use an anchor $+1$ and the 17 signs $y_i=(-1)^{x_i}$ with the signs at positions 5, 6, 9 reversed. Number from the low end starting at zero. Write $S$ for the sum including the anchor. The old set is

$$
 A=R\cap\{|S|\le4\}.
$$

It contains 7,294 words, with 2,536 on the boundary. As in [the earlier experiment](bands.md), the 153 nonconstant first and second moments cannot all vanish there. Every single omission permits a solution.

For an arbitrary candidate word, call it useful if it alone can be added to $A$ to obtain pairwise uniformity. We compare genuine points of $R$, points obtained by scaling a different prime row, and points supported by symmetric neighbors.

## 2. An exact classification on the whole cube

Write $Q=1+\sum_{i=0}^{16}(-1)^i(-1)^{x_i}=a-b$, where $a,b$ are sums of the $y$ signs in the two groups with coefficients $+1,-1$ in $Q$. The anchor belongs to the first group. The second consists of positions $1,3,6,7,11,13,15$. The group sizes are 11 and 7, and $S=a+b$. A simultaneous reversal of all signs changes the signs of both sums. In the anchored convention $a=11$ means that all first-group signs are positive.

**Result.** For any of the 131,072 words the criterion is precisely
$$
 |S|\ge8 \quad\text{and}\quad (a,b)\ne(11,-3).
$$
There are 12,595 useful words. Each admits the optimal added mass $2/(S^2-16)$ with all old mass on the genuine boundary. In particular the same classification holds if the available old words are all words in the band with $3\nmid p$.

**Lower bounds and failures.** The [individual theorem](single-band.md) excludes $|S|<8$ even on the full band. There are 12,616 words with $|S|\ge8$. Of these, 21 have $(a,b)=(11,-3)$, one per pair of positive positions in the second group. They fail by [the modulus-three argument](modulo-three.md) applied to the old set. Indeed $3\mid n$ and $n-3$ is composite, so every member of $R$ has $3\nmid p$. All 21 candidate labels themselves pass that divisibility test.

**Attainment.** For each other candidate the checker certifies a separate strictly positive law on the same 2,536 old boundary points with the prescribed conditional moments in Section 6. This proves sufficiency simultaneously for the two choices of old set. The lower bound on mass follows already from $\mathbb E S^2=18$.

## 3. Two failures that work together

Restrict the **new** point to genuine members of $R$. There are 1,033 such candidates with $|S|\ge8$. Exactly two are lost, with first primes **17749 and 87253**. Both have $S=8$. In particular 1,031 genuine labels are useful on their own.

* Add both exceptional labels with mass $1/48$ each. With the remaining $23/24$ on the 2,536 genuine boundary points there is an exact pairwise uniform law. This follows from the first certificate of [check_cross_row.py](check_cross_row.py). The total added mass $1/24$ is optimal by the second moment of $S$. Neither works alone.
* Alternatively, keep just one of the two exceptional labels and restore some excluded old points inside $|S|\le4$. The [quadratic bound](modulo-three.md) requires mass at least $1/8$ on points with $3\mid p$. We attain this using the **same three** scaled prime pairs for either choice.

| Genuine decomposition at 190,190 | After multiplying both summands by 3 |
|---|---|
| $9109+181081$ | $27327+543243$ |
| $32173+158017$ | $96519+474051$ |
| $76243+113947$ | $228729+341841$ |

Each of the three scaled pairs has mass $1/24$. The chosen exceptional label has mass $1/24$ as well. The remaining $20/24$ is assigned to 1,998 or 2,050 genuine old boundary points according to the choice. The scaled pairs sum to 570,570 and **both summands are composite**. Their role is to measure exactly what is lost to the residue restriction.

Three is minimal for this second repair. For a fixed sign vector $z$ of length 18, pairwise uniformity gives $\mathbb E (z\cdot y)^2=18$. At the atom $y=z$ the square is 324, hence any atom has mass at most $1/18$. Two atoms cannot supply $1/8$. There are also 65 scaled boundary pairs lying simultaneously at the negative minimum of the two quadratic tests. Assigning the $1/8$ uniformly over all 65 works for either exceptional label. The checker certifies both versions.

## 4. Statistical information cannot enforce a prime complement

Among the 9,570 genuine words there is an exact three-wise uniform law on the 8,539 individually unsuccessful words. There is a four-wise uniform law on all 9,570 words. Every such four-wise law must give positive probability to useful points by Section 5.

Define a second supply $D_H$ with the same word range. Require $p$ prime, $q$ composite, and $q-h,q+h$ both prime for some positive even $h\le H$ that may depend on $p$. Thus every point of $D_H$ has two genuine witnesses at other targets and **none at this target**. These are the secondary supports of the [symmetric experiment](radii.md) in this window through radius 84. The condition on the number of prime factors is automatic on this enumerated list.

| Support | Size | Order-four test |
|---|---:|---|
| $D_{82}$ | 6,170 | Strict separating polynomial |
| $D_{84}$ | 6,632 | Exact positive law |

The supports increase with $H$, so **84 is the exact first radius** for this question. At radius 84 the counts by number of prime factors of $q$, with multiplicity 2, 3, 4, are 5,432, 1,171, 29. Of the 6,632 points, 701 are individually useful for the enlarged-support problem.

Consequently the two disjoint populations $R$ and $D_{84}$ can have **identical moments through order four**, all nonconstant ones zero. Exact low-order moments and symmetric witnesses alone do not let us infer that the point extracted from the second population has a prime complement at the center. This is a limitation on that inference. It does not preclude a proof using more arithmetic information.

## 5. Forcing a useful point

Globally orient the signs to make $a>0$. In these coordinates use the exceptional class $(11,-3)$, since its simultaneous negative is impossible before reorientation with the anchor positive. With the vector
$$
 v=(1,a^2,ab,b^2,a^4,a^3b,a^2b^2,ab^3,b^4)
$$
the exact expectation under any four-wise uniform law is
$$
 m=(1,11,0,7,341,0,77,0,133).
$$
Every entry uses only even products of at most four signs after removing repetitions. Thus the values follow from independent signs. Let $u$ denote the useful-point indicator of Section 2.

| Allowed population of the second law | Lower bound for $\mathbb E u$ | Status |
|---|---:|---|
| Full cube | $301/100656$ | Sharp |
| All words with $3\nmid p$ | $709/203904$ | Sharp |
| Complete genuine row $R$ | $3269/578496$ | Lower bound |
| Displaced supply $D_{84}$ | $709/69552$ | Lower bound |

Function bounds in [check_congruence.py](check_congruence.py) gives integer vectors $y$ and positive denominators $D$. It checks $y\cdot v\le D u$ for every occurring group pair. Averaging gives the displayed lower bounds $y\cdot m/D$. For the first two rows there are also matching integer mixtures on nine group pairs. Fill both groups uniformly and independently conditional on their sums, then orient the anchor. This is allowed on those two populations. The moments of $a,b$ ensure all even products through degree four have their uniform averages by expansion within each group. After anchoring these include every required product. The two actual prime-based populations do not have the full group symmetry.

## 6. Reproduction and exact acceptance

Use Python 3.10+, NumPy and assertions enabled. Keep the scripts together with [check_graph.py](check_graph.py).

~~~sh
python -B check_congruence.py
python -B check_cross_row.py
~~~

The first runs the full cube, the moment bounds and the two four-wise laws. The **--row** option limits the individual successful constructions to genuine candidates. The second independently verifies the two-label and scaled-pair constructions.

Each success uses a matrix $V$ of distinct character rows including 1. For a requested conditional target $q/e$ with constant coordinate one, $e>0$, and $m$ columns, the checker seeks positive weights $W$ scaled to sum $mH$ with $H=2^{30}$. Put $G=VV^\top$, choose an integer approximate inverse $T$ scaled by $H$ and compute
$$
 r=eVW-mHq,\quad \rho=\|GT-HI\|_1,\quad K=\|T\|_1 .
$$
The matrix norm is the maximum absolute column sum. The tests are $\rho<H$ and $e(H-\rho)\min W>K\|r\|_1$. By the geometric series these imply $\|G^{-1}\|_1\le K/(H-\rho)$. Thus
$$
 \frac{W-V^\top G^{-1}r/e}{mH}
$$
is a strictly positive exact rational law with the requested moments. Numerical iteration proposes weights. The acceptance inequalities use integers with bounds checked before fixed-width arithmetic. For the large matrices, the bitwise exclusive-or of character indices gives the product character. A Walsh transform therefore builds the Gram entries and the residual without storing every column. A negative result checks a zero-constant integer polynomial strictly positive on every allowed word.

For a single candidate of level $c$, the conditional target on the old points has nonconstant entries $-2\chi(z)/(c^2-18)$. We omit the last pair because the identity $S^2=16$ on the boundary determines it, and the target has this same relation. For the mixed certificates the target is the negative of the added weighted moments divided by the old mass. The scaled examples restrict the genuine old points further to $g=2$ for the corresponding form in [Section 4](modulo-three.md). The checker verifies the one or two affine identities on the old columns and on the target, and verifies the omitted coefficient matrix is nonsingular. This restores every omitted equation.

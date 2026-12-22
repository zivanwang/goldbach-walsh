# What failure on the true primes would predict

**Research draft · v1.7 · 22 December 2026.** Human-directed work with OpenAI Codex. Unrefereed. [中文导读](zh-v17.md) · [Prime and two-factor argument](chen.md) · [Finite checker](check_two_repairs.py)

## 1. Why more partitions alone do not help

In [the four-count identity](panels.md) for disjoint groups $I,J$, the gap is

$$
 C_{IJ}C_{JI}-C_{II}C_{JJ}=d_I C_{JJ}+d_J C_{II}+d_I d_J,
$$

where $d_I,d_J$ count central hits. If a negative region has no hit, **all** gaps in all its partitions vanish for the same algebraic reason. Multiplying probabilities of the separate equalities would be unjustified. Even perfect knowledge that there are many dense groups does not change this identity.

We therefore ask what failure predicts about an additional population defined by arithmetic. Use the true prime words $G$ and the narrower two-factor extension $B_*$ of [the main note](chen.md). Each added word has

$$
 n=p+lr,\quad p,l,r\ {\rm prime},\qquad n^{1/10}\le l<r,\quad l^{25}\le r^{23}.
$$

The general statements below depend on the proposed comparison on squares and the earlier [transfer argument](transfer.md). The finite section can be checked independently.

## 2. A failure requires a very strong preference for composites

Write $x=(p-1)/2$ and let $g$ be a real polynomial in the bit signs of $x$. Define the **prime share**

$$
 R_n(g)=\frac{\sum_{x\in G}g(x)^2}{\sum_{x\in B_*}g(x)^2}.
$$

Take only positive denominators. Equivalently, with $\lambda(q)=(-1)^{\Omega(q)}$ where $\Omega$ counts prime factors with multiplicity, the average of $\lambda(n-p)$ on $B_*$ weighted by $g^2$ is $1-2R_n(g)$. This exact identity uses the two possible factor counts on $B_*$. A four-factor allowance would also put products of three primes on the prime side of the sign test.

**Fixed-order implication.** For each fixed $t\ge1$ and $0<\eta<1$, some finite degree $d=d(t,\eta)$ works as follows for every sufficiently large even $n$. If $G$ fails order $t$, then some nonzero polynomial $g$ of degree at most $d$ satisfies $R_n(g)<\eta$. The number of bits and the coefficients can depend on $n$. We have no useful numerical upper bound on the degree.

**Proof.** Otherwise choose increasing failures $n_j$ with $R_{n_j}(g)\ge\eta$ throughout degrees at most $j$, wherever defined. A zero denominator gives both sums zero. For each fixed degree and all sufficiently large $j$ we would have, with $\mu_E$ and $U$ as in [the main note](chen.md),

$$
 0.006\eta\,U g^2 \le \mu_G g^2\le (5/3)\,U g^2 .
$$

The same constants hold at every fixed degree. Apply the transfer proposition to the positive and negative parts of any degree-$t$ polynomial $f$ with $Uf=0$, $Uf^2=1$. Both integrals under $\mu_G$ are bounded below by $0.006\eta\,3^{-t}/2-o(1)$, using $U|f|\ge3^{-t}$. But any nonempty failing row has a separating $f$ strictly positive on $G$, by separation of the origin from its Walsh moment vectors. An empty row contradicts the constant test. This proves the implication.

For any fixed $\eta$, a failure therefore implies a square-weighted parity average above $1-2\eta$, even as the bit dimension grows. Choosing a smaller $\eta$ may increase the required degree. This does not say every individual coefficient sees that preference.

### Where must the extra words lie?

Every normalized separator $f$ as above satisfies, on a large failing row,

$$
 \frac{|\{x\in B_*: f(x)<-3^{-t}/6\}|}{|B_*|}
 > 10^{-6}9^{-t}.
$$

Indeed $U(-f-3^{-t}/6)_+\ge3^{-t}/3$, so transfer gives a lower bound $0.006\cdot3^{-t}/3-o(1)$ under $\mu_{B_*}$. Cauchy–Schwarz bounds its square above by the mass of the displayed set times $\mu_{B_*}f^2$. Both the latter integral and the total mass are at most $5/3$. The limiting fraction is at least $(0.006/5)^2 9^{-t}>10^{-6}9^{-t}$. All these words have the specified two-factor complement. If $G$ is empty any normalized mean-zero $f$ can be used.

## 3. An equivalence with bounded probability weights

Consider any unbounded family of even targets. The following statements are equivalent, using the same comparison on $B_*$.

1. There is a fixed $\eta>0$ such that for every fixed degree $d$, at all sufficiently large targets in the family, every polynomial through degree $d$ with positive denominator has $R_n(g)\ge\eta$.
2. There is a fixed $K$ such that for every fixed order $t$, at all sufficiently large targets in the family, $G$ has an order-$t$ law with every individual weight at most $K/|B_*|$.

The constants are independent of degree or order. The starting target may depend on it. For $1\Rightarrow2$, the preceding square comparison and the bounded multiplier proof in [Section 6](chen.md) work with lower constant $0.006\eta$, no deletions, and upper multiplier $2/(0.006\eta)$. Use $|B_*|\le(5/3)\mathcal M$. Conversely, use an order-$2d$ law in statement 2. It gives

$$
 U g^2=\sum_{x\in G}w_xg(x)^2
 \le \frac K{|B_*|}\sum_{x\in G}g(x)^2.
$$

Combine with $|B_*|\ge0.006\mathcal M$ and $\sum_{x\in B_*}g(x)^2\le(5/3)\mathcal M U g^2$. This gives statement 1 with $\eta=0.006/((5/3)K)$.

Even the constant polynomial in statement 1 asks for a uniform lower bound on genuine prime-pair counts. No proof of this new input is claimed.

## 4. Exactly two additions at 24,476

This section is finite and unconditional. Keep all odd primes $p<8192$ and use the twelve bits of $x=(p-1)/2$. There are 140 true pairs. How many extra words, with $p$ still prime but $n-p$ composite, are needed to make order two feasible?

**Exactly two.** A single addition cannot work even with unrestricted composite complement. The following two additions already suffice, both in $B_*$.

$$
 24476=269+3\cdot8069=3907+67\cdot307.
$$

* **Exclusion.** [69 integer coefficient vectors](singletons.json) give mean-zero quadratic Walsh polynomials, each strictly positive on every true word. For each of the 887 possible additional words at least one of these polynomials is strictly positive on it too. A law on that extension would have positive integral for a polynomial required to have integral zero. Coefficients are ordered by degree one then two, and lexicographically by increasing tuples of bit positions starting at zero.
* **Existence.** [142 positive integers](two-weights.json) give unnormalized probabilities in increasing word order on the 140 true words and the two displayed additions. All 78 nonconstant moments through degree two sum to zero exactly. The two extra words together use strictly less than $1/20$ of the probability.

We used numerical searches to suggest separators and positive weights. For the latter, round a positive approximate vector at large scale and solve the remaining moment equations by rational correction in the row space of the sign matrix. The checker only uses the resulting integers. This minimizes the **number** of additions. The earlier [minimum composite mass](repair.md) optimizes a different quantity.

At 268,904 the fixed cubic in [the previous data](diagonal.json) is strictly positive on all 1,306 true words. Among 2,426 additional words satisfying the narrower rule, exactly 1,234 are negative. This is an observed property of one witness. No minimal addition count is claimed for this target.

~~~sh
python -B check_two_repairs.py
python -B check_chen_constants.py
~~~

Use Python 3.10+ with assertions enabled. Both programs use only the standard library. The old example at 24,476 is below the starting point of the official order-two question. The example at 268,904 concerns order three.

## 5. Testing the proposed direction at small degrees

Define $r_d(n)=\min_{\deg g\le d} R_n(g)$ over positive denominators. These are **strict rational bounds** at finite centers.

| Target | $d$ | Size of $G$ | Size of $B_*$ | Bounds on $1000r_d(n)$ | Order $d$ on $G$ |
|---:|---:|---:|---:|---:|:---|
| 16,916 | 2 | 136 | 456 | (21, 22) | pass |
| 19,898 | 2 | 136 | 452 | (28, 29) | fail |
| 20,432 | 2 | 136 | 452 | (23, 24) | pass |
| 24,476 | 2 | 140 | 460 | (22, 23) | fail |
| 24,478 | 2 | 144 | 447 | (28, 29) | pass |
| 268,902 | 3 | 2,662 | 7,459 | (100, 101) | pass |
| 268,904 | 3 | 1,306 | 3,732 | (32, 33) | fail |
| 268,906 | 3 | 1,595 | 4,050 | (54, 55) | pass |

The last three look consistent with a low prime share signaling failure. But 19,898 and 20,432 have identical support sizes in **both** columns, and the failing row has the higher minimum prime share. In the other direction 24,476 fails with a lower score than the passing 24,478. This rules out either monotone threshold on the degree-two score alone for these finite examples. The targets were selected for comparison. They are not a frequency sample. Section 2 allows the test degree to be larger than the desired order and concerns sufficiently large centers.

### Checking the enclosures

Let $A,H$ be Gram matrices of the Walsh basis through degree $d$ on $G,B_*$ respectively, including the constant. Their entries are signed integer counts. For the lower endpoint $j$ in the table, use a rounded inverse Cholesky factor as a candidate integer matrix $W$. Verify that $W(1000A-jH)W^\top$ is symmetric and strictly diagonally dominant with positive diagonal. This implies positive definiteness and forces $W$ invertible, proving the lower bound. For the upper endpoint verify a single integer vector with $1000 z^\top A z<(j+1)z^\top H z$ and positive denominator.

[check_prime_share.py](check_prime_share.py) runs these tests with NumPy, checks the fixed-width bounds before matrix products and uses arbitrary precision for the potentially large sums. It also checks [the additional word-law certificates](share-laws.json). For the failing 19,898 the entries are separator coefficients in the same order as Section 4. For the other three keys they are positive integer masses on true words in increasing order. The three order-three verdicts were [certified earlier](diagonal.md).

~~~sh
python -B check_prime_share.py
~~~

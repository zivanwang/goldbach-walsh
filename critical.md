# When every moment equation is indispensable

**Research note · v1.2 · 22 December 2026.** Human-directed work with OpenAI Codex. Unrefereed. No priority claim. [中文导读](zh-v12.md) · [Experiments on unfiltered prime pairs](extrema.md)

There are 377 nonconstant Walsh moments of orders one through three on 13 bits. We give a set of words on which **every 376 of them can vanish together**, but all 377 cannot. Its optimal worst absolute moment is exactly $1/559$. We prove an infinite family, classify the analogous symmetric examples of order two, then describe two ways of transferring the obstruction.

## 1. A useful test

Use signs $X_i\in\{-1,1\}$, their sum $S$, the products $\chi_T=\prod_{i\in T}X_i$ and $e_j=\sum_{|T|=j}\chi_T$. On a nonempty set $A$ of words, a law means a probability measure supported on any subset of $A$. For $\mathcal F$ a nonempty collection of nonempty index sets, put

$$
 \Delta_{\mathcal F}(A)=
 \min_{\mu}\max_{T\in\mathcal F}|\mathbb E_\mu\chi_T|.
$$

Use $\Delta_t$ for all orders from 1 through $t$. Exact $t$-wise uniformity means $\Delta_t=0$, by expanding the indicator of each assignment. A system is **minimally infeasible** if it has no solution with all the specified moments zero and deleting any one equation gives a solution. The normalization and nonnegativity constraints stay in force. The solutions after different deletions may differ.

The connection between uniformity on a support and separating polynomials is established. See Allen, O'Donnell and Witmer, [*How to refute a random CSP*, §3, Lemma 3.16](https://www.cs.cmu.edu/~odonnell/papers/random-csp-refutation.pdf#page=12). Their quantitative measure concerns mass outside the allowed support. Here the support constraint stays exact and the objective measures the largest moment error.

**Lemma.** Suppose $F=\sum_{T\in\mathcal F}u_T\chi_T\ge h>0$ on $A$, all coefficients nonzero. Suppose also that for each $T$ a law exists with only moment $T$ nonzero among the listed moments, with value $h/u_T$. Then the system is minimally infeasible and

$$
 \Delta_{\mathcal F}(A)=h/\sum_T|u_T|.
$$

Any strict separator using the listed characters must use **all** of them, with the signs of $u$. The optimal vector of moments is unique, with values $\operatorname{sgn}(u_T)\Delta_{\mathcal F}(A)$.

**Proof.** Take expectations of $F$ to get the lower bound. Mix the individual laws in proportions $|u_T|$ to attain it. Equality forces every summand in the bound to saturate. Testing a strict separator against each individual law forces its coefficient signs. This argument needs no symmetry and also works if we enlarge $A$ by arbitrary words satisfying $F\ge h$. In particular the optimal moment vector can be unique without the law being unique.

## 2. Three layers suffice at order three

**Theorem.** For any integer $k\ge1$ take $b=12k^2+1$ signs and allow exactly the words with

$$
 S\in\{1-6k,\ 1,\ 1+6k\}.
$$

All $b+\binom b2+\binom b3$ moment equations are individually indispensable. Moreover,

$$
 \Delta_3=\frac{2}{2b+3\binom b2+3\binom b3}=\frac{4}{b(b^2+3)}.
$$

**Proof.** The identities $S^2=b+2e_2$ and $S^3=(3b-2)e_1+6e_3$ give

$$
 (S-1)^3-36k^2(S-1)=2(2e_1-3e_2+3e_3-2).
$$

Thus $F=2e_1-3e_2+3e_3$ equals 2 on every allowed word. Fix any $T$ of size $j=1,2,3$. Draw its signs with probability $2^{-j}(1+a_j\chi_T)$ for each configuration, where

$$
 (a_1,a_2,a_3)=(1,-2/3,2/3).
$$

This gives exactly the desired moments within $T$. Given these signs, set $c=1-\sum_{i\in T}X_i$, $m=b-j$ and $r=6k$. Draw the sum $R$ of the other $m$ signs from $c-r,c,c+r$ with respective probabilities

$$
 w_-=\frac{m+c^2+rc}{2r^2},\qquad
 w_0=1-\frac{m+c^2}{r^2},\qquad
 w_+=\frac{m+c^2-rc}{2r^2}.
$$

Within that layer draw uniformly. The possible values of $c$ with positive probability are $0$ for a singleton, $-1,1,3$ for a pair, and $-2,0,2,4$ for a triple. Parity matches $m$ and $r+4\le m$. Also $m+c^2<r^2$. For $k=1$ the displayed list gives $m+c^2-r|c|\ge1$. For $k\ge2$ it is at least $12k^2-2+16-24k=12(k-1)^2+2$, by minimizing on $0\le |c|\le4$.

The conditional first and second moments of $R$ are 0 and $m$. Hence each remaining sign and each product of two distinct remaining signs have conditional mean zero. This handles all mixed terms of degree at most three. The only unresolved terms are triples entirely outside $T$. All have the same mean by symmetry. The selected moment alone contributes 2 to $\mathbb EF$, which must equal 2. The unresolved triples therefore have mean zero. Apply the lemma.

**Pattern coverage.** The largest number of coordinates on which *every* assignment is realized, for *every* choice of coordinates, is $s=6k^2+3k$. The three possible counts of positive signs are $6k^2+1-3k,6k^2+1,6k^2+1+3k$. Given $a$ positives on $s$ prescribed positions, the possible totals form the integer interval $[a,a+b-s]$. Its upper end reaches at least the smallest allowed count, its lower end is at most the largest, and $b-s\ge3k-1$ bridges the gaps. Prescribing $s+1$ negatives is impossible. For $b=13$ all nine-position assignments occur.

**Many more examples.** The same proof applies with any extra words from $1-6k\le S\le1$ or $S\ge1+6k$, since there $F\ge2$. The original three full layers must be retained. The coverage statement above refers to the three-layer set itself.

## 3. Complete classification at order two under permutation symmetry

Let $b\ge3$. A symmetric support is a union of **complete** layers with sums in $L\subseteq\{-b,-b+2,\ldots,b\}$. Empty supports cannot be minimally infeasible. If there are layers of both signs, write $-u,v$ for the negative and positive sums nearest zero, and $-U,V$ for those farthest from zero. All four letters denote positive integers.

**Theorem.** All first and second moment equations are individually indispensable in an infeasible system exactly when there are layers of both signs and one of the following holds.

| Case | Necessary and sufficient conditions | Selected endpoints $(-a,d)$ |
|---|---|---|
| Gap around zero | $0\notin L$, $uv=b+2$, $u\ne v$, $\min(u,v)\ge2$ | $(-u,v)$ |
| Short range | $UV=b-2$, $U\ne V$ | $(-U,V)$ |

In either case

$$
 \Delta_2=\left(\binom b2+b\,|d-a|/2\right)^{-1}.
$$

**Necessity.** Average over coordinate permutations. Exact order two is equivalent to a law on $L$ with $\mathbb ES=0$ and $\mathbb ES^2=b$. When a single pair equation is omitted, the mean is still zero and the second moment belongs to $[b-2,b+2]$. As $b\ge3$, both signs must occur.

At zero mean the attainable second moments form the interval from $uv$ (or 0 if the zero layer occurs) to $UV$. Indeed a zero-mean mixture of $-a,d$ has second moment $ad$, and the chord through these two points of the parabola has height $ad+(d-a)S$. It bounds the parabola below outside the endpoints and above between them. Mixing the extremizers fills the interval.

The interval misses $b$ but intersects $[b-2,b+2]$. The nonzero endpoints have the parity of $b$, so either the lower endpoint is $b+2$ or the upper one is $b-2$. If the two selected magnitudes coincide, the chord is horizontal. Even dropping a singleton equation cannot then give $\mathbb ES^2=b$.

In the gap case, the omitted pair must have mean product $+1$. Its signs are equal almost surely and each is fair. All other signs have zero mean and zero correlation with this common sign, so their sum has conditional mean zero given either sign. Thus the conditional means of $S$ are $-2,2$. Equality at the lower chord forces $S$ to use only $-u,v$, hence $\min(u,v)\ge2$.

**Sufficiency.** Use just the selected layers. Write $\eta=(ad-b)/2\in\{1,-1\}$. The chord calculation gives

$$
 F=\eta\left(e_2-\frac{d-a}{2}e_1\right)\ge1
$$

on the entire support, with equality on the two selected layers.

* To omit a singleton, choose its sign $Z$ with mean $-2\eta/(d-a)$. This is feasible by parity and $a\ne d$. Given $Z$, mix $-a,d$ to give $S$ conditional mean $Z$. Fill the other positions uniformly at their prescribed sum. Their conditional means vanish. The chord gives $\mathbb ES^2=b$, so all remaining pair moments vanish by symmetry.
* To omit a pair in the gap case, make both signs the same fair sign $Z$. Given $Z$, mix $-a,d$ to give $S$ conditional mean $2Z$, possible because $a,d\ge2$. Fill the rest uniformly. All mixed moments vanish and $\mathbb ES^2=b+2$, so the omitted pair alone accounts for the excess.
* In the short-range case make the two signs opposite, in either order with equal probability. Independently mix $-a,d$ with mean zero and fill the rest uniformly at this sum. Now $\mathbb ES^2=b-2$ and the selected pair has product $-1$. Again all other pair moments vanish.

These laws give precisely the values required by the lemma. For instance $b=r^2+1$, $L=\{1-r,1+r\}$, $r\ge2$, gives $\Delta_2=2/[b(b+1)]$. A gap example is $b=6$, $L=\{-2,4\}$, with $\Delta_2=1/21$.

## 4. Two transfers

**Higher orders by products of disjoint blocks.** Replace each of the $b$ signs by the product of $q$ new signs on a disjoint block. Retain words whose vector of products belongs to $A$. For $tq\le T<(t+1)q$ the resulting order-$T$ defect is exactly $\Delta_t(A)$. Indeed, each old moment becomes a moment on a union of whole blocks. Conversely, conditionally on the products, sample the blocks independently and uniformly subject to their product. A character touching a block in a nonempty proper subset has conditional mean zero, as flipping one included and one excluded sign preserves the block product.

Consequently, an old minimally infeasible system gives a minimally infeasible **subcollection** on the new words. All constraints outside this subcollection can be imposed along with any proper part of it. In particular, every proper coordinate projection now passes order $T$ although the full support fails. This gives examples for every $T\ge2$ in arbitrarily high dimensions. For $T=3$ use the cubic family directly. Otherwise take $t=2$ and $q=\lfloor T/2\rfloor$. For $q>1$ only the indicated whole-block equations are indispensable.

**Restriction to a pattern set.** Suppose a set $D$ has a law uniform to order $r+t$. Fix $r$ coordinates and keep only words with their pattern in a nonempty set $B$. The new order-$t$ defect is exactly $\Delta_t(B)$, using the available orders up to $t$ on $B$. More generally, feasibility for any selected zero moments of order at most $t$ is equivalent to feasibility on $B$ of just the selected moments wholly inside the $r$ coordinates.

Projection gives one direction. For the other, each pattern of these $r$ coordinates occurs with probability $2^{-r}$. Given the pattern, any $t$ or fewer other coordinates are still uniform. Use these conditional laws to extend any law on $B$. Every moment touching the outside vanishes. This proves both assertions.

For the prime-pair rows of the [original note](goldbach-pairs-v1.pdf), take $r=13$ low bits of $x=(p-1)/2$ and $t=3$. In any row passing order 16, keep the pairs for which those bits have sign sum $-5,1$ or $7$, a fixed restriction on $p$ modulo $2^{14}$. The filtered row has defect $1/559$, and exactly the 377 equations on these 13 bits are indispensable. Even the other equations involving higher bits can be enforced after dropping any one of the 377. The almost-all theorem in that note would supply the hypothesis for all but $O_A(X/\log^A X)$ even rows in each sufficiently large dyadic interval, for fixed $A>0$. This consequence explicitly uses a filter. It does not exhibit large failures on the unfiltered primes.

## 5. Reproduction

Run with Python 3.10+ and assertions enabled. Neither script needs external packages.

~~~sh
python -B check_critical.py
python -B check_quadratic.py
~~~

[check_critical.py](check_critical.py) checks all moment types by exact hypergeometric counts for 40 parameters in each explicit family. [check_quadratic.py](check_quadratic.py) independently tests all 2,032 symmetric supports in dimensions 3 through 9. It averages within the distinguished block and its complement, then tests convex hull membership using rational elimination on affinely independent subsets. A smallest convex representation is affinely independent, since an affine dependence would allow eliminating a point. The enumeration is a cross-check of the classification, whose proof above applies to all $b\ge3$.

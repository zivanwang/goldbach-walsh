# Recovering a missing target from its neighboring prime pairs

**Research note · v1.5 · 22 December 2026.** Human-directed work with OpenAI Codex. Unrefereed. [中文导读](zh-v15.md) · [Typical radii and stability](scales.md) · [Previous symmetric-shift result](symmetric.md)

The old question asked whether a first prime works on both sides of a missing even target. Here the first prime of one decomposition and the **second** prime of another are joined. Their sum is exactly the center. The identities below hold for arbitrary sets. The main finite examples show that the moment question can be decided even before the entire center is known.

## 1. Precisely what is observed

Let $X=2^k\le n<2X$ with $n$ even, $M=X/2$, $b=k-2$ and $d=2^b-1$. For $1\le i\le d$ put

$$
 p_i=2i+1,\qquad q_i=n-p_i.
$$

The two number ranges are disjoint. Let $u_i,v_i$ indicate primality of $p_i,q_i$ respectively in the actual instance. Define

$$
 T_{ij}=u_i v_j,\qquad p_i+q_j=n+2(i-j).
$$

At even radius $H=2s$, reveal every entry, **including zeroes**, with $1\le |i-j|\le s$. This is exactly the data of the neighboring decompositions cropped to those two ranges. The whole diagonal is hidden. No position of it is queried by the decoder.

A completion is any pair of Boolean lists $u,v$ consistent with these observations. This is an information model. It uses no primality tests or extra congruences on the unknown lists. Alternative completions need not represent primes. The finite minimality statements are for this explicitly defined model, not for an algorithm that is allowed to test the central integers for primality.

The unknown word set is $A=\{i:T_{ii}=1\}$. An order-$t$ law is a probability vector on $A$ making each set of at most $t$ bits of $i$ jointly uniform. Equivalently all its nonconstant Walsh moments through order $t$ vanish, with signs $(-1)^{\mathrm{bit}}$. Zero weights are allowed.

### The exact crossing rule

Whenever $j\ne i$ the rank-one identity is

$$
 T_{ij}T_{ji}=T_{ii}T_{jj}.
$$

For $h=2(j-i)>0$ two observed sums $p_i+q_j=n-h$ and $p_j+q_i=n+h$ therefore certify **two** central pairs. Summing over all ordered off-diagonal positions gives $|A|(|A|-1)$, and restricting the sum to a single first index gives $(|A|-1)T_{ii}$. Full crossing counts alone cannot distinguish zero from one central pair.

There is a more flexible identity. For other indices $j,l$,

$$
 T_{ij}T_{li}=T_{ii}T_{lj}.
$$

If $j,l>i$ or $j,l<i$, the two observations lie on opposite sides, possibly at different distances. Both observations equal to 1 force $i\in A$. The entry $T_{lj}$ need not be observed. Taking $j=l$ recovers the equal-distance case.

## 2. Sharp reconstruction from both presences and absences

Let $U_+$ be the set of row indices incident to an observed 1, and $V_+$ the corresponding column indices. Let $U_?$ consist of rows with **no observed zero** in a column of $V_+$. Define $V_?$ symmetrically. For consistent data put

$$
 F=U_+\cap V_+,\qquad P=U_?\cap V_?.
$$

**Lemma.** The intersection of all possible center sets is $F$. Their union is $P$. In particular the center is uniquely determined if and only if $F=P$.

**Proof.** All endpoints of observed ones are forced. The lists $U_+,V_+$ alone reproduce every observation, since a zero between forced endpoints would contradict consistency. This proves the intersection claim and also gives a minimal completion. A possible endpoint cannot contradict an observed zero against a forced opposite endpoint. Conversely for any $i\in P$, add both endpoints of index $i$ to the two forced lists. No observed zero against an old endpoint changes. The only potential new entry between added endpoints is the unobserved diagonal itself. This realizes $i$, proving the union claim.

In general $P$ cannot be realized all at once. Two optional indices may create a forbidden cross-entry. Accordingly the verifier checks the entire observed band again for each proposed alternative completion.

### Deciding the law before identifying the list

A law on $F$ is valid in every completion. If $F$ fails, its own minimal completion fails. Thus a positive verdict is forced exactly when $F$ passes. Conversely a strict, mean-zero Walsh separator on $P$ forces failure for every completion. This last test is sufficient. It is also necessary for one **common** strict separator, but the union argument alone does not assert it is necessary for failure in every completion.

To prove the exact radius of a forced verdict it suffices to show the verdict at $H$ and two compatible completions of opposite verdicts at $H-2$. One completion there can be the actual lists. All smaller bands are nested.

## 3. Exact distances in ten tests

The samples are selected examples, including the starting target of GN04. Each distance is in units of the original even integer. A radius of 4 uses four other rows, at shifts $-4,-2,2,4$.

| Center | Order | Law | Least decision radius | Forced / possible at decision | Least full recovery radius | Actual words |
|---:|---:|:---:|---:|---:|---:|---:|
| 24,474 | 2 | Yes | 8 | 195 / 683 | 30 | 261 |
| 24,476 | 2 | No | 16 | 133 / 159 | 30 | 140 |
| 24,478 | 2 | Yes | 20 | 142 / 146 | 30 | 144 |
| 131,072 | 3 | No | 18 | 730 / 982 | 42 | 749 |
| 262,144 | 3 | No | 26 | 1,304 / 1,379 | 48 | 1,314 |
| 268,902 | 3 | Yes | 10 | 1,848 / 11,299 | 48 | 2,662 |
| 268,904 | 3 | No | 26 | 1,299 / 1,377 | 48 | 1,306 |
| 268,906 | 3 | Yes | 14 | 1,405 / 3,830 | 48 | 1,595 |
| 1,048,576 | 2 | Yes | 4 | 501 / 178,456 | 54 | 4,239 |
| 1,048,576 | 3 | Yes | 8 | 2,056 / 80,627 | 54 | 4,239 |

**268,904.** At radius 26 the negative certificate is strictly positive on all 1,377 possible words. In particular every completion fails. At radius 24 the minimal completion has 1,292 central words. A different completion with 1,409 central words admits a strictly positive law. To see the negative side at radius 24 it already suffices to use the actual 1,306-word completion, whose failure follows at radius 26. The minimal completion is a subset of that actual set, so it also fails. The binary observations in the two opposite-verdict examples agree at every off-diagonal position in the smaller band.

**1,048,576.** The 501 forced words at radius 4 admit an exact order-two law. At radius 2 there are 172 forced words and a strict separator on them. The actual center still passes. Full list identification takes radius 54, even though all observations needed to prove the order-two verdict are available by radius 4. This checks one target at the official starting scale. No general GN04 proof follows.

## 4. Full identification and prime gaps

For a nonempty index list $S$ define its covering radius $r(S)=\max_i\min_{j\in S}|i-j|$. Suppose both lists have at least two members. Let $r$ be the larger of their covering radii and $s_*$ the least band half-width in **index units** giving $F=P$. Then

$$
 \lceil r/2\rceil\le s_*\le 2r+1.
$$

For the lower bound, if a position $i$ is farther than $2s$ from every active row, no column within $s$ can be forced. The row at $i$ is absent, but adding both endpoints to the minimal completion is permitted. This changes the diagonal. The other direction is symmetric. For the upper bound each $i$ has an active endpoint distinct from itself within $2r+1$ in either list. Indeed any block of $2r+1$ consecutive positions entirely on one side contains such a point by its midpoint. If neither side has that length, every other position is already within range. Hence all active endpoints are forced and each inactive endpoint has a visible zero against a forced opposite endpoint. This proves the upper bound.

For actual primes this implies exact reconstruction from a band of numerical radius $O(X^{0.525})$ for **every sufficiently large center**, whether good or bad. The [Baker–Harman–Pintz prime-gap bound](https://www.cambridge.org/core/journals/proceedings-of-the-london-mathematical-society/article/abs/difference-between-consecutive-primes-ii/2EF13261B3B25458A25F41ED74AA2FC2) gives a prime in every subinterval of length a sufficiently large constant times $X^{0.525}$ inside the two numerical ranges. One can apply the theorem at the left endpoint above a fixed cutoff and absorb the finite initial range. Using one-sided subintervals at the ends bounds both covering radii. This is an identification result, with no positive lower bound on the size of the identified diagonal.

## 5. Reproduction

~~~sh
python -B check_diagonal.py
~~~

Use Python 3.10 or newer with NumPy and assertions enabled. [check_diagonal.py](check_diagonal.py) first checks the intersection and union rules exhaustively in all 2,601 observation classes for lengths 1 through 5 over all possible band widths. A prime sieve then generates off-diagonal observations for the ten examples. The reconstruction function takes only the observed diagonals and their dimension. A final comparison with the central list tests recovery.

[diagonal.json](diagonal.json) contains integer separators and the added word indices for alternative completions. The order is by increasing positive degree, then lexicographic bit tuple from the low bit. The negative test evaluates the polynomial on the indicated set in range-checked integer arithmetic. Positive tests use the [exact residual criterion](isolation.md) through [check_subsets.py](check_subsets.py). No floating-point decision is accepted as proof. See [scales.md](scales.md) for the separate question of recovering a large fraction rather than identifying every entry.

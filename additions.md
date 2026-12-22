# Which additions can repair 24,866?

**Finite research note · v1.13 · 22 December 2026.** Human-directed work developed with OpenAI Codex. Unrefereed. [中文导读](zh-v113.md) · [Original obstruction](facet.md) · [A general transfer criterion](one-triple.md) · [The full window](window12.md)

## The experiment

Let $N=24866$, $P$ be the 1,027 odd primes below 8192, and $A=\{p\in P:N-p\text{ is prime}\}$. There are 136 labels in $A$. Use $p=2x+1$, with the twelve bits of $x$ numbered from the right starting at 0. Write $z_i=(-1)^{x_i}$ and let $v(p)$ list the 12 signs followed by the 66 distinct products $z_i z_j$ in lexicographic order. We call a distribution fair if $\mathbb E v=0$. This is equivalent to uniformity on every pair of bits.

For $E\subseteq P\setminus A$ ask whether **some** distribution on $A\cup E$ is fair. Weights can be zero and are chosen anew. We use the word repair only for this enlarged support. Each new label has **composite** $N-p$. The original row remains infeasible.

## A rule for all $2^{891}$ choices

There is a set $U$ of exactly **435** primes such that success is equivalent to

$$
 (E\cap U\ne\varnothing)
 \quad\text{or}\quad
 \big(6329\in E\ \text{and}\ E\cap\{5521,6203\}\ne\varnothing\big).
$$

Thus a uniformly chosen fresh prime succeeds alone with probability $435/891$. There are exactly two inclusion-minimal successful pairs and no larger minimal successes. Each pair contains 6329. For instance, one may include all 456 individually unsuccessful primes except 6329 and still fail. The two maximal failures have sizes 455 and 454.

Here is a membership test for $U$ that also gives optimal weights. Take the 78 labels in PRIMES from [check_facet.py](check_facet.py) and put their $v$ columns into $B$. Use an integer matrix $R$ with $BR=DI$, $D>0$, and put

$$
 C^\top=\mathbf1^\top R,\qquad F(p)=C^\top v(p).
$$

The checker obtains $D=15541776$, $F=D$ on the selected columns, and $F>D$ on the remaining original labels. On primes, $U$ consists exactly of the points where **every entry** of $Rv(p)$ is negative. These tests matter individually in the construction. The weaker condition $F(p)<0$ would also select 1453, 5521 and 6203.

For a successful single $p$, give the selected old labels weights $-Rv(p)$ and the new label weight $D$, then normalize. Indeed $B(-Rv(p))+Dv(p)=0$. The resulting new mass

$$
 \alpha(p)=\frac{D}{D-F(p)}
$$

is minimal. Any fair law with new mass $a$ has $0=\mathbb EF\ge (1-a)D+a F(p)$. The same argument works for a pool of new labels with $F(p)$ replaced by the minimum over the pool, whenever that minimum is negative. If a minimizer has $Rv(p)<0$ componentwise, the bound is attained by taking just that one addition. This argument works in arbitrary dimension.

The unique minimum of $F$ over **all 4,096 words** occurs at $p=4001$. Hence even allowing all words at once, the least possible total mass on new labels is

$$
 \alpha(4001)=\frac{323787}{309531377369}\approx 1.0460555\cdot10^{-6}.
$$

Equality forces all new mass onto 4001 and all old mass onto the 78 tight labels. Invertibility fixes their weights. Here $N-4001=20865=3\cdot5\cdot13\cdot107$. Both 20857 and 20873 are prime, so the same first prime occurs at $N-8$ and $N+8$.

## Proof of completeness, including nonprime words

For an auxiliary question allow every odd label from 1 through 8191. Let $S$ consist of the 1,962 labels with $Rv(p)<0$ componentwise and the five additional labels

$$
 201,\ 1681,\ 2675,\ 3241,\ 6693.
$$

Below we give exact positive certificates for those five and for all minimal pairs. In particular $S\cap P=U$.

To build three more quadratics use the following column exchanges in $B$. Replace the indicated labels, sort the resulting 78 labels, and form $C$ afresh by the same scaled-inverse recipe. Sorting does not affect the sign tests. The last column gives the negative set **after removing $S$**.

| Removed | Inserted | Negative outside $S$ |
|---|---|---|
| 397, 4423 | 1453, 5349 | 5521, 6203 |
| 397, 4273, 5419 | 297, 5475, 6203 | 5349, 5521, 6329 |
| 397, 3217 | 157, 5521 | 297, 5349, 5475, 6329 |

For each quadratic the script checks a positive lower bound on all of $A$, strict negativity throughout $S$, the displayed additional negatives, and strict positivity everywhere else. Thus a successful pool must hit all three negative sets. On avoiding $S$ only six labels can matter. Checking the 64 subsets of those six leaves exactly the following minimal ways to hit all three.

| Pair | Minimum combined new mass |
|---|---:|
| 297, 5521 | $125285/97443924$ |
| 5349, 5521 | $1254535/4105299291$ |
| 5349, 6203 | $141868/325325925$ |
| 5475, 5521 | $138041/122667108$ |
| 5521, 6329 | $553547/823183404$ |
| 6203, 6329 | $590913/309615800$ |

For a pair in this table or one of the five exceptional singles, the script specifies a support of 79 points from $A$ and the indicated additions. Form the square matrix $M$ with columns $(1,v(p))$. Compute $MW=dI$ over the integers with $d>0$. The first column of $W/d$ is strictly positive and sums to 1. It gives a fair law. Write $c$ for the indicator of the added labels on this basis and $y^\top=c^\top W$. The exact checks

$$
 y^\top(1,v(p))\le d\,\mathbf1_{\text{added}}(p)
$$

on **every** allowed point give a lower bound $y_0/d$ by averaging. The law on the basis attains it. This proves sufficiency, the table of costs and the completeness of the list. The nonprime insertions used to define quadratics are just columns for computing coefficients. They need not be allowed as actual additions in the prime problem.

On restriction to primes the first and third tests suffice. The number of hitting conditions is minimal among descriptions by a conjunction of such tests. Indeed the complements of the negative sets in the candidate universe are incomparable maximal failures (discard the redundant middle test for primes). Any maximal failure must be the entire complement of some test it misses, as that complement is itself a failure.

## Where the labels occur

With multiplicity, the counts of $p\in U$ by the number of prime factors of $N-p$ are

| Number of factors | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Count | 155 | 163 | 77 | 29 | 7 | 3 | 1 |

The cheapest single for exactly two factors is 4003, with complement $31\cdot673$. For three it is 8101, with complement $5\cdot7\cdot479$. Each of the 435 singles occurs as a genuine first prime at some $N\pm h$ with even $2\le h\le26$. The label 5231 alone needs 26 if either sign may be used. Simultaneous use of both signs is a [different test](window12.md).

Run **python -B check_additions.py** with [check_additions.py](check_additions.py) and [check_facet.py](check_facet.py) in one directory. Python 3.10+ with assertions enabled suffices. The function classify() returns the exact single costs, pair costs and three negative sets. No external solver or data file is needed.

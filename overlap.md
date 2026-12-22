# How much overlap do prime-pair obstructions need?

**Research note · v1.12 · 22 December 2026.** [中文导读](zh-v112.md) · [Executable checks](check_graph.py) · [The full 78-equation example](facet.md) · [The earlier disjoint tests](parity-tails.md)

Use the full sets $A_n$ and signs $z_i$ of [the finite note](facet.md). A graph $G$ on the $b$ bit positions requests
$$
 \mathbb E z_i=0\quad\text{for every }i,\qquad
 \mathbb E z_i z_j=0\quad\text{for every edge }ij.
$$
By separating zero from the convex hull of the moment vectors, failure is equivalent to a polynomial
$$
 \sum_i l_i z_i+\sum_{ij\in E(G)}q_{ij}z_i z_j>0
 \quad\text{on all of } A_n .
$$
The graph of a polynomial has exactly its nonzero quadratic terms as edges. Linear terms are free throughout the graph tests. One can optionally represent a singleton by an edge to an extra vertex with sign 1. We distinguish this enlarged graph when used.

## 1. An acyclic obstruction really occurs

For $n=460$ the ten first primes are
$$
 3,11,17,29,41,59,71,101,107,113 .
$$
All four patterns occur at every pair, and weights proportional to $(1,1,1,5,1,4,5,3,2,3)$ in this order give fair individual bits. Yet
$$
 z_5(z_0+2z_1-2z_2-z_3+3z_4)\ge1
$$
on every word. The five edges form a star, a tree. Even without imposing the singletons, the five products cannot simultaneously have mean zero.

For the five products **alone** the obstruction is minimal. If the edge from 5 to $i$ is omitted, the following two first primes, weighted equally, balance the remaining four products.

| $i$ | First primes |
|---:|---|
| 0 | 41 and 107 |
| 1 | 3 and 71 |
| 2 | 71 and 113 |
| 3 | 59 and 107 |
| 4 | 3 and 29 |

Those two-point laws need not have fair singleton bits. The example rules out a universal requirement of a cycle, even among rows covering all two-bit patterns and supporting fair singletons.

## 2. A very different row at 24,476

At $n=24476$ the full support consists of 140 words. The following three extrema concern strict quadratic obstructions on that one support. They may be attained by different polynomials.

| Graph statistic | Minimum |
|---|---:|
| Number of colors in a proper coloring | 4 |
| Number of vertices incident to at least two quadratic edges | 11 |
| Size of a vertex cover | 6 |

**Coloring.** For every partition of the 12 positions into three nonempty classes one law balances every singleton and every cross-class product simultaneously. The law can depend on the partition. A graph colorable with at most three colors is contained in one of these complete tripartite graphs, by splitting classes if necessary. The negative certificate for the four classes
$$
 \{1,5,10\},\quad\{3,6,9\},\quad\{2,7,8\},\quad\{0,4,11\}
$$
uses cross-class products only. It also has no singleton coefficients in the first class, so the enlarged graph with the extra vertex in that class still needs just four colors. In particular every obstruction at this center contains an odd cycle.

**Repeated use.** To allow two distinct specified vertices to have degree at most one, either keep just their mutual edge at those vertices or permit each to connect to a single outside vertex. All other pairs remain available. An absent edge can be included in this test because feasibility descends to subgraphs. This gives $\binom{12}{2}(1+10^2)=6666$ positive tests. Conversely, the witness omitting bit 7 entirely leaves at most 11 repeated vertices. This proves the second minimum.

**Vertex cover.** If five positions meet every edge, some seven positions form an independent set. For each of the 792 seven-sets, enforcing all singletons and all pairs except those within that set is feasible. Of the 924 possible six-vertex covers, exactly three permit failure, even allowing every edge meeting the cover. They are
$$
 \{1,2,6,8,9,10\},\qquad
 \{0,2,4,5,8,11\},\qquad
 \{0,1,2,6,8,9\}.
$$
The three failures have integer certificates. This classification also shortens the coloring check. Of the 86,526 three-partitions, 41,904 are tested directly. Each remaining one contains an independent set already certified large enough for feasibility.

For comparison, at [24,866](facet.md) every quadratic edge and every singleton is required. Its graph on the bit positions is necessarily the complete graph on twelve vertices. There are 12 repeated vertices, chromatic number 12 and minimum cover size 11.

## 3. How to verify the positive tests

Run with Python 3.10+, NumPy and assertions enabled.

~~~sh
python -B check_graph.py
~~~

The full matrix $V$ starts with a constant row followed by the 78 signs and products, evaluated on the 140 actual words. The program verifies $VV^\top-I$ positive definite by checking positive leading minors with fraction-free integer elimination. Thus for any subset of rows $A$ including the constant, $AA^\top$ has least eigenvalue greater than one.

Let $m$ be the number of words and $H=2^{32}$. A floating-point iteration proposes an integer vector $W$ on those words. The script checks positivity and the integer inequality
$$
 \|AW-mHe_0\|_2^2<(\min_i W_i)^2.
$$
The rational correction $A^\top(AA^\top)^{-1}(AW-mHe_0)$ has Euclidean norm at most the residual norm. Subtract it from $W$ and divide by $mH$. This gives strictly positive rational probabilities solving the equations exactly. Integer accumulation bounds are checked and the sum of residual squares uses arbitrary-precision integers. A failed numerical proposal stops the script without an infeasibility verdict.

[graph.json](graph.json) records only the five strict separating polynomials for the 12-bit graph tests and their graph descriptions. The checker verifies all forbidden coefficients and all integer values on the row. The finite results have no extrapolation to larger centers built into them.

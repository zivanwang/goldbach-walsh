# How precisely must the grouped counts be known?

**Research note · v1.6 · 22 December 2026.** Human-directed research with OpenAI Codex. Unrefereed. [中文导读](zh-v16.md) · [Exact identities](panels.md) · [Prime estimates](blocks.md)

There is a small signal even in dense data. We give a sharp scale in a specific additive-error model. The lower bound is for Boolean lists. In particular it does **not** say the primes realize either construction.

## A scale for resolving an empty center

Partition the $N$ words into aligned panels of $B=4D$ words, split into four consecutive quarters of $D$ words each. All lengths are powers of two. Use only the within-panel tables. Suppose each quarter contains between $cD/K$ and $CD/K$ flags of each kind, with fixed $0<c\le1\le C$ and $K\ge2$. Let $M=D^2/K^2$ be the reference rectangle mass.

Each observed entry can be perturbed by at most $\eta M$ in absolute value. This convention applies even to a small signed count. Consider two promised alternatives, for fixed degree $s\ge1$.

* The center is empty.
* It has at least $N/K^2$ words and admits an order-$s$ law.

The data include all sixteen off-center counts per panel. We can also give every count weighted by $\chi_U(i)\chi_V(j)$ with $|U|+|V|\le s$, with the same error convention. No individual records or shift-by-shift data are supplied.

**Upper bound.** A small enough constant times $1/D$ suffices for $\eta$. Indeed all anchors between distinct quarters are at least $c^2 M$. For $\eta<c^2/2$, substituting the approximate entries in

$$
 d_I=\frac{C_{IJ}C_{KI}}{C_{KJ}}-C_{II}
$$

incurs $O_{c,C}(\eta M)$ error. Divide each entry by $M$ and use bounded first derivatives on the box with absolute entries at most $C^2+1$ and denominator at least $c^2/2$. Summing over $N/D$ quarters gives $O_{c,C}(\eta D N/K^2)$ error, less than half the promised gap for sufficiently small $\eta D$. This upper bound distinguishes the two alternatives by size. It does not decide general feasibility from the count alone.

**Lower bound.** Suppose $K=2^m$ and $\log_2 D\ge2m(s+1)$. At error $\eta=1/(2D)$ even the enlarged dataset can agree under the two alternatives. Thus the order $1/D$ is sharp in this model. One may take $K$ comparable to $\log X$ at any fixed positive power scale $D$ for large $X$.

## Two examples with the same low-degree marginals

Use only the local $\log_2 D$ suffix bits within each quarter. Form two $m$-bit labels $a,b$ by taking parities on $2m$ disjoint groups of $s+1$ bits, one group per label bit. Leave any extra bits free. On fixing any joint label, the remaining uniform distribution is $s$-wise uniform, since prescribing at most $s$ bits leaves at least one free bit in each group. All joint label classes have size $D/K^2$.

In both examples take the first list $u$ to be $a=0$. In the positive example take $v$ to be $b=0$. In the empty example take $v$ to be $a=e$ for a fixed nonzero label $e$. Use these same choices in every quarter. All marginal counts are $D/K$. The positive center has $D/K^2$ words per quarter, and its uniform law has order $s$ on all word bits, including the free higher bits. The other center is empty.

Full rectangle sums of all the indicated characters agree exactly between examples, by the marginal moment property and factorization. Off-center counts between distinct quarters therefore agree as well. Within a quarter the only difference is removal of the positive example's diagonal. Each signed discrepancy is at most $D/K^2=M/D$, attained by the unweighted count. Giving the midpoint of each pair of numbers is compatible with both examples at the stated error. The comparison permits real-valued errors.

Even if one asks for a common order-$s$ law on the visible triples of [the companion note](blocks.md), both examples allow it. Choose a uniform panel prefix. In the positive example draw the first suffix uniformly from $a=0$ and independently draw the second from $b=0,a\ne0$. In the empty example use the two uniform marginals. Here the suffixes include the quarter bits. Every chosen pair is off-center, and every required moment is exact.

### A small instance

Take $D=4096$, $K=4$, $s=2$. Each list has 1,024 flags per quarter. The positive example gives 256 central words in every quarter. Its within-quarter off-center count is 1,048,320. The empty example gives 1,048,576. Their difference is exactly $1/4096$ of the full rectangle. [check_panels.py](check_panels.py) verifies the label classes and all local character products of total degree at most two. Characters on higher bits are constant on each quarter.

The construction uses ordinary Boolean words including word zero. It is independent of the omission convention for the prime tests. If one wants to omit zero, choose the common label of the first list nonzero instead, and choose a different nonzero label for the empty example's second list when $K\ge4$. For the positive example also use a nonzero second label.

# Turning three prime factors into one by changing bits

**Research note · v1.9 · 22 December 2026.** [中文导读](zh-v19.md) · [Finite certificates](transport-data.md) · [Almost-all result](permutations.md)

## 1. Same even number, different decompositions

Fix $2^k\le n<2^{k+1}$ even, $b=k-2$, and $x\in\{0,\ldots,2^b-1\}$. Throughout, $p_x=2x+1$ must be prime. Call the word a member of $P$ if $q_x=n-p_x$ is prime, or of $T$ if $q_x$ has exactly three prime factors counted with multiplicity. We use the full word range, so $p_x<2^{k-1}$.

An order-$t$ law has the uniform joint distribution on every choice of up to $t$ bit positions. It is equivalent to killing every nonconstant Walsh character $\chi_S(x)=(-1)^{\sum_{i\in S}x_i}$ through degree $t$. Let $U$ be uniform on the entire cube. A set fails to admit such a law precisely when a real degree-at-most-$t$ polynomial $f$ exists with $Uf=0$ and $f>0$ on the set, by separation of the origin from its moment vectors. We allow unused words to have weight zero.

The implication from an order-$t$ law on $T$ to one on $P$ is false. At $n=24476$ the 315 three-factor words succeed at order two and the 140 prime words fail. [Three further examples](transport-data.md) separate the layers at order three.

A **sufficient transfer mechanism** is to choose one coordinate permutation followed by fixed bit flips $g$, then find an order-$t$ law on
$$
 A_g=T\cap g^{-1}P .
$$
The output $y=gx$ has an order-$t$ law on $P$, since every character pulls back to a signed character of the same degree. The identity is
$$
 n=p_x+q_x=p_y+q_y,\qquad
 p_y=p_x+2(y-x),\quad q_y=q_x-2(y-x).
$$
The map changes the two summands in opposite directions. Finding a well-distributed overlap is the substantive requirement. [The general draft](permutations.md) obtains such overlaps with shared maps at almost all centers in short windows.

## 2. A sharp restriction on fixed flips

Take $g x=x\oplus d$, flipping a **fixed nonempty** set $S$ of $r$ bits and making no permutation. Let $D=p_{g x}-p_x$ and $\epsilon_i=(-1)^{x_i}$. On any pairwise fair source law,
$$
 D=2\sum_{i\in S}2^i\epsilon_i,\qquad
 \mathbb E D=0,\qquad \mathbb E D^2=4\sum_{i\in S}4^i. \tag{1}
$$

**Proposition.** For $3\nmid n$ and $b\ge8$, any such transfer of order two requires at least three flipped bits, mean squared movement at least 84 and maximum absolute movement at least 14 on the support. All three bounds are attained together at 4194308 and 4194310. For $3\mid n$ the basic lower bounds of one bit and movement 2 are attained at 2097156 and 4194306.

**Proof.** For $3\nmid n$ take $s\in\{-1,1\}$ congruent to $n$ modulo 3. Except when $p_x=3$ or $p_{g x}=3$, the output primes satisfy $p_{g x}\equiv q_{g x}\equiv-s\bmod3$ since $q_{g x}>3$. Put $z_i=s(-1)^i\epsilon_i$ and write $K$ for the number of negative $z_i$ among the flipped coordinates. Then
$$
 D\equiv-s\sum_{i\in S}z_i,\qquad
 p_x\equiv s\Big(\sum_{i\in S}z_i-1\Big)\pmod3.
$$
Thus $\sum z_i=r-2K\equiv1\bmod3$ is forbidden except at the two exceptional words.

For $r=1,2$ pairwise fairness assigns masses $1/2,1/4$ respectively to this forbidden event. Every atom has mass at most $1/(b+1)$. Indeed the vector of the constant and $b$ singleton characters has expected outer product $I$ and squared norm $b+1$. One atom contributes a positive semidefinite matrix with largest eigenvalue equal to its mass times $b+1$. The two exceptions together cannot carry $1/4$ when $b\ge8$. This proves $r\ge3$ and the bound 84 by (1).

Any qualifying mask other than $\{0,1,2\}$ includes a bit of index at least 3, so (1) gives a root mean square of at least 16. For the three lowest bits the only possible nonconstant term in the joint probability expansion is the triple product. Consequently each complementary pair of three-bit patterns has combined probability $1/4$. These pairs correspond to the four absolute movements $2,6,10,14$. Each occurs with probability $1/4$. This proves the maximum bound, including in the presence of exceptional words. A nonempty mask always moves an odd summand by at least 2. The numerical attainments follow from [the integer checks](transport-data.md).

### The forced three-quarter split

For $r=3$ suppose neither exceptional word occurs. The forbidden event is $K=1$. Pairwise fairness gives $\mathbb E K=3/2$ and $\mathbb E K^2=3$, hence $\mathbb E K(K-2)=0$. This forces $K=3$ also to have zero probability. The four remaining patterns with $\prod z_i=1$ each have probability $1/4$, by looking at any two of the three signs.

For $K=0$, $D\equiv0\bmod3$ and $q_x\equiv-s$. For $K=2$, $D\equiv s$ and $q_x\equiv0$. Thus **exactly three quarters of the probability is on starting complements divisible by 3**. The unweighted head count can give a different fraction. The four possible signed moves each have probability $1/4$. More generally any order-$t$ law on $r$ flipped bits must have $\mathbb E\binom Kj=2^{-j}\binom rj$ for $j\le t$, a small linear feasibility test for this modular restriction.

### A reverse implication to prime gaps

If the bottom-three-bit rule works at order two along any unbounded sequence of even centers, it forces infinitely many twin primes. Indeed $|D|=2$ has mass $1/4$. Since each starting word has mass at most $1/(b+1)$, there are at least $(b+1)/4$ such words. The flip is an involution and $T,P$ are disjoint, so no two such words give the same unordered prime pair. The same reasoning forces infinitely many prime pairs at each of the gaps 6, 10 and 14. These pairs need not be consecutive primes for gaps above 2. A one-bit rule at position zero likewise forces infinitely many twins if successful at unbounded centers. The almost-all argument permits much larger movements.

## 3. Negative regions and repairs are dual

Assume $P$ is nonempty and fails order $t$. Call $R\subseteq T$ a mixed repair if there is an order-$t$ law on $P\cup R$ assigning **positive total mass to $P$**. For a separator $f$ of $P$ define $N_f=\{x\in T:f(x)<0\}$.

**Exact equivalence.** A set $R$ is a mixed repair if and only if $R$ meets every $N_f$. Moreover, a set $D\subseteq T$ meets every mixed repair if and only if $D$ contains some $N_f$.

For the first assertion let $v_x$ be the vector of nonconstant characters through degree $t$. The linear system
$$
 \sum_{x\in P\cup R}w_xv_x=0,\qquad \sum_{x\in P}w_x=1,\qquad w_x\ge0
$$
is feasible exactly for mixed repairs, by rescaling. Its alternative by Farkas' lemma is a linear functional on the vectors giving $f\ge1$ on $P$ and $f\ge0$ on $R$. This is exactly a separator with $R\cap N_f=\varnothing$, after scaling. The second assertion follows by applying the first to $T\setminus D$. Requiring positive mass on $P$ handles zero values in $R$ correctly.

In particular the least number of three-factor words that must be deleted to destroy all mixed repairs equals $\min_f|N_f|$. Any $k$ pairwise disjoint repairs force at least $k$ distinct negatives **for every separator**. At 24476 we certify 24 such disjoint repairs. The least number is not determined by this lower bound. The minimum hitting set for repairs using just two extra words has size seven. It does not hit all larger repairs.

### A quantitative obstruction to every coordinate map

If $P$ fails, every separator $f$ pulls back to a test $f(gx)$ positive on $A_g$. If an order-$4t$ law exists on $T$, normalize $Uf^2=1$. Under that law the function $h=f\circ g$ has mean zero, second moment one, and fourth moment at most $9^t$ by the [fourth-moment bound](thresholds.md) and exact moment matching. Interpolation gives $\mathbb E|h|\ge3^{-t}$, so $\mathbb E h_-\ge3^{-t}/2$. On $h>-3^{-t}/4$ the contribution to this last integral is at most $3^{-t}/4$. By Cauchy–Schwarz,
$$
 \Pr(h\le-3^{-t}/4)\ge 9^{-t}/16. \tag{2}
$$
All those words miss $P$ after applying $g$. This is simultaneous for every choice of $g$ and $f$, with the bad words allowed to depend on them. Conversely an order-$4t$ law **on the overlap** sends at least this much mass into each such negative region of the destination cube, and so excludes a separator. At order just $t$ one can rule out strict separation using the mean alone, without (2).

## 4. A fixed-center test even without a bit map

Here is another transfer criterion. It permits unrelated distributions on the two layers. Take an order-$t$ law $\nu$ on $T$ and any probability law $\mu$ on $P$. Suppose for every degree-at-most-$t$ polynomial $f$ with $Uf=0$, $Uf^2=1$ we have
$$
 \nu f^2\ge a>0,\qquad \mu f^4\le B.
$$
For example $a=1$ if $\nu$ has order $2t$. The lower constant can also be taken from the least eigenvalue of the nonconstant moment matrix under $\nu$. An upper bound on $B$ is $9^t\max_x \mu(x)/U(x)$, sometimes very wasteful.

If $P$ fails order $t$, there is **one** polynomial $h$ of degree at most $2t$ for which
$$
 (\nu-\mu)h\ge 2a/3,\qquad
 \|h\|_{L^2(U)}\le 3^t+\frac{2\sqrt B}{3\sqrt a}. \tag{3}
$$
Indeed take the normalized separator $f$, put $c=2\sqrt B/(3\sqrt a)$ and $h=f^2-cf$. We have $\nu h\ge a$. On the prime support $f>0$, so interpolation gives $\mu f^2\le B^{1/3}(\mu f)^{2/3}$. The maximum of $B^{1/3}u^{2/3}-cu$ on $u\ge0$ is $4B/(27c^2)=a/3$. This proves the gap, and the fair fourth moment gives the norm bound.

By Cauchy–Schwarz the Euclidean distance between the vectors of all nonconstant Walsh moments through degree $2t$ of $\nu$ and $\mu$ must be at least
$$
 \frac{2a/3}{3^t+2\sqrt B/(3\sqrt a)} .
$$
Any smaller measured distance therefore guarantees the existence of an order-$t$ law on $P$. The given $\mu$ may itself need reweighting. This criterion is sufficient and may be weak for sparse supports. It does not infer any prime representation if $P$ is empty.

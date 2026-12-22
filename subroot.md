# Beating the square-root bound by balancing on small sets of free bits

**Research draft · v1.11 · 22 December 2026.** [中文导读](zh-v111.md) · [The earlier matching](sparse.md) · [Counting and sieve bounds](parity-tails.md) · [Growing-degree arithmetic input](digital-model.md)

## 1. Statements and dependencies

Let $X=2^{b+2}$, $M=X/2$, $L=\log X$, $p_x=2x+1$ for $0\le x<2^b$. Fix $t\ge1$ and $A,B,C>0$. Use odd labels $d\le L^B$ that are products of two primes counted with multiplicity and satisfy $(m,d)=1$. Put $j=\lceil C\log_2 L\rceil$.

At each scale we seek one involution $g$ of the entire cube. For every good even $m\in[X,2X)$ and every allowed $d$, there should be a law on $x$ such that
$$
 m=p_x+d r=p_{g(x)}+q',\qquad p_x,r,p_{g(x)},q'\ {\rm prime}.
$$
The two words separately have uniform joint bits on any choice of up to $t$ positions. The law can depend on $m,d$. The map fixes the top $j$ bits. On the law's support
$$
 M/2^{j+2}<|p_{g(x)}-p_x|<3M/2^{j+2}.
$$
Individual probabilities can be rational and at most $2^{-b+o(b)}$. The following are two separate versions, with potentially different maps.

| Range in which exceptions are counted | Exceptional even centers | Maximum Hamming distance on the whole cube | Arithmetic input |
|---|---|---|---|
| Entire $[X,2X)$ | $O(X L^{-A})$ | $O(b^{1/4}(\log b)^{3/2})$ | [Growing-degree estimate](digital-model.md) |
| Each interval of length $H\ge X^{1/3+\epsilon}$ inside the range, fixed $0<\epsilon<2/3$ | $O(H L^{-A})$ | $o(\sqrt b)$ | [v1.9 estimate (3)](permutations.md) and the block sieve below |

The first analysis does not rely on the short-interval draft. The second only uses fixed orders in that draft. Both analytic inputs need independent review. Existence of prime pairs is required on the good rows themselves. Neither claim solves a specified missing row. For $B>2$ there is eventually at least one allowed label for each even center by taking a prime square as in [v1.10](sparse.md).

The earlier $\sqrt b$ obstruction at a **fixed** input order is consistent with these claims. We now use information at successively higher orders. The matching need no longer link arbitrary opposite tails of low-degree tests on the entire cube. We keep almost all positions identical and perform the balancing only in the free coordinates.

## 2. Restricting the free coordinates

On an $l$-cube let $U$ be fair expectation and $F\ge0$ a density with $UF=1$. Write $E_k(F)=\sum_{1\le |I|\le k}\widehat F(I)^2$. Fix a free set $S$ of $s$ positions and prescribe the others by $w$. Denote the resulting function on the free bits by $F_w$. It is not renormalized. With $h=4t$ the exact identity is
$$
 \mathbb E_w\left[(UF_w-1)^2+\sum_{1\le |J|\le h}
 |\widehat{F_w}(J)|^2\right]
 =\sum_{I\ne\varnothing,\ |I\cap S|\le h}|\widehat F(I)|^2. \tag{1}
$$
Here $w$ is uniform. Expand by free characters, then use Parseval on the prescribed positions.

For a mean-zero fair-unit-norm degree-$t$ polynomial $f$, the fair absolute first moment is at least $3^{-t}$ by the fourth-moment inequality. If the bracket in (1) is small enough in terms of $t$, after normalization of $F_w$ the first, second and fourth moments of $f$ differ from the fair ones by as little as desired, uniformly in $f$. Indeed Cauchy–Schwarz costs at most $\|f^i\|_2\le (2i-1)^{it/2}$ for $i=1,2,4$, by Boolean hypercontractivity. Interpolation then bounds the negative first moment away from zero and Cauchy–Schwarz gives constants $a_t,\eta_t>0$ with
$$
 \Pr_{F_w}(f\le-a_t)\ge\eta_t. \tag{2}
$$
For example take second moment at least $1/2$, at most 2, fourth at most $2\cdot9^t$ and first moment in absolute value at most $3^{-t}/8$. The absolute first moment is then at least $3^{-t}/4$. One may take $a_t=3^{-t}/32$ and $\eta_t=a_t^2/2$. For the zero test take the whole support. Require also $UF_w\ge1/2$. Call such fibers good.

We need the **same** $S$ and $w$ for two densities $F,G$. A small average in (1) for both provides $S$ for which all but $o(1)$ of the $w$ are good for both. We now give two ways to achieve this.

### 2.1. Quantitative version

Assume the pointwise bounds $F,G\le l^K$ and $E_D(F)+E_D(G)=o(1)$ for $D=\lfloor c\sqrt l/\log l\rfloor$ with fixed $c>0$. Take a uniform $s$-subset, with $s=\lceil C' l\log l/D\rceil$. For $|I|>D$ the probability of $|I\cap S|\le h$ is at most
$$
 \binom{|I|}{h}\exp(-s(|I|-h)/l).
$$
Indeed remove $h$ elements of $I$ covering all hits, then require avoidance of the rest. This is $o(l^{-K})$ for large enough fixed $C'$. The total squared Fourier mass of each density is at most $l^K$. Thus the required average is $o(1)$. In particular $s=O(\sqrt l(\log l)^2)$.

### 2.2. Fixed orders and a reserve of consecutive positions

Here assume $F,G\le l^K$ and $E_k(F)+E_k(G)=o(1)$ for **each fixed** $k$. Assume also that averaging either density over any contiguous block of $u\ge\lceil\sqrt l\rceil$ bits, with all other bits prescribed arbitrarily, gives at most $C_0(l/u)^2$.

For fixed small $\delta>0$ reserve $q=\lfloor\delta l\rfloor$ low positions, all free. Add a uniform $q$-subset of the other positions to get $s=2q$. The total energy of indices meeting the reserve in at most $h$ places is bounded by $O_t(C_0\delta^{-2})$. In fact split the reserve into $h+1$ consecutive pieces as equally as possible. Each such index misses some piece. The energy of all indices missing one piece is the fair squared norm of the density averaged over the piece. It is bounded by its supremum since its mean is one.

For $|I|>k>2h$ and at most $h$ hits on the reserve, the other part of the index has size at least $k-h$. As in Section 2.1 the random extra positions leave at most $h$ hits there with probability bounded by
$$
 \sup_{v\ge k-h} v^h \exp(-\delta(v-h)/2),
$$
which tends to zero as $k\to\infty$ for fixed $\delta$. For indices through degree $k$ use the moment hypothesis first as $l\to\infty$. This proves the required $o(1)$ average for each fixed $\delta$.

We will use the same reserve for a distance estimate. Order free bits from high to low so the reserve comes last. On a good fiber the normalized conditional law has prefix probabilities at most
$$
 C_2\delta^{-2}(s/u)^2\,2^{-(s-u)},\quad
 2\lceil\sqrt l\rceil\le u\le s, \tag{3}
$$
when $u$ free bits remain unread. For $u\le q$ average on the remaining consecutive block. For $u>q$ average over the reserve first. The factor from normalization is at most two.

## 3. Finding a common matching across all fibers

In a good fiber, for any two tests as in (2), look at the rectangle of their two deep negative regions on the respective supports. Zero tests are allowed. All laws in the fiber have point masses at most $2l^K/2^s$ after normalization of the original densities. We can therefore delete $\lfloor\eta_t2^s/(4l^K)\rfloor$ vertices per side while retaining at least $\eta_t/2$ mass per region.

In the quantitative case the two remaining sets have fair density $\gg_t l^{-K}$. By the bounded-difference argument of [v1.10, Section 1](sparse.md) there is a pair at distance
$$
 R=O_{K,t}(\sqrt{s\log l})=O_{K,t,c}(l^{1/4}(\log l)^{3/2}). \tag{4}
$$
In the fixed-order case condition each law further on its remaining region, costing a factor at most $2/\eta_t$ in (3). The sequential coupling in [v1.10, Section 1.1](sparse.md) gives
$$
 R=O_{C_0,t}\big(\sqrt{s(1+\log(1/\delta))}\big). \tag{5}
$$
One detail about the last bits is important. A cutoff at $2\sqrt l$ would by itself cost too much as $\delta\to0$. Use the polynomial atom bound for the final $O(\sqrt l)$ positions. In detail, the expected log likelihood ratio against fair bits on each prefix with $u$ unread is at most $\log(C_3\delta^{-2})+2\log(s/u)$ by (3). At the full length it is at most $O_{K,t}(\log l)$. The sum of the expected squared conditional bit biases through a prefix is at most half its log likelihood expectation. Coupling to fair bits with the same uniform random thresholds therefore costs $O(\sqrt{s2^{-i}(1+\log(1/\delta)+i)})$ expected disagreements on the segment that halves the unread length to about $s2^{-i}$. Stop just before fewer than $2\lceil\sqrt l\rceil$ remain. On the last $O(\sqrt l)$ positions Cauchy–Schwarz and the full-length bound cost $O_{K,t}(l^{1/4}\sqrt{\log l})=o_\delta(\sqrt s)$. Sum and couple the two laws through the same fair word. This proves (5) for each fixed $\delta$, with the leading constant independent of $\delta$.

Greedy deletion of the two endpoints gives at least $\lfloor\eta_t2^s/(4l^K)\rfloor$ disjoint short edges in each target rectangle. These are potential edges. We need one partial matching serving all requests, including requests that choose different free coordinates.

### 3.1. One random selection

Assume there are at most $\exp(l^{O(1)})$ specified supports. In the bipartite graph on two copies of the full $l$-cube joining words of distance at most $\lceil R\rceil$, let $V$ be its degree. Then $\log V=O((R+1)\log l)=o(s)$ in both cases, for fixed $\delta$ in (5). Independently mark each edge with probability $1/(4V)$ and keep it exactly when marked and no other marked edge shares an endpoint. These retained edges are a partial matching.

For any rectangle above, select from its disjoint short edges a subcollection of size at least the original count divided by $2V+1$ with no cross edges between endpoints of distinct selected edges. This is greedy, since either endpoint sees at most $V$ other matched endpoints. The retention events of this subcollection are independent, being functions of disjoint sets of edge marks. Each has probability at least $1/(8V)$ by a union bound conditional on its own mark. Thus, except with probability $\exp(-2^{s-o(s)})$, at least $J=\lfloor c_t2^s/(l^K V^2)\rfloor$ edges of this rectangle are retained, for a sufficiently small constant $c_t$. This follows from the elementary lower-tail bound for independent Bernoulli variables.

There are only $\exp(l^{O(1)})$ rectangles, even counting all choices of free set and prescribed bits. Degree-$t$ thresholds on a cube have this bound by the hyperplane counting argument of [v1.10](sparse.md). A union bound works since $s\gg\sqrt l$ in both cases. Hence one matching retains at least $J$ edges in **every** required rectangle.

### 3.2. Exact probabilities

For each good fiber consider all laws on its retained eligible edges with atom cap $1/J$. Their attainable pairs of moment vectors through order $t$, omitting the constants, form a compact convex set. If zero were outside, strict separation would give mean-zero tests $f,g$ on the two ends with $\mathbb E(f+g)>0$ for all those laws. Normalize each nonzero test separately, take the rectangle from (2) and use the uniform law on $J$ retained hits. Its expectation of the original sum is strictly negative. This contradiction gives a law with the exact moments and the cap. It can be rational by the rational linear constraints.

There is also a rational order-$t$ law on the common good $w$ with atom cap $O_t(2^{-(l-s)})$. Indeed this set has fair density $1-o(1)$. Every normalized mean-zero test has a fixed positive fraction of deep negative points there by the fair fourth-moment bound. Repeat the capped separation argument with one endpoint. Choose $w$ with this law and use the corresponding law on free bits. Both endpoint words now have order $t$ by conditioning, and the atom cap is $2^{-l+o(l)}$.

In the fixed-order case take $\delta\downarrow0$ sufficiently slowly by diagonalization. For instance, take a sequence of fixed values tending to zero, choosing successive scale thresholds so the conclusions hold at each value with vanishing relative cap loss and with the last-bit cost absorbed in (5). The leading ratio to $\sqrt l$ is $O(\sqrt{\delta(1+\log(1/\delta))})$. This proves the little-oh assertion without any assumption on moments of prescribed growing degree.

## 4. Returning to prime sums

For both versions use prefixes of length $j+2$ and also fix the lowest two positions of $x$. The $l=b-j-4$ middle bits form the cube. For each cell take the normalized density proportional to
$$
 W_d(x)=P(p_x)P((m-p_x)/d),\qquad P(v)=(\log v)\mathbf1_{v\ {\rm prime}},
$$
with $P$ zero on nonpositive and nonintegral arguments. Include $d=1$. Collect all such densities for all good centers and labels in both lists at once. There are $\exp(O(l))$ entries. Their pointwise bounds are polynomial since the cell averages are $\gg\mathfrak S(m)c_d\gg L^{-B}$ in the notation of [the sieve note](parity-tails.md).

For the quantitative claim the [model argument](digital-model.md) gives Section 2.1 on these very cells. For the fixed-order claim expand the prefix's two extra digits and the two fixed low digits into 16 characters. Apply (3) of [v1.9](permutations.md) on the old prefix through four more degrees. This gives the cell means and arbitrarily strong logarithmic accuracy in any fixed number of moments, hence $E_k=o(1)$ for fixed $k$. Use one sequence of good-center predicates, taking the required order to infinity sufficiently slowly. At each fixed stage request exponent $A+1$ in the exceptional count and increase the scale threshold until its implicit constant is absorbed by $L$. All intervals obey the same bounds for the predicate that tests the moments themselves.

For Section 2.2 fix all but any $u$ consecutive middle digits. Write $x=x_0+2^a v$ with $0\le v<2^u$. Divisibility by odd $d$ fixes one residue of $v\bmod d$. On it the two forms have slopes $2^{a+1}d,-2^{a+1}$, with exactly the same root counts at odd primes as [the v1.10 interval sieve](sparse.md). The small-prime exceptions still cost $O(z)$ by injectivity. Thus the count is $\ll 2^u\mathfrak S(m)c_d/u^2$ for $u\ge\sqrt l$. The weights cost $O(L^2)$ and division by the cell mean gives the asserted bound. This uses a consecutive block at **any** location.

Finally write the full word from high to low as $(a,h,e,u,v)$, where $a$ has length $j$, $h,e$ are bits, $u$ is the middle word and $v$ the two low bits. Interchange $(a,0,e,u,v)$ and $(a,1,e,u',v)$ for each matched pair $(u,u')$. Fix unmatched words. For each prescribed input cell use the matching in the appropriate orientation between its $d$-support and the paired cell's 1-support. Mix the input cells uniformly. The output cells are also uniform. The order and probability assertions follow. The Hamming distance increases by just one. As in v1.10 the unchanged bit $e$ gives the two displacement bounds in Section 1.

The construction is existential. It changes the probabilities with the request and imposes no requirement that every three-factor starting word succeed.

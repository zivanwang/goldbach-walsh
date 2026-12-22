# Prime pairs and triples differing in exactly two binary positions

**Research draft · v1.10.** [中文导读](zh-v110.md) · [Adaptive moves](adaptive.md) · [Transfer in a fixed equation](sparse.md)

## 1. A separate prime question

For context, Shi, Luca and Solé prove that there are infinitely many prime pairs differing in at most two digits and give stronger clustering results in [*On the proximity of large primes*](https://arxiv.org/abs/1711.05793). Here we ask for the low-order distribution of the endpoints, including after restricting which bit positions may change. No novelty claim is intended.

Use $N=2^b$, $p_x=2x+1$ for $0\le x<N$, and fix a unit residue $s$ modulo 3. Let
$$
 C=\{x:p_x\ \text{prime},\quad p_x\equiv s\bmod3\}.
$$
Let $k=2$ or 3. Choose any set $J$ of at least $\alpha b$ bit positions, for fixed
$$
 1\ge\alpha>\frac{2(k-1)\log 2}{3}.
$$
For each fixed $t$, for all sufficiently large $b$, we claim an exchangeable probability law on $k$ distinct members of $C$ exists with the following properties.

* Every member differs from a common center word in a single position in $J$. Each two members differ in exactly two positions, both in $J$.
* Each of the $k$ marginal laws makes every choice of at most $t$ bit positions jointly uniform. The probabilities can be positive rational numbers on all the ordered tuples with distinguished center in this construction.
* A given position has probability $O_{\alpha,k}(1/b)$ of being among the $k$ used positions. Every single endpoint word has marginal probability $O_{\alpha,k}(1/|C|)$.

Constants in these two bounds are independent of fixed $t$. The starting width may depend on it. The bits concern $x$ throughout, omitting the final 1 of $p_x$.

For pairs one can choose just the upper half of the bits since $2\log2/3<1/2$. The numerical prime gaps are then at least $2^{1+\lfloor b/2\rfloor}$. For triples one can omit the lowest $\lfloor b/20\rfloor$ bits since $4\log2/3<0.95$. Thus the prime part of a two-bit move can be studied without any fixed gap. There is **no condition on a complementary summand** in this result.

## 2. Input on single prime words

Write $U$ for fair probability on the whole cube and $U_C$ for uniform probability on $C$. We use
$$
 |C|\sim \frac{N}{b\log2},\qquad U_C g^2=1+o(1)
 \quad(Ug^2=1,\ \deg g\le d)
 \tag{1}
$$
uniformly at every fixed $d$. Indeed [the binary prime progression estimate](sieve.md) at modulus 3 gives the size main term with log weight and arbitrary logarithmic saving in the nonconstant characters through degree $2d$. The coefficient absolute sum of $g^2$ is $O_d(b^d)$ by Parseval and convolution. This also bounds its supremum. Discarding $p_x<N/b^{d+4}$ has negligible effect even after replacing the log weight there by $\log N$. On the rest $\log p_x=(1+o(1))\log N$. This proves (1).

Write $B=\{y:p_y\not\equiv s\bmod3\}$. Then
$$
 N^{-1}\sum_{y\in B}g(y)^2=2/3+o(1)
 \tag{2}
$$
in the same normalization. This follows by expansion into the two nonzero frequencies modulo 3. Each bounded-degree Walsh sum at such a frequency is bounded by a constant depending on the degree, by the geometric product argument in [Section 5](adaptive.md).

## 3. Counting one-bit neighbors with weights

For each center word $y$ take all neighbors $x\in C$ obtained by flipping one bit in $J$. Call their count $d_y$. There are $|J||C|$ incidences, and all contributing centers are in $B$ because a bit flip changes the residue modulo 3. Keep the centers with $d_y\ge k$. Put mass $d_y/(|J||C|)$ at each kept center and there sample an ordered tuple of $k$ distinct neighbors uniformly, without replacement. Denote this subprobability on center-tuples by $\sigma$ and any of its identical endpoint marginals by $\mu$. The discarded centers use at most $k-1$ incidences each.

For a polynomial $g$ as in (1), let $x^{(i)}$ denote the word with bit $i$ flipped. The cost of changing from endpoint to center satisfies
$$
 \frac1{|J|}\sum_{i\in J} U_C(g(x)-g(x^{(i)}))^2
 \le (1+o(1))\frac{4d}{|J|}.
 \tag{3}
$$
Indeed each difference has bounded degree, and in fair mean square summing over all bits counts each Fourier square with multiplicity $4|S|$. This proves (3) by (1). Cauchy–Schwarz and the triangle inequality now show that the averaged absolute difference of the **squares** over all incidences is $o(1)$ as well. This bound applies also to any subcollection without renormalizing.

Thus the endpoint square mass lost at discarded centers is at most
$$
 \frac{k-1}{|J||C|}\sum_{y\in B}g(y)^2+o(1)
 \le\frac{2(k-1)\log2}{3\alpha}+o(1).
$$
Using (1), set $a=1-2(k-1)\log2/(3\alpha)>0$. Then
$$
 a-o(1)\le\mu g^2\le1+o(1)
 \tag{4}
$$
at each fixed degree, with constants independent of degree.

## 4. Keeping a common law on the tuples

For $\deg f\le t$, $Uf^2=1$, let $A_f=k^{-1}\sum_{j=1}^k f(x_j)$ on a tuple. By (3), the integral under $\sigma$ of $\sum_j |f(x_j)-f(y)|$ is $O_{t,k,\alpha}(b^{-1/2})$. The positive and negative part functions are Lipschitz. Consequently the integrals of $(A_f)_\pm$ and of $f_\pm(x_1)$ differ by $o(1)$ uniformly.

Use [the continuous transfer proposition](transfer.md) on (4). It follows that
$$
 aU f_\pm-o(1)\le\sigma(A_f)_\pm\le U f_\pm+o(1).
$$
Here and in (4) arbitrary choices of $J$ may be made along a sequence of widths. Put a multiplier in $[1/2,2/a]$ on each center-tuple. The largest attainable integral of $A_f$ is at least
$$
 2U f_+-\tfrac12 U f_--o(1)
 \ \ge\ Uf+\tfrac12 U|f|-o(1)>Uf ,
$$
since $U|f|\ge3^{-t}$ by fourth moments. Include the constant character and separate the vector of desired moments from the compact convex set of attainable vectors if absent. The displayed inequality precludes separation. Shrink the multiplier interval slightly and approximate the resulting probabilities by rational ones within the rational affine moment equations. Symmetrize over the orders of each tuple. This preserves average moments, makes all marginal laws identical, and retains the probability bounds.

Indeed the initial endpoint marginal at one word is at most $1/|C|$, and a fixed bit is used with mass at most $k/|J|$ by summing incidences for that bit. The final multiplier costs at most $2/a$ in either bound.

## 5. Hitting the same negative region

For any mean-zero degree-$t$ test with $Uf^2=1$, many such tuples have **every** member in its negative region, even before the final reweighting. In fact let $H_f=\min_j f_-(x_j)$. As above,
$$
 \sigma H_f\ge a\,3^{-t}/2-o(1),\qquad \sigma H_f^2\le1+o(1).
$$
The first inequality uses the comparison on one member and the sum of the absolute changes through the center. The second follows by taking just one member. By Cauchy–Schwarz the mass with $H_f\ge a3^{-t}/4$ is at least $a^2 9^{-t}/32$ for large $b$. The single-word bound then gives at least that fraction of $|C|$ distinct possible first members. The inequality holds for every test with the same starting measure, though the selected tuples may depend on the test.

The proof relies on the earlier analytic prime estimate and continuous transfer, which should be reviewed independently. This result alone cannot select prime complements of a prescribed sum.

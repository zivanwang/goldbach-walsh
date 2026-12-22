# A sparse adaptive matching that works for many centers at once

**Research draft · v1.10 · 22 December 2026.** [中文导读](zh-v110.md) · [Sharp finite moves](adaptive.md) · [Earlier short-window estimate](permutations.md)

## 1. Combinatorial statement

In two copies of the $l$-dimensional sign cube consider a prescribed list of subsets on each side, at most $\exp(l^D)$ per side for a fixed $D$. Fix $t\ge1$ and $K>0$. Suppose each listed set supports a probability law having exactly fair joint signs on all choices of at most $4t$ coordinates, with each individual word of probability at most $l^K/2^l$.

For sufficiently large $l$ there is **one partial one-to-one matching** between the copies, usable for every pair of listed sets. Its edges have Hamming length at most
$$
 R=\left\lceil\sqrt{2l\log(4/\rho)}\right\rceil,\qquad
 \rho=9^{-t}/(16l^K).
$$
For any selected left and right set, some law on the matched edges between them makes both endpoint words separately order $t$. The weights can be rational with maximum individual edge probability $2^{-l+o(l)}$ or less. The same matching supports every request, with different probabilities. The matching can depend on the list. The proof gives existence, with no claim of efficient computation in the bit length.

### Why negative regions suffice

Test each copy by a mean-zero Walsh polynomial $f$ of degree at most $t$, normalized by fair second moment one. In every set on its side the underlying order-$4t$ law puts probability at least $9^{-t}/16$ on $f\le-3^{-t}/4$, by [the fourth-moment argument](transport.md). Explicitly the fourth moment is at most $9^t$, hence the first absolute moment is at least $3^{-t}$ by interpolation. Half is on the negative side. Remove the shallow part and apply Cauchy–Schwarz. The atom bound implies that the deep negative part of the set contains at least $\rho 2^l$ words. Include the entire set as the test region for the zero polynomial.

Suppose a partial matching hits every rectangle formed by one such region on each side. Fix two sets. Attach to each edge between them the concatenated lists of nonconstant characters through degree $t$ at the two ends. If the origin were outside their convex hull, there would be polynomials $f,g$ with zero fair means, at least one nonzero, such that every edge satisfies $f(x)+g(y)>0$. Normalize the nonzero tests separately to find a simultaneous hit. At that edge the original sum is negative, a contradiction. Hence there is a probability law on the edges with both required marginals. A rational law follows by rational linear algebra, for example on an affinely independent supporting simplex.

Only $\exp(l^{O(1)})$ rectangles need to be hit. Indeed a degree-$t$ threshold in $l$ bits uses $d=\sum_{j=0}^t\binom lj$ coefficients. The at most $2^l$ evaluation hyperplanes cut the parameter space into at most $\sum_{i=0}^d\binom{2^l}{i}$ open regions, by adding the hyperplanes one at a time and inducting in dimension. A threshold with ties assigned to one side can be perturbed in its constant on the finite cube. Intersecting with the fixed lists and taking pairs preserves the asserted bound.

### Why a short matching hits all rectangles

Put $N=2^l$. Any two cube sets each of size at least $\rho N/2$ have points at Hamming distance at most $R$. In fact let $h$ be distance to the first set and expose the bits of a uniform word. At each exposure the conditional expectation has increments $\pm a$ with $|a|\le1/2$ by pairing completions. The conditional exponential moment is at most $\exp(\lambda^2/8)$ by the series for the hyperbolic cosine. Multiplication and exponential Markov give upper and lower tails at displacement $u$ bounded by $\exp(-2u^2/l)$ each. Since $\Pr(h=0)\ge\rho/2$, its mean is at most $\sqrt{l\log(2/\rho)/2}$. The upper tail beyond $R$ is then less than $\rho/2$. This proves the distance claim.

On the bipartite graph joining all words at distance at most $R$, let $V=\sum_{i=0}^{R}\binom li=2^{o(l)}$ be the degree. Sequentially choose edges uniformly among those with both endpoints unused, for up to $\lfloor\rho N/8\rfloor$ steps. At every step a given target rectangle has at least $\lfloor\rho N/4\rfloor$ edges left. To see this, greedily find that many disjoint edges inside its unused portion by the preceding distance claim. The process leaves more than $\rho N/2$ available on each side even during this auxiliary greedy construction.

Thus at each draw, conditional on the past, the probability of hitting a specified rectangle is at least $\rho/(8V)$. Split the draws into full blocks of
$$
 Q=\lceil 8V l^E/\rho\rceil
$$
steps for a sufficiently large fixed $E$. A block misses a given rectangle with probability at most $\exp(-l^E)$. A union bound over rectangles and at most $N$ blocks shows that some matching hits them all **in every block**. There are $2^{l-o(l)}$ full blocks. For each request take a rational law from each block as above and mix the blocks uniformly. Each edge belongs to one block only. This proves the statement.

### 1.1. A square-root improvement from interval information

Read the bits in a fixed order. In addition to the hypotheses of Section 1, assume that the same witness laws $\mu$ satisfy
$$
 \mu(\text{specified first }l-h\text{ bits})
 \le C_0(l/h)^a\,2^{-(l-h)},\qquad
 \lceil\sqrt l\rceil\le h\le l \tag{P}
$$
for fixed $C_0\ge1$ and $a\ge0$. Then the matching in Section 1 can have **all its edges of length at most $O_{t,C_0,a}(\sqrt l)$**. The atom cap is still used for the number of disjoint choices. In the arithmetic application (P) will follow from an elementary upper sieve.

Here is the key distance argument. Set $\eta=9^{-t}/16$. For any event of $\mu$-mass at least $\eta/2$ let $\tau$ be the conditional law. It satisfies (P) with $C_0$ multiplied by $2/\eta$. Couple $X\sim\tau$ to a uniform word $U$ by reading the bits successively. At each step use a fresh independent uniform number in $[0,1]$ with thresholds $p_i$ and $1/2$, where $p_i$ is the conditional probability of the next bit of $X$ given its past. Then
$$
 \mathbb E\,\mathbf 1_{X_i\ne U_i}=\mathbb E|p_i-1/2|.
$$
For each allowed $h$ the expected log likelihood ratio of the first $l-h$ bits against fair bits is at most $\log(2C_0/\eta)+a\log(l/h)$ by (P). Expanding the log along prefixes gives
$$
 2\sum_{i=1}^{l-h}\mathbb E(p_i-1/2)^2
 \le \sum_{i=1}^{l-h}\mathbb E\big[p_i\log(2p_i)+(1-p_i)\log(2-2p_i)\big]
 \le\log(2C_0/\eta)+a\log(l/h).
$$
As usual $0\log0=0$. The first inequality follows by differentiating twice. For $h_j=\lceil l/2^j\rceil$, use the segments ending at $l-h_j$ starting immediately after $l-h_{j-1}$, $j=1,2,\ldots$, stopping at the last $h_j\ge\lceil\sqrt l\rceil$. Cauchy–Schwarz bounds the expected number of mismatches on segment $j$ by $O(\sqrt{l(j+1)/2^j})$. Sum the convergent series and allow every one of the $O(\sqrt l)$ remaining bits to disagree. This gives $\mathbb E\,{\rm dist}(X,U)=O(\sqrt l)$.

For two such conditional laws, take the **same uniform word** in the two couplings, sampling their other ends conditionally given it. The triangle inequality gives a pair at distance $O(\sqrt l)$. This conclusion persists during the greedy procedure. A target sign region has witness mass at least $\eta$, and removing fewer than $\rho N/2$ words costs at most $\rho l^K/2=\eta/2$. Both the main draws and the auxiliary disjoint-edge argument together remove fewer than this many words per side. We can therefore repeat the entire block construction with radius $\lceil C_1\sqrt l\rceil$ for a sufficiently large fixed $C_1$. The ball volume remains $2^{o(l)}$. This proves the improvement.

## 2. One rule per scale for the three-factor problem

We give a proposed application of Section 1, conditional on the **prefix estimate (3)** in the [v1.9 research draft](permutations.md). Its derivation, including the application of [Matomäki, Radziwiłł, Shao, Tao and Teräväinen, Theorem 1.1(ii)](https://arxiv.org/pdf/2411.05770#page=4), needs independent review. Only low-degree tests are used here.

Write $X=2^k$, $M=X/2$, $b=k-2$, $L=\log X$, $p_x=2x+1$ for $0\le x<2^b$. Fix an integer $t\ge1$, constants $A,B,C>0$ and $0<\epsilon<2/3$. Put $j=\lceil C\log_2 L\rceil$.

**Claim under that estimate.** For every sufficiently large scale there is a single involution $g$ of the entire $b$-cube with the following properties.

* The highest $j$ bits never change. Every word moves in at most $O_{t,B,C}(\sqrt b)$ bit positions.
* In **any** interval of length $H\ge X^{1/3+\epsilon}$ in $[X,2X)$, all but $O(H L^{-A})$ even centers $m$ have the property below for **every** odd $d\le L^B$ which is the product of two primes, possibly equal, with $(m,d)=1$.
* There is a probability law on $x$ for which $x$ and $g(x)$ each separately have order $t$, and on its support
$$
 m=p_x+d r=p_{g(x)}+q',\qquad p_x,r,p_{g(x)},q'\ \text{prime},
$$
$$
 M/2^{j+2}<|p_{g(x)}-p_x|<3M/2^{j+2}.
$$
  The probabilities may be rational with each atom at most $2^{-b+o(b)}$.

For $B>2$ the list of labels is eventually nonempty at every center, by taking the square of some odd prime up to $L^{B/2}$ not dividing $m$. Such a prime exists by the prime number theorem since their product exceeds $2X$.

The rule is independent of the center, the interval and the label. The **law** can depend on the center and label. The prime gap on its support tends to infinity. Freezing the high bits bounds the relative movement even while avoiding all bounded gaps. The proof is existential. It does not give a short description of $g$, nor does it send every eligible starting word to a prime pair.

### 2.1. Selecting the sets once for the whole scale

Use $j+2$ prefix bits and $l=b-j-2$ suffix bits. Let $P$ be the logarithm on primes and zero on all other real arguments. On each prefix consider the function
$$
 W_d(x)=P(p_x)P((m-p_x)/d),
$$
using the allowed labels and also $d=1$. Call an even center good if, on every prefix and for every such label, the following holds for every suffix character $\chi_S$ through degree $8t$, including the constant.
$$
 \left|\sum_{x\ {\rm in\ prefix}}W_d(x)\chi_S(x)
 -\mathbf 1_{S=\varnothing}2^{l+1}\mathfrak S(m)c_d\right|
 \le X L^{-F},\qquad F=B+C+10t+20 .
$$
Here
$$
 \mathfrak S(m)=\prod_{p\ {\rm prime}}
 \frac{1-|\{0,m\}\bmod p|/p}{(1-1/p)^2},\qquad
 c_d=\frac1d\prod_{p\mid d}\frac{p-1}{p-2},\qquad c_1=1,
$$
with the second product also over primes. This predicate does not refer to a window. The cited prefix estimate with one extra power of logarithmic precision implies the required bound for the count of failures in **each** interval. Two additional prefix digits only split each old interval into four, retaining the same prefix proof. Equivalently one may expand the indicator of those two bits in four characters and use the old estimate through degree $8t+2$ with two extra logarithmic powers.

At a good center the uniform suffix average of $W_d$ is $\gg L^{-B}$, since $\mathfrak S(m)$ is bounded below by a positive constant for even $m$, $c_d\ge1/d$, and $X/2^l=O(L^C)$. Normalize the weights to a probability $\nu$. Each atom is $O(L^{B+2}/2^l)$. All nonconstant moments through degree $8t$ are $O(L^{B+C-F})$.

Let $v$ be the vector of characters through degree $4t$ beginning with the constant and $G=\mathbb E_\nu vv^\top$. Its difference from the identity has maximum absolute column sum $O_t(l^{4t}L^{B+C-F})=o(1)$ by symmetric difference. Multiply $\nu$ by $v^\top G^{-1}e_0$. The multiplier is uniformly $1+o(1)$ by the inverse series, and the new law satisfies $\mathbb E v=e_0$ exactly. It has atom bound $l^{B+4}/2^l$ for large $l$.

Put **all** these suffix supports for the scale onto both lists of Section 1. Their number is at most $O(X L^{B+C})$ per list, well within the permitted bound. Take the matching given by Section 1 once.

### 2.2. Why the arithmetic sets have the extra prefix bound

We prove (P) with $a=2$ for the corrected laws above. Read suffixes from high to low. A specified first $l-h$ bits gives an interval of $2^h$ consecutive $x$, where $\sqrt l\le h\le l$. We claim the number of words in this interval with $W_d>0$ is
$$
 \ll \frac{2^h}{h^2}\,\mathfrak S(m)c_d. \tag{4}
$$
The implicit constant is absolute for large enough scales. In particular the factors from primes dividing $m$ or $d$ will cancel upon normalization.

Since $d$ is odd, $d\mid m-p_x$ puts $x$ in one class modulo $d$. Parameterize this class by $x=x_0+d u$. The two forms in $u$ are $A+2d u$ and $B_0-2u$ with $A+d B_0=m$. The interval contains $Y=2^h/d+O(1)$ consecutive parameters and $\log Y\asymp h$ because $d\le L^B$. For each odd prime $p$ the number $\nu(p)$ of roots of the product is 1 if $p\mid md$ and 2 otherwise. Indeed if $p\mid d$, then $A\equiv m\not\equiv0\bmod p$. If $p\nmid d$ the two roots coincide exactly when $p\mid m$.

For completeness here is a Selberg upper sieve in this setting. Let $z=Y^{1/10}$. Only $O(z)$ parameters can give a positive prime at most $z$ in either form, by injectivity. For the others we forbid all the above roots through $z$. Use odd squarefree indices only, including 1. Extend $\nu$ multiplicatively, put $\delta(q)=\nu(q)/q$, $a(p)=\delta(p)/(1-\delta(p))$, extend $a$ multiplicatively, and write $G_z=\sum_{q\le z}a(q)$. By counting residue classes the number with product divisible by $q$ is $Y\delta(q)+O(\nu(q))$.

Take weights $\lambda_q$ on $q\le z$ specified by
$$
 \sum_{q\le z,\ r\mid q}\lambda_q\delta(q)=\mu_{\rm Mob}(r)a(r)/G_z,\qquad r\le z,
$$
where $\mu_{\rm Mob}$ denotes the Möbius function. Inversion over multiples gives $\lambda_1=1$ and $|\lambda_q|\le1/\delta(q)\le z$. Squaring the sum of the weights over indices dividing the product majorizes the survivor indicator. Its main quadratic form is
$$
 \sum_{q,s\le z}\lambda_q\lambda_s\delta({\rm lcm}(q,s))
 =\sum_{r\le z}\frac1{a(r)}
 \left(\sum_{r\mid q,\ q\le z}\lambda_q\delta(q)\right)^2
 =1/G_z .
$$
Use $1/\delta(v)=\sum_{r\mid v}1/a(r)$. Even the crude total counting error is $O(z^6)$, since there are at most $z^2$ terms and both the weight product and the root count are at most $z^2$. Thus the count is at most $Y/G_z+O(z^6+z)$.

To lower bound $G_z$, put $w=z^{1/16}$ and expand $\prod_{3\le p\le w}(1+a(p))$ over odd primes. Under the normalized expansion a prime is chosen with probability $\delta(p)$. The expected log of the chosen product is at most $2\sum_{p\le w}(\log p)/p\le4\log w$, using $\lfloor w/p\rfloor\ge w/(2p)$ and the prime factors of $\lfloor w\rfloor!$. Hence at least half the weight has product at most $z$. Comparing each factor with $(1-1/p)^{-2}$ gives
$$
 G_z\gg(\log z)^2\prod_{p\mid md,\ p>2}\frac{p-2}{p-1}.
$$
Indeed $(1-2/p)^{-1}\ge(1-1/p)^{-2}$ and reducing the root count from two to one costs exactly $(p-2)/(p-1)$. The unrestricted product of $(1-1/p)^{-1}$ through $w$ dominates the harmonic sum through $w$. Finally
$$
 \mathfrak S(m)=2\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)
 \prod_{p\mid m,\ p>2}\frac{p-1}{p-2}.
$$
Together with $(m,d)=1$ this proves (4).

The corrected law on the original suffix has density relative to uniform of at most $O(L^2/(\mathfrak S(m)c_d))$, using the constant-character estimate and the bounded correction multiplier. Multiply by (4) and divide by $2^l$. This yields (P) with exponent 2 since $L\asymp l$. The square-root improvement now applies to the common matching.

### 2.3. Using one matching in both directions

Write a word in high-to-low order as $(a,h,e,u)$, where $a$ has length $j$, $h,e$ are bits, and $u$ is the suffix. For each matched pair $(u,v)$, and for all $a,e$, interchange
$$
 (a,0,e,u)\ \longleftrightarrow\ (a,1,e,v).
$$
Fix unmatched words. This is an involution changing at most $1+\lceil C_1\sqrt l\rceil$ bits. The unchanged bit $e$ prevents near-cancellation of the large move by the suffix. The movement of $p$ on a used edge is $2|2^{l+1}+v-u|$, strictly between $2^{l+1}$ and $3\cdot2^{l+1}$ as asserted.

Fix a good $m$ and a label $d$. For every input prefix with $h=0$ put the source set for $d$ on the left and the destination set for 1 in the paired prefix on the right. For $h=1$ put the destination on the left and the source on the right and use the edges in reverse. Choose the law supplied in each case and mix all $2^{j+2}$ input prefixes uniformly. The output prefixes are also uniform. Conditional on either prefix the corresponding suffix has order $t$, proving the full marginal assertions and the atom bound. In addition, for each matched pair of prefixes, the same matching meets every pair of deep negative regions of the suffix tests from Section 1.

### 2.4. Scope

In v1.9 a random signed permutation was chosen for a given good center. Here the same map serves all good centers and changes a vanishing fraction of the bits everywhere. We use more freedom to select the probabilities. Positivity on every arithmetically eligible word is no longer claimed.

Section 1 alone depends on no prime estimates. Section 2 uses information about **both** arithmetic layers, including prime pairs themselves. It cannot infer the existence of prime pairs at a specified missing center from three-factor representations alone. The [finite sharp examples](adaptive.md) use different maps and are independently checkable.

## 3. The distance scale is sharp for the combinatorial assumptions

For each fixed $t,K$ there are two sets meeting the hypotheses of Section 1 with **every** cross-distance at least $c_{t,K}\sqrt{l\log l}$. Even a single edge needs this order of movement. Thus the upper bound for the universal matching has the correct order in $l$.

Partition some coordinates into $m=\lfloor l/(2r)\rfloor$ disjoint blocks of length $r=4t+1$, leaving at least half the coordinates unused. Write $Z_i$ for the product of the signs in block $i$. Under fair input these are independent fair signs. Put
$$
 T=\sqrt{K m\log l},\qquad
 A_+=\{\textstyle\sum_i Z_i\ge T\},\qquad
 A_-=\{\textstyle\sum_i Z_i\le -T\}.
$$
Conditioning the cube on either event keeps every set of at most $r-1$ bits exactly fair. Even given all the $Z_i$, each partially observed block has a free bit that can enforce its parity. Further, every Walsh character involving any unused coordinate has mean zero. This includes all characters within any fixed distance of full degree for large $l$.

Both events have probability at least $l^{-K/2+o(1)}$, hence the atom cap $l^K/2^l$ holds. To see the lower bound, take all integers $s$ of the right parity in $[T,T+\sqrt{m/\log l}]$. Stirling's formula applied to $2^{-m}\binom m{(m+s)/2}$ gives
$$
 \log\Pr(\textstyle\sum Z_i=s)
 =-\tfrac12\log m-\frac{s^2}{2m}+O(1+s^4/m^3).
$$
Summing over these $s$ gives the claimed lower bound since $m\gg\sqrt l$ here and in the variant below. Symmetry handles the other event.

A single bit flip changes the sum by at most two. Traveling from $A_+$ to $A_-$ therefore requires at least $T$ flips. The obstruction is the sign of an aggregate of **block parities**, invisible even to all the separate $4t$-bit marginals.

There is a stronger quantifier. For **any prescribed** $h(l)=o(\sqrt{l\log l})$ with $h(l)\ge0$, use
$$
 r=\left\lfloor\min\left(\sqrt l,\frac{\sqrt{l\log l}}{\max(1,h(l))}\right)\right\rfloor .
$$
Then $r\to\infty$ and $m\gg\sqrt l$. The same estimates apply and $T/\max(1,h(l))\to\infty$. The two uniform conditional laws have exact fairness at **every fixed order eventually**, have vanishing moments near the top degree and satisfy the same atom cap. Yet no edge of length $h(l)$ or less connects the sets. The sets depend on the proposed improvement $h$. This does not give one pair of sequences attaining a fixed positive fraction of $\sqrt{l\log l}$ while their order tends to infinity.

### 3.1. Sharpness also under (P)

Keep the same blocks but now take $T=\sqrt m/2$. For $S=\sum_i Z_i$, $\mathbb ES^2=m$ and $\mathbb ES^4\le3m^2$. The event $S^2\ge m/4$ accounts for at least $3m/4$ of the second moment. By Cauchy–Schwarz and symmetry each of the two tails has probability at least $3/32$. The conditional uniform laws now have density at most $32/3$ even on individual words and satisfy (P) with $a=0$. Yet all cross-distances are $\gg_t\sqrt l$ for $r=4t+1$. For a prescribed $h(l)=o(\sqrt l)$ use the growing $r$ above with $\sqrt{l\log l}$ replaced by $\sqrt l$ to obtain the analogous obstruction at every fixed order eventually.

These examples are artificial. They do not give distance lower bounds for primes. They show which improvements require more than moment and concentration information. In particular the upper sieve pays off in the upper bound, but a bound $o(\sqrt l)$ would require something extra beyond (P) and separate fixed-order uniformity.

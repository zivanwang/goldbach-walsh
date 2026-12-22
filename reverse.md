# How much coordinate coverage forces exact independence?

Research note, v1.1 · 22 December 2026 · Unrefereed, developed with OpenAI Codex. See also [isolated failures](isolation.md), [the earlier note](goldbach-pairs-v1.pdf) and [the finite checks](check_reverse.py).

There are two senses of a reverse implication here. Seeing every small pattern need not give a common distribution making them uniform. However, hitting enough relatively small faces **does** give such a distribution. A second route uses the single-probe test to count strict representations and control arbitrary real coefficients.

## 1. A converse with the correct order of magnitude

Work on the sign cube of dimension $b$, with its uniform measure $U$. Fix $1\le t\le b$. A $d$-face is obtained by leaving $d$ coordinates free and prescribing the other $b-d$. For a set $A$ write $\rho_d(A)$ for the fraction of all $d$-faces it misses. Both the free set and the outside assignment are uniformly random.

**Theorem.** If $A$ admits no $t$-wise uniform distribution then

$$
\sqrt{\rho_d(A)}\ \ge\ \frac1{2\,3^t}-
\sum_{j=1}^{\min(t,d)}2^j\binom dj
       \sqrt{\frac{\binom tj}{\binom bj}}.
\tag{1}
$$

In particular, if $d \le \frac12\sqrt{b/t}\log(1+1/(4\cdot 3^t))$, at least $1/(16\cdot9^t)$ of all $d$-faces are missed. Thus a test using only the **presence** of patterns can force the existence of exact weights. No search for weights enters the test.

**Proof.** The empty set satisfies the bound. Otherwise, separate the origin from the convex hull of the vectors of nonconstant Walsh characters of orders at most $t$ evaluated on $A$. This gives a mean-zero polynomial $f$ of degree at most $t$ strictly positive on $A$, normalized by $\mathbb E_U f^2=1$. Conversely such a separator precludes exact weights. This equivalence follows by expanding the indicators of bit patterns.

By the fourth-moment bound on page 2 of the earlier note, $\mathbb E_U f^4\le 9^t$. Interpolation gives $\mathbb E_U |f|\ge 3^{-t}$, so $\mathbb E_U f_-\ge 1/(2\cdot3^t)$, where $f_-=\max(0,-f)$.

Choose a uniform word $x$ and an independent uniform $d$-set $D$. This samples each $d$-face equally. For $J$ a coordinate set let

$$
g_J(x)=\sum_{S\supseteq J}\widehat f(S)\chi_S(x).
$$

Flipping any subset $T\subseteq D$ produces the difference $\sum_{\varnothing\ne J\subseteq T}(-2)^{|J|}g_J(x)$ by expanding the factors $1-2\mathbf1_{i\in T}$. Write $Z$ for the largest absolute change over those flips. Orthogonality gives

$$
\sum_{|J|=j}\mathbb E_U g_J^2
   =\sum_S\binom{|S|}j\widehat f(S)^2\le\binom tj.
$$

Each $J$ of size $j$ lies in $D$ with probability $\binom dj/\binom bj$. The triangle inequality followed by Cauchy–Schwarz bounds $\mathbb E Z$ by the sum on the right of (1). A face meeting $A$ contains a point with positive $f$, so $f_-(x)\le Z$ on this event. On missed faces Cauchy–Schwarz bounds the contribution to $\mathbb E f_-$ by $\sqrt{\rho_d(A)}$. This proves (1). For the simpler bound use $\binom tj/\binom bj\le(t/b)^j$ and sum the binomial expansion to obtain $\mathbb E Z\le\exp(2d\sqrt{t/b})-1$.

**Sharp scale.** For $t\ge2$ take

$$
A=\{x\in\{-1,1\}^b:(x_1+\cdots+x_b)^2>b\}.
$$

It meets every $d$-face with $d>\sqrt b$, by aligning the free signs with the sum of the fixed signs. Yet the squared sum has expectation $b$ under every pairwise uniform distribution. Therefore, for fixed $t\ge2$ the largest free dimension for which hitting every face always suffices has order $\sqrt b$. We make no claim about its optimal constant. For $t=1$ the exact largest free dimension is $\lfloor b/2\rfloor$. A separating linear form can be made nonpositive on an entire such face by fixing the $b-d$ largest coefficients in magnitude against their signs. For $d>b/2$ the positive-majority set meets every face and has a linear separator.

**What this says for primes.** If an even integer fails the weighting problem, it has many entire empty faces among its first summands. This is a propagation law inside a single binary cube. A coordinate face is not an interval of even integers. In particular the sufficient coverage condition is much stronger than prescribing $\lfloor b/3\rfloor$ bits in GN09. The asymptotic constant in the displayed sufficient bound is small, so we do not use it for the finite examples.

## 2. An actual prime support defeating a natural converse

Use $P(n)$ as on page 1 of the [earlier note](goldbach-pairs-v1.pdf). At $n=268904$ it has 1,306 words of length 16. The following counts use equal multiplicity, one per word.

| Prescribed positions | Position sets times assignments | Minimum multiplicity | Maximum multiplicity |
|---:|---:|---:|---:|
| 3 | 4,480 | 123 | 206 |
| 4 | 29,120 | 50 | 116 |
| 5 | 139,776 | 17 | 70 |
| 6 | 512,512 | 4 | 42 |

All six-coordinate projections are onto. At positions $(0,1,2,3,7,11,13)$ assignment 45 is absent, with the first listed position the low bit of the assignment. The support admits two-wise uniformity and fails three-wise uniformity. The obstruction is an integer cubic, strictly positive on all 1,306 words and with mean zero on the full cube. See [the certificate](separators.json) and [verification procedure](check_isolation.py).

At $n=24476$, the 140 words of length 12 realize every assignment on every four positions, yet admit no pairwise uniform distribution. This integer is below the GN04 cutoff. These examples disprove blanket converses even for genuine prime pairs, without refuting any of the official universal statements.

## 3. One-coordinate probes force a family of conclusions

Fix even $n\ge65536$, put $k=\lfloor\log_2 n\rfloor$ and let $P$ consist of primes in $[3,n)$. Here $P$ is a vertex set, distinct from the word set $P(n)$ above. Put $E=\{n+2i:0\le i<k\}$. For each $m\in E$ let $s_m$ count ordered pairs $p,q\in P$ with $p+q=m$, including the diagonal. Let $r_m$ count strict pairs $p<q$ and $s_*=\min_m s_m$. Thus $s_m=2r_m+\mathbf1_{m/2\in P}$.

For $S\subseteq E$ the probe distance counts vertices $p$ for which an odd number of $q\in P$ satisfy $p+q\in S$. The GN14 single-probe condition requires this number to be at least $|P|/k$ whenever $S$ is nonempty. Just its $k$ **singleton tests** give $s_*\ge |P|/k$. The rest of the tests are unnecessary for the following implication.

**Purity sandwich.** Set $A_{pq}=w_{p+q}$ for $p+q\in E$ and zero otherwise, for any nonzero real vector of weights indexed by $E$. Define $\mathcal M=\sum_{p,q}A_{pq}^2$. The reduced-purity condition is $n\|AA^\top\|_F^2<k^3\mathcal M^2$ for every such vector. Then

$$
 s_*>n/k^2\quad\Longrightarrow\quad
 \text{reduced purity}\quad\Longrightarrow\quad s_*>n/k^3.
$$

For the forward implication each sum label contributes a partial permutation matrix of operator norm at most one. Hence $\|A\|_{\rm op}^2\le(\sum_m |w_m|)^2\le k\sum_m w_m^2$ and $\mathcal M=\sum_m s_m w_m^2$. Use $\|AA^\top\|_F^2\le\|A\|_{\rm op}^2\mathcal M$. For the reverse implication place weight one at just one label. Then $\mathcal M=\|AA^\top\|_F^2=s_m$, and zero would violate strict inequality.

**Elementary size estimate.** We give details to avoid any asymptotic starting-point issue. In this range $|P|>n/k$. Take $y=30\lfloor(n-1)/30\rfloor$. Use the classical Chebyshev factorial combination

$$
F=\log_2\frac{y!\,(y/30)!}{(y/2)!\,(y/3)!\,(y/5)!}.
$$

For each prime power $p^a\le y$ the coefficient of $\log_2 p$ contributed by that power is $g(\lfloor y/p^a\rfloor)$, where
$g(j)=j-\lfloor j/2\rfloor-\lfloor j/3\rfloor-\lfloor j/5\rfloor+\lfloor j/30\rfloor$.
This is periodic of period 30 and takes only 0 and 1. Each prime contributes at most $\log_2 y$. Consequently $F\le (|P|+1)(k+1)$.

Integrating $\log_2 x$ from 1 to $u$ bounds $\log_2(u!)$ from below, and adding $\log_2 u$ gives an upper bound. Applying these estimates with the correct signs gives

$$
F\ge ay-3(k+1)-2,\qquad
a=\tfrac12+\tfrac13\log_2 3+\tfrac15\log_2 5-\tfrac1{30}\log_2 30>1.3 .
$$

Since $y\ge n-30$ this exceeds $(k+1)(n/k+1)$: after clearing denominators it suffices that $(3k-10)n>k(450+40k)$, true for $k\ge16$ by $3k-10\ge2k$ and $2^{k+1}>450+40k$.

**Consequences.** The singleton probe hypothesis forces $s_*>n/k^2$ and therefore reduced purity. It also forces $\min r_m\ge\max(k,20)$ since $2^k>(2\max(k,20)+1)k^2$ for $k\ge16$ (check the base case, then the right side grows by a factor less than two). Pages 6–7 of the earlier note now give three further consequences on the same row.

- The maximum parity bias is at most $2^{-k}$.
- Every induced parity pattern is realized on at most $2k$ vertices.
- Every nontrivial real weighted quadratic sum has maximum point mass at most $1/4$.

Even the weaker necessary count $s_*>n/k^3$ from reduced purity implies all three for $k\ge18$ by the same inequality with $k^3$ instead of $k^2$, starting at 18.

**A further implication across scales.** Suppose the singleton hypothesis holds for the starting point $n=m$ of every even target $m$ in a dyadic interval $[N,2N)$, $N=2^k$, $k\ge25$. Then $g_m$, the number of strict prime pairs summing to $m$, is greater than $(N/k^2-1)/2$, which is at least $\sqrt{18N}$. For the latter check $k=25$ by squaring and note that $2^{k/2}/k^2-2^{-k/2}$ increases thereafter.

Under any eight-wise independent fair selection of the primes, the chance that at least one of the targets is missed is at most

$$
\sum_m \frac{18}{g_m^2+5g_m+18}\le\frac12.
$$

Indeed, for fixed $m$ the strict pairs are disjoint. For each pair let $B_i$ indicate that both members are selected. Put $Z_i=(1-4B_i)/3$ and $H=1+\sum_i Z_i+\sum_{i<j} Z_i Z_j$. The terms are orthogonal because at most four pairs occur in each product. The expectation of $H^2$ and the value of $H$ when every pair is missed both equal $1+g_m/3+\binom{g_m}2/9$. Divide by the square of this value and sum the bounds. This is an implication for the large scales of the GN14 limited-independence question.

**A sharp warning about feedback.** At $n=268904$, $|P|=23552$, $\min r_m=1338$ and $s_*=2676$. Testing all 262,143 nonempty target subsets gives minimum probe distance 2,676, already reached by the first singleton. Hence the probe, purity, parity, small-witness and real-weight conditions hold here, as does six-position coverage. Three-wise uniformity still fails. Even their conjunction cannot be used as a row-by-row converse to three-wise uniformity. This does not rule out using information from several different rows or proving pairwise uniformity.

The key distinction is between the logical implications proved here and the unproved premise that every starting integer passes the probe tests. No universal Goldbach problem is claimed solved.

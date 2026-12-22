# What disjoint parity tests can detect on actual prime pairs

**Unrefereed draft · v1.11 · 22 December 2026.** [中文导读](zh-v111.md) · [Exact finite check](check_hidden.py) · [Shorter moves](subroot.md) · [Growing degree for most centers](digital-model.md)

## 1. An example that escapes every disjoint linear parity test

Take the even center $n=24476$, $b=12$, and $p_x=2x+1$ for $0\le x<2^b$. There are exactly 140 words with $p_x,n-p_x$ both prime. A single law cannot make all their pairs of bits fair. The integer mean-zero quadratic in the [standalone checker](check_hidden.py) has minimum 3 on these words. Here and below $\chi_I(x)=(-1)^{\sum_{i\in I}x_i}$, with positions numbered from the low end.

Yet for **every** family of pairwise disjoint nonempty sets of positions there is a law on at most four of the 140 words under which **each specified parity is fair**. The law can depend on the family. In particular no real linear combination of parities of disjoint blocks, of any sizes or signs, can be strictly positive on the whole support. This does not assert independence among the parity signs.

It suffices to check all partitions, by completing omitted positions with singletons. For each partition ask whether two actual words differ in an odd number of positions in every block. If so, give each probability one half. The 140 words give 3,643 distinct nonzero XOR differences. For each block the program represents the compatible differences by a bit set and intersects these as it generates the blocks. Requiring the next block to contain the first unassigned position enumerates each partition exactly once. The partition counts by number of blocks also agree with the Stirling recurrence.

| Partitions checked | Two opposite words exist | Other partitions |
|---:|---:|---:|
| 4,213,597 | 4,213,531 | 66 |

Every exception consists of one pair of positions and ten singletons. The six words 309, 321, 441, 1014, 1344, 1764 and their 12-bit complements are all in the prime-pair set. For each of the 66 pairs of positions the six words realize both signs of the pair product. Choose one of each and add their complements. Uniform probability on the four balances all singleton signs and the pair product.

Here is a separate count from the same support. For each choice of $k$ observed bits, look at all $2^k$ cells. Call a cell deficient if it has at most half of $140/2^k$ actual words.

| Observed bits | Choices | Choices with a deficient cell | Min to max deficient cells |
|---:|---:|---:|---:|
| 2 | 66 | 0 | 0–0 |
| 4 | 495 | 302 | 0–3 |
| 6 | 924 | 924 | 13–30 |
| 8 | 495 | 495 | 131–158 |

These are exact finite observations. Small cell counts alone do not diagnose failure. For instance the last line has fewer words than cells. Run `python -B check_hidden.py` with Python 3.10+ and assertions enabled. No third-party libraries are needed.

## 2. A progression lemma uniform in the parity

We give a sieve bound which does not require an asymptotic for any particular Goldbach row. All logs are natural unless the base is indicated. On an $l$-cube write $U$ for fair expectation. For an odd integer $v$ put
$$
 E_I(v)=\max_{a\bmod v}
 \left| U\,\chi_I(z)\mathbf1_{z\equiv a\bmod v}
 -\mathbf1_{I=\varnothing}/v\right|.
$$
For some absolute $c>0$ and every fixed $K$,
$$
 \sum_{v\le 2^{l/10},\ v\ {\rm odd}}\tau(v)^K E_I(v)
 \ll_K \exp(-c\sqrt l), \tag{1}
$$
uniformly for **each** $I$ of any size. Here $\tau$ counts divisors. The maximum over $I$ is outside the sum.

Write $F(\theta)=U\chi_I(z)e(\theta z)$ with $e(u)=\exp(2\pi i u)$. Expand residue indicators, cancel the zero frequency and collect reduced denominators $r>1$. The left side of (1) is at most a fixed power of $l$ times
$$
 \sum_{1<r\le 2^{l/10},\ r\ {\rm odd}}
 \frac{\tau(r)^K}{r}\sum_{a\bmod r}^{*}|F(a/r)|. \tag{2}
$$
Indeed $\tau(uv)\le\tau(u)\tau(v)$ and $\sum_{k\le Y}\tau(k)^K/k\ll_K(1+\log Y)^{O_K(1)}$ by the Euler product and the harmonic sum over primes.

For $r\le\exp(c_0\sqrt l)$ the digit product for $|F|$ has a sine or cosine in absolute value at each successive doubling of $a/r$, with arguments multiplied by $\pi$. In every $\lceil\log_2 r\rceil+2$ successive positions, at least one fraction has distance in $[1/8,3/8]$ from an integer. Indeed the distances are at least $1/r$. A distance above $3/8$ goes below $1/4$ in one step, and below $1/8$ the distance doubles until it enters the good interval. Both sine and cosine there are at most $\cos(\pi/8)$ in absolute value. Thus $|F(a/r)|\le\exp(-c_1 l/\log(2r))$. Choosing $c_0$ small enough gives (1) for these terms.

For $R<r\le2R$ beyond that cutoff,
$$
 \sum_{R<r\le2R,\ r\ {\rm odd}}\ \sum_{a\bmod r}^{*}|F(a/r)|\ll1.
$$
Split the word after $h=\lfloor l/2\rfloor$ bits. The factors are normalized Fourier sums on lengths $2^h$ and $2^{l-h}$ sampled at $a/r$ and $2^h a/r$, respectively. Each sample set is separated modulo 1 by at least $1/(4R^2)$ since all denominators are odd. For either factor $G$ of length $M$, disjoint intervals of width $\Delta=1/(8R^2)$ at the sample points bound the sum of squared samples by
$$
 \Delta^{-1}\int_0^1 |G|^2+2\int_0^1 |G G'|
 \le \Delta^{-1}/M+4\pi .
$$
Use the variation on each interval, Parseval and $\|G'\|_2\le2\pi M\|G\|_2$. Apply Cauchy–Schwarz to the two sample lists. Finally $\tau(r)^K\ll_K r^{1/2}$ and summation over dyadic ranges prove (1).

## 3. An upper sieve for nonnegative Walsh tests

Let $X=2^{b+2}$, $X\le n<2X$ even and $x$ a $b$-bit word. Write $A$ for the support of $p_x=2x+1$ prime with $(n-p_x)/d$ also prime, where $1\le d\le b^{B}$ is odd and $(n,d)=1$. In particular $d=1$ gives the true pairs. Define
$$
 \mathfrak S(n)=2\prod_{p>2}(1-1/(p-1)^2)
       \prod_{p\mid n,\ p>2}\frac{p-1}{p-2},\qquad
 c_d=\frac1d\prod_{p\mid d}\frac{p-1}{p-2},
 \qquad M=2^b\mathfrak S(n)c_d/b^2.
$$
Products here are over primes. This is a convenient count scale, with no assertion of an asymptotic constant. For any nonnegative Walsh polynomial $H$ let $W(H)=\sum_I|\widehat H(I)|$. We claim
$$
 M^{-1}\sum_{x\in A}H(x)
 \ll UH+e^{-c_2\sqrt b}W(H). \tag{3}
$$
Constants may depend on $B$. For the set of all $p_x$ prime the same bound holds with $M=2^b/b$.

Here are details of the sieve weights to control the total error. The condition $d\mid n-p_x$ puts $x$ in a single class modulo $d$. Write $x=x_0+du$. For the product of the two linear forms in $u$ take odd squarefree indices $q$ and multiplicative root counts $\nu(p)=1$ if $p\mid nd$ and 2 otherwise. This follows since the forms have slopes $2d,-2$, and at $p\mid d$ the first form is a nonzero constant modulo $p$. For one prime use $d=1,\nu(p)=1$ throughout. Use the Selberg weights of [v1.10, Section 2.2](sparse.md) with $z=2^{b/40}$. Put $\delta(q)=\nu(q)/q$, $a(p)=\delta(p)/(1-\delta(p))$ multiplicatively and $G=\sum_{q\le z}a(q)$ over the indicated indices. Explicitly
$$
 \lambda_q=\frac{\mu(q)a(q)}{\delta(q)G}
 \sum_{k\le z/q,\ (k,q)=1}a(k)
$$
on these indices, where $\mu$ is the Möbius function. Thus $\lambda_1=1$ and $|\lambda_q|\le\prod_{p\mid q}(1-\delta(p))^{-1}\le\tau(q)^2$. Squaring the divisor sum majorizes the survivor indicator. The $O(z)$ words giving a small positive prime in either form cost at most $O(zW(H))$ separately.

A least common multiple $v=[q,s]$ gives $\nu(v)$ classes of $x$ modulo $dv$. The main term in fair average is $UH/(dG)$ by the diagonalization in the cited section. There $G\gg b^2\prod_{p\mid nd,\ p>2}(p-2)/(p-1)$, or $G\gg b$ with one form by the same product proof. For each $v$ there are at most $\tau(v)^2$ ordered pairs and the total loss including the root count and weights is at most $\tau(v)^7$. Now $dv\le dz^2\le 2^{b/10}$. Apply (1) to each Walsh term, over the distinct moduli $dv$. Dividing the errors by $M/2^b$ costs just a polynomial in $b$, proving (3).

### 3.1. Consequences for arbitrary disjoint parity signs

Take disjoint nonempty position sets $I_j$, with no constraint on their sizes or arrangement. More generally it suffices that their indicator vectors are linearly independent over the two-element field. Put $Y=\sum_j a_j\chi_{I_j}$ with real $\sum a_j^2=1$. For **every** center above and all $u\ge0$,
$$
 \#\{x\in A:|Y|\ge u\}\ll M e^{-c_3 u^2}. \tag{4}
$$
Indeed the signs are independent on the fair cube. For integer $k\ge1$, $U Y^{2k}\le (2k-1)!!\le(2k)^k$ by coefficient comparison of the even power series of cosh and $\exp(v^2/2)$. Also $W(Y^{2k})\le b^k$. Use (3) and Markov with $k=\lfloor u^2/8\rfloor$ when $4\le u\le C_B\sqrt{\log b}$. The error is exponentially small in $\sqrt b$. For larger $u$ use the fair-cube estimate $2e^{-u^2/2}$ directly, absorbing the polynomial $2^b/M$ by taking $C_B$ large. Bounded $u$ follows from (3) with $H=1$.

In particular if **all** or a fixed positive fraction of the row lies on a tail going to infinity in fair standard deviations, then $|A|/M\to0$. The distance obstruction with threshold $\sqrt{K m\log b}$ on $m$ disjoint parities from [v1.10](sparse.md) cannot support an ordinary-size prime row. At a fixed number of standard deviations (4) alone does not exclude one-sided concentration. For small blocks on most rows see [the growing-degree estimate](digital-model.md).

### 3.2. Every fixed-degree squared test has bounded mass

If $|A|\ge\kappa M$, write $\sigma$ for its uniform probability. For each fixed $k$ and polynomial $g$ of degree at most $k$,
$$
 \sigma g^2\le C_\kappa U g^2. \tag{5}
$$
Indeed $W(g^2)\le W(g)^2\le(\sum_{i\le k}\binom bi)Ug^2$. The same proof works through $k=c_4\sqrt b/\log b$ for small $c_4$. A useful variant, for a density $f$ with $Uf=1$ and $f\le C(2^b/M)\mathbf1_A$, is
$$
 \sum_{1\le |I|\le k}|\widehat f(I)|^2\ll_C 1.
$$
Use (5) in its weighted form and dualize $Ufg$ by Cauchy–Schwarz.

## 4. An inverse test using only counts on observed positions

Call $A$ bad at order $t$ if it supports no probability law making every selection of at most $t$ bits jointly fair. This includes the empty set. Fix $\kappa>0$ and suppose $|A|\ge\kappa M$. Thus an unusually small row is explicitly outside this part of the argument.

**Claim.** For any fixed fraction $0<\alpha<1$, on a bad row a positive fraction of the choices of $\lfloor\alpha b\rfloor$ observed positions have a positive fraction of their patterns with counts below $(1-c)|A|/2^{\lfloor\alpha b\rfloor}$, for some $c>0$. Fractions and constants depend only on the fixed parameters. Moreover, for each $\eta>0$ one can leave a positive linear number of bits free and still have, for at least half the choices of observed positions, a positive fraction of patterns with at most $\eta$ times the average count. No single witness polynomial is needed to perform either count test.

**Proof.** By finite-dimensional separation there is a degree-$t$ polynomial $g$ of fair mean zero, fair second moment one, strictly positive on $A$. Put $f=2^b\mathbf1_A/|A|$ and $E_k=\sum_{1\le |I|\le k}\widehat f(I)^2$. If $E_{2t}$ were small, then
$$
 \sigma g\le\sqrt{E_{2t}},\qquad
 \sigma g^2\ge1-3^t\sqrt{E_{2t}},\qquad
 \sigma g^4\ll_\kappa9^t.
$$
The first two are Fourier Cauchy–Schwarz and the fair fourth-moment inequality $Ug^4\le9^t$. The third uses (5) on $g^2$. Interpolation $(\sigma g^2)^3\le(\sigma g)^2\sigma g^4$ forces $E_{2t}\ge c_{t,\kappa}>0$.

Choose a uniform set $J$ of $\lfloor\alpha b\rfloor$ positions. The sum restricted to $I\subseteq J$ retains a positive fraction in expectation, because each such small $I$ has inclusion probability at least $(\alpha/2)^{2t}$ for large $b$. By the upper bound in Section 3.2 a positive fraction of $J$ retain a fixed positive amount. On any such $J$, the normalized projection onto the retained nonconstant characters is a polynomial $h$ with $Uh=0$, $Uh^2=1$, $\sigma h\gg1$ and $\sigma h^2\ll1$. Write $r$ for the histogram on $J$ divided by its average. Then
$$
 (\sigma h)^2=(U(r-1)h)^2\le U|r-1|\,(\sigma h^2+1).
$$
Hence $U(1-r)_+=U|r-1|/2\gg1$, proving the first part since the deficit is bounded by one.

For the stronger deficit choose $J$ leaving $\lfloor\delta b\rfloor$ free, with $\delta>0$ small. Let $g_J$ be the fair conditional expectation on the observed bits. By Parseval and the union bound,
$$
 \mathbb E_J U(g-g_J)^2\le t\delta.
$$
At least half of the masks have this error at most $2t\delta$, so (5) makes the corresponding $\sigma$-error $O_{t,\kappa}(\delta)$. Put $a=3^{-t}/8$. At least $9^{-t}/16$ of the fair words have $g\le-2a$, by interpolation and Cauchy–Schwarz as in [the matching note](sparse.md). Thus for small enough $\delta$ a fixed positive proportion of observed patterns have $g_J\le-a$. Their total $\sigma$-mass is $O_{t,\kappa}(\delta/a^2)$ because $g>0$ on $A$. Taking $\delta$ small in terms of $\eta$ shows that at least half of those patterns have $r\le\eta$.

This conclusion is about a single row and exponentially large cells. It asserts a **deficit**. It leaves open emptiness of cells and the behavior of nearby even integers. If the count is abnormally small the initial alternative $|A|<\kappa M$ already applies. The finite obstruction in Section 1 illustrates why testing just disjoint parity signs would be weaker.

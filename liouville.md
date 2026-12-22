# A test for a parity obstruction at a fixed center

**Research draft · v1.8.** [中文导读](zh-v18.md) · [Fixed center with a relaxation](fixed.md) · [Four neighboring patterns](flips.md)

## 1. Ask about the full Liouville sign first

Write $X=2^k\le n<2X$, $n$ even, $M=X/2$, $b=k-2$, $L=\log X$, $x=(p-1)/2$ for an odd **prime** $p<M$. Let $\mathcal P$ be these primes, $\Pi=|\mathcal P|$, and $\lambda(m)=(-1)^{\Omega(m)}$, counting multiplicities. For even shifts $|h|\le X/16$ put
$$
 B_\sigma(h)=\{p\in\mathcal P:\lambda(n+h-p)=\sigma\},
 \qquad \sigma\in\{-1,1\}.
$$
The two classes partition all of $\mathcal P$. An order-$t$ law means that a single probability distribution on the indicated primes gives the uniform law on each choice of up to $t$ bits of $x$.

**Short-neighborhood claim.** Fix $0<\epsilon<2/3$, $A>0$, $t\ge1$ and $\eta>0$. In **every** window $X^{1/3+\epsilon}\le H\le X/16$ about any such $n$, all but $O_{A,t,\epsilon,\eta}(H L^{-A})$ even shifts $|h|\le H$ have both of the following properties.

1. Both classes have size $(1/2+o(1))\Pi$. Each has an exact order-$t$ law giving strictly positive rational weights of ratio at most $1+\eta$.
2. With equal priors and uniform sampling inside each class, no degree-$t$ polynomial threshold on all $b$ bits has success probability above $1/2+\eta$.

The same conclusions hold for the two **composite-only** classes with the primes $n+h-p$ removed, as explained below. A stronger special case for the negative sign alone can require a genuine prime complement in almost all shifts, by [Section 5](#5-keeping-exactly-one-factor). A given $h$, in particular zero, may be exceptional in any of these assertions. The word width and the first prime range stay fixed as $h$ varies.

## 2. A deterministic inverse implication, including at zero

Let $\chi_S(x)=(-1)^{\sum_{i\in S}x_i}$ and $D_t=\sum_{j\le t}\binom bj$. On any nonempty finite set of words, write $v$ for the vector of these characters through degree $t$, constant first. Under any strictly positive initial law on that set put $G=\mathbb E vv^\top$. If every nonconstant moment through degree $2t$ has absolute value at most $\alpha/D_t$ with $\alpha<1/2$, each off-diagonal entry has the same bound. Thus $\|G-I\|_{1\to1}\le\alpha$. Multiplying the initial probabilities by $v^\top G^{-1}e_0$ solves all moment equations, including total mass one, and changes each by a relative amount at most $\alpha/(1-\alpha)$. For rational initial probabilities the output is rational. For real ones we can approximate any strictly positive solution within the affine moment equations by rational solutions, by rational row reduction.

On $\mathcal P$ start with probabilities proportional to $\log p$, with $Z=\sum_{p\in\mathcal P}\log p\sim M$. Under these probabilities all nonconstant moments through any fixed degree are $O_B(L^{-B})$ for every fixed $B$, by [the prime progression estimate at modulus one](sieve.md). One needs this log weight. Removing it too early can introduce a bias of order $1/L$.

**Inverse test.** If at a given shift either class admits no order-$t$ law, then for large $X$ some $|S|\le2t$, possibly zero, satisfies
$$
 \left|\frac1Z\sum_{p\in\mathcal P}(\log p)\lambda(n+h-p)\chi_S(x)\right|
 \ \ge\ \frac1{8D_t}. \tag{1}
$$
Indeed if all the tests were smaller, both classes would have positive log mass. Dividing their nonconstant log moments by their masses gives absolute values at most
$(1/(8D_t)+o(1/D_t))/(1-1/(8D_t))<1/(4D_t)$.
The Gram argument gives both laws, a contradiction. Every bit sign has cyclic Fourier absolute sum $O(L)$ by summing a square wave on its period. By multiplication, (1) forces a dyadic frequency $0\le j<M/2$ with
$$
 \left|\sum_{p\in\mathcal P}(\log p)\lambda(n+h-p)
  e^{2\pi i j(p-1)/M}\right|\gg_t X L^{-3t}.
$$
This is a necessary condition for a **whole sign class** to fail. Failure on the prime subset alone need not imply it.

## 3. Why dense clusters of such obstructions cannot occur

Use Matomäki, Radziwiłł, Shao, Tao and Teräväinen, [*Higher uniformity of arithmetic functions in short intervals II*, Theorem 1.1(i)](https://arxiv.org/pdf/2411.05770#page=3). In the range $Y^{1/3+\epsilon'}\le T\le Y^{1-\epsilon'}$, for all real starts in $[Y,2Y]$ outside measure $O_B(Y(\log Y)^{-B})$, the Möbius function on an interval of length $T$ has all linear exponential sums bounded by $O_B(T(\log Y)^{-B})$, including sums on subintervals. Here and below arbitrary fixed $B$ are allowed.

For any fixed array $|a(p)|\le1$ on $1\le p<M$ chosen before the shift, we claim
$$
 \sum_{|h|\le H}\left|\sum_{p<M} a(p)\lambda(n+h-p)\right|
 \ll_{B,\epsilon} HX L^{-B}. \tag{2}
$$
Here $p$ may run over all positive integers. Write $\lambda(m)=\sum_{d^2\mid m}\mu(m/d^2)$, with $\mu$ the Möbius function. The terms $d>L^J$ cost $O(HX/L^J)$ in total by counting multiples up to $3X$, so fix $d\le L^J$.

Set $T=\lfloor\min(H,X^{2/3})\rfloor$. Partition the shifts into intervals of at most $T$ consecutive integers. For one such block starting at $h_0$, use blocks of $T$ consecutive $p$'s, clipping the end blocks. Then $n+h-p$ lies in an interval of length at most $2T$ per rectangle. After division by $d^2$ enclose these arguments in a length $3T/d^2$ interval with start $\asymp X/d^2$. The cited theorem applies with some fixed smaller $\epsilon'>0$. One can choose the grid offset for $p$ so at most $O_{B'}((X/T)L^{-B'})$ blocks have exceptional starts. Indeed take the full uncut blocks on a grid with random real offset uniform in $[0,T)$, restricting to integer points afterwards. A block $(y,y+T]$ gives starting point $(n+h_0-y-T-1)/d^2$. The start spacing is $T/d^2$, so this assertion follows by integration over the offset and a bounded dyadic cover. Use the trivial bound on exceptional blocks.

On a good block the sequence $\mathbf1_{d^2\mid m}\mu(m/d^2)$ restricted to the enclosing argument interval in $m$ has Fourier supremum $O_{B'}((T/d^2)L^{-B'})$, by rescaling the frequency. Multiply the inner sum by arbitrary signs in $h$. Fourier inversion for $m=n+h-p$, followed by Cauchy–Schwarz and Parseval for the two interval-supported arrays in $h,p$, costs this supremum times at most $T$. Hence each good rectangle costs $O_{B'}(T^2 L^{-B'})$ and each exceptional one $O(T^2)$. Sum over $O(H/T)$ shift blocks, $O(X/T)$ first-variable blocks and $d\le L^J$, choosing $J>B+1$ and $B'>B+J+2$. Dualizing the signs proves (2).

An immediate use permits preselection by **the sign at the original center**. Choose $a(p)$ supported on either original class, with any fixed weight bounded by one. Except for $O_A(H L^{-A})$ shifts the two new signs split that weight to within $O_B(X L^{-B})$ of half, for any fixed $A,B$. A relative statement needs original mass at least $X$ divided by a fixed power of $L$. There is no assertion that both original classes are large.

## 4. From the average to the two laws

Apply (2) to $(\log p)\mathbf1_{\mathcal P}(p)\chi_S(x)/\log X$, interpreted as zero off the primes. Use Markov's inequality and a union over $O_r(L^{2r})$ characters. Outside $O_A(H L^{-A})$ shifts each sign has log mass $Z/2+O_B(X L^{-B})$ and all its nonconstant log moments through degree $2r$ are $O_B(X L^{-B})$ before normalization, for arbitrarily large fixed $B$. The constants can depend on all fixed parameters.

Consequently for $Ug^2=1$ on the fair cube and $\deg g\le r$, the log sum of $g^2$ on each sign class is $(1+o(1))Z/2$. Indeed the Walsh coefficient absolute sum of $g^2$ is $O_r(L^r)$ by Cauchy–Schwarz and convolution. This also bounds $\sup g^2$. The part $p<X/L^{r+5}$ is negligible even if we replace every $\log p$ by $L$ there, while elsewhere $\log p=(1+o(1))L$. Thus each class has the stated size and its **uniform** law integrates $g^2$ to $1+o(1)$ uniformly in $g$.

We recall why this suffices. By [continuous transfer](transfer.md) with constants one, the two parts $f_+,f_-$ of every normalized degree-$t$ polynomial have expectations within $o(1)$ of their fair values. Multipliers in $[1-\delta,1+\delta]$ on the uniform law therefore give a maximal integral of $f$ exceeding $Uf$ by $\delta U|f|-o(1)\ge\delta3^{-t}-o(1)$ by the fourth moment bound. Choose $\delta>0$ small in terms of $\eta$. Separation, the constant moment and rational approximation give the claimed laws. The threshold conclusion follows from [the threshold transfer](thresholds.md) with the same comparison constants. For fixed tolerances both arguments use only finitely many square degrees, by contradiction with a sequence passing through successively larger degrees. Choose $r$ first and then the precision in (2).

## 5. Keeping exactly one factor

In the same window, with the same type of exceptional bound, let $G(h)$ denote first primes with $n+h-p$ prime. For every fixed square degree, uniformly at unit fair second moment,
$$
 \sum_{p\in G(h)} g(x)^2
 =(1+o(1))\frac{M}{L^2}\mathfrak S(n+h),\qquad
 \mathfrak S(m)=\prod_{\ell\ {\rm prime}}
 \frac{1-|\{0,m\}\bmod\ell|/\ell}{(1-1/\ell)^2}.
 \tag{3}
$$
In particular the uniform law on these genuine pairs passes the same square comparison, so there is an exact law as in Section 4. This step needs a prime distribution input separate from the sign estimate.

Use [Theorem 1.1(ii) of the same paper](https://arxiv.org/pdf/2411.05770#page=4) in the block argument of Section 3, now with $d=1$ and the difference $\Lambda-\Lambda^\sharp$ in place of $\mu$, where
$$
 \Lambda^\sharp(m)=\prod_{\ell<R}(1-1/\ell)^{-1}\mathbf1_{(m,\prod_{\ell<R}\ell)=1},
 \qquad R=\exp((\log Y)^{1/10}).
$$
Here $\Lambda$ is the von Mangoldt function. Use a separate fixed $Y\asymp X$ in each shift block and each **half** of $[0,M)$ for $p$. This is possible since all enclosing starts for a half vary by at most $X/4+O(T)$ and are at least $7X/16-O(T)$, so they fit in one $[Y,2Y]$. The clipped grids used for averaging offsets need only a margin $O(T)$. On exceptional rectangles the extra supremum loss $O(L)$ is harmless. Thus after multiplying by $(\log p)\mathbf1_{\mathcal P}\chi_S$, summing and taking absolute errors over shifts, replacement costs $O_B(HX L^{-B})$. Proper prime powers in the complementary variable cost at most $O(\sqrt X L^3)$ per shift.

Fix an even shift, $m=n+h$. On each half discard $p\le R$, at negligible cost. For primes $2<\ell<R$ exclude the unit residue $m$ if $\ell\nmid m$. Include the scalar model factor also at 2. Expand by inclusion–exclusion through $k_0=\lceil C\log L\rceil$ prime exclusions. The unsigned next sum bounds the error. All moduli through that step are odd and at most $R^{k_0+1}=X^{o(1)}$. For each there is one unit class, and the half indicator is $(1\pm\chi_{\{b-1\}})/2$. Hence [the progression estimate](sieve.md) applies, including to the unsigned error. Deleting the tiny primes over all these moduli still costs $X^{o(1)}$. In the main terms the truncation costs at most
$$
 \frac{1}{(k_0+1)!}\left(\sum_{2<\ell<R}1/(\ell-1)\right)^{k_0+1},
$$
apart from the mass and model normalization. Since the sum is $O(\log L)$, taking $C$ sufficiently large saves every required log power.

The local density is the product in (3) truncated below $R$. Completing it costs a relative $O(L/R)$ from primes dividing $m$ and $O(1/R)$ from the rest. This makes the density the same for both halves up to negligible errors. The fair averages of $\chi_S$ on the two halves, each weighted by $M/2$, sum to $M\mathbf1_{S=\varnothing}$. This proves the logged estimate for each character outside the stated exceptional set by Markov. Expand the square and remove the two log weights as in Section 4. This gives (3). The product is bounded below by a positive constant and is $O(\log L)$ by Mertens' theorem (split divisors of $m$ at $L$). Thus removal of $G(h)$ from $B_-(h)$ costs $o(\Pi)$ even in every fixed normalized square test, proving the composite-only assertion.

**Limit.** This controls the number of exceptional shifts in every such interval. Even if zero is the only exceptional shift, none of the averaging arguments here detects it. No conclusion for the two-prime law at every center follows.

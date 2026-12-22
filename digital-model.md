# A growing range of binary moments on most two-prime rows

**Research draft · v1.11 · 22 December 2026.** [中文导读](zh-v111.md) · [Application to matching](subroot.md) · [Odd progressions](parity-tails.md)

This is an unrefereed argument. We give the analytic dependencies and parameter choices explicitly so that the quantitative claim can be checked independently of the short-interval arguments. We make no priority claim.

## 1. Target

Use $X=2^{b+2}$, $L=\log X$, $X\le m<2X$ even and $p=2x+1$ for $0\le x<2^b$. Fix $A,B,C>0$. Take **all** odd integers $1\le d\le L^B$ coprime to $m$. Write $P(u)=\log u$ on primes and zero otherwise, including off the positive integers. Set
$$
 W_d(x)=P(p)P((m-p)/d).
$$
A cell fixes the top $\lceil C\log_2 L\rceil+2$ bits of $x$ and the bottom two bits. Let $U$ be the fair average on the remaining $l=b-O(\log b)$ consecutive middle bits. Use $\mathfrak S,c_d$ from [Section 3 of the sieve note](parity-tails.md).

**Claim.** There is $c>0$ such that outside $O_{A,B,C}(X L^{-A})$ centers the following hold simultaneously for every label and cell, with $D=\lfloor c\sqrt b/\log b\rfloor$.
$$
 U W_d=(2+o(1))\mathfrak S(m)c_d,\qquad
 \sum_{1\le |I|\le D}\left|\frac{U W_d\chi_I}{U W_d}\right|^2=o(1). \tag{1}
$$
The same assertion holds for the entire cube, including characters involving the outer bits. With the mean replaced by $2+o(1)$ it holds also for the weight $P(p)$ alone, without exceptional centers. We use ineffective constants owing to Siegel's theorem. The interval here is a full dyadic scale.

## 2. Replacing a prime weight by a periodic sieve and a possible real character

The model is of the type used by [Tao and Teräväinen](https://doi.org/10.4171/JEMS/1404). We need a particular cutoff and Fourier accuracy, so we give the estimate used here. Set
$$
 Q=\exp(\lambda\sqrt L),\quad Z=Q^2,\qquad
 C_Z(v)=\prod_{\ell\le Z,\ \ell\ {\rm prime}}\left((1-1/\ell)^{-1}\mathbf1_{\ell\nmid v}\right)
$$
where the product applies to both factors. Here $\lambda$ is a sufficiently small positive constant. Write $\chi$ for a possible primitive real exceptional character of conductor $f\le Q$, with real zero $\beta$. Put
$$
 S(v)=C_Z(v)(1-\chi(v)v^{\beta-1})\quad (v\ge1).
$$
Delete terms involving $\chi$ when there is no such character. The weights are nonnegative and $O(\log Z)$ by Mertens' product estimate. On positive integers up to $2X$ we need
$$
 \sup_{\alpha,\ y\le2X}
 \left|\sum_{v\le y}(P(v)-S(v))e(\alpha v)\right|
 \ll X\exp(-c_1\sqrt L),\quad e(u)=\exp(2\pi i u). \tag{2}
$$

**Arithmetic inputs.** Use [Tao, Notes 2, Exercises 54–55 and Theorem 62](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/) for Landau–Page, the classical progression prime number theorem and Siegel's theorem. Thus for $q\le Q$ the prime log sum up to $y\in[\sqrt X,2X]$ in a unit class $a\bmod q$ equals
$$
 \frac{1}{\varphi(q)}\int_1^y(1-\mathbf1_{f\mid q}\chi(a)v^{\beta-1})\,dv
 +O(Xe^{-c_0\sqrt L}).
$$
We can use a common exceptional term by retaining only a zero within a sufficiently small constant divided by $\log Q$ of 1. Any omitted real-zero term is absorbed in this error. Take $\lambda$ small relative to $c_0$. Prime powers and nonunit classes cost negligible errors. Below $\sqrt X$ use trivial bounds.

**A truncation used several times.** Take $k_0=\lceil\sqrt L/\sqrt{\log L}\rceil$. Inclusion–exclusion on primes through $Z$ truncated at $k_0$ has unsigned next-term error. Even when each prime has up to two forbidden residues, the main-term tail at order $k_0+1$ is bounded by
$$
 \frac{(2\sum_{\ell\le Z,\ \ell\ {\rm prime}}1/\ell)^{k_0+1}}{(k_0+1)!}
 \le\exp(-c_2\sqrt{L\log L}).
$$
For two forms this statement refers to the uniform parameter after any divisibility condition. At each order through the next, all products are $\le Z^{k_0+1}=X^{o(1)}$ and the total number of residue classes counted with multiplicities is $X^{o(1)}$. Rounding interval counts therefore costs $X^{o(1)}$. These bounds allow the fixed powers of $\log Z$ in the model and even factors $Q^{O(1)}$. For multiplying by a bounded complex function one bounds the **unsigned** remainder first.

**Major arcs.** Approximate $\alpha=a/q+\theta$, $(a,q)=1$, $q\le X/Q$, $|\theta|\le 2Q/(qX)$ by Dirichlet approximation. For $q\le Q$ the model has the same progression formula. Indeed on a reduced class modulo $v_0=[q,f]$ (take $f=1$ if absent), all its prime divisors are included in the sieve. Inclusion–exclusion on the other primes gives the constant density $1/\varphi(v_0)$ on that class as a fraction of the whole interval. Partial summation handles the decreasing real power. Averaging $\chi$ over the lifts of a unit class modulo $q$ gives zero unless $f\mid q$, by primitivity. All errors here are $O(X\exp(-c_3\sqrt{L\log L}))$. Now sum the progression estimates and use partial summation with $e(\theta v)$, losing at most $O(Q^2)$, which proves (2) on these arcs.

**Minor arcs for the prime.** For $q>Q$ use the [Vinogradov–Vaughan bound, e.g. Bell, Theorem 7](https://jordanbell.info/LaTeX/mathematics/vinogradov-estimate/), with terms $y/\sqrt q$, $y^{4/5}$ and $\sqrt{yq}$ times logarithmic factors for approximation error at most $1/q^2$. Use the usual Dirichlet choice with integer limit $\lfloor X/Q\rfloor$ so this last condition holds too. If $y<q$ the trivial bound suffices since $q\le X/Q$. This proves the required saving for the prime.

**Minor arcs for the model.** Truncate as above. Expand $\mathbf1_{a'\mid v}$ and $\mathbf1_{a'\mid v}\chi(v)$ in additive characters, with squarefree $a'\le Z^{k_0}$. For the latter term require $(a',f)=1$ since it otherwise vanishes. Before the factor $\prod_{\ell\le Z}(1-1/\ell)^{-1}$, the ordinary coefficients have magnitude $1/a'$ at fractions of denominator dividing $a'$. In the character term the magnitude at a nonzero coefficient is $1/(a'\sqrt f)$, and the reduced denominator is $r=f u$ with $u\mid a'$. These statements follow by the Chinese remainder theorem and the primitive Gauss sum of magnitude $\sqrt f$. The slowly varying factor $v^{\beta-1}$ stays outside this expansion.

Collecting a given reduced fraction of denominator $r$ therefore costs $O(L^{O(1)}/\sqrt r)$ including the sieve prefactor, by the harmonic sum over multiples of $r$ or of $u$ respectively. There are $X^{o(1)}$ distinct fractions with denominators $X^{o(1)}$. At most one is within $X^{-1/2}$ of $-\alpha$ modulo 1. All others together cost $X^{1/2+o(1)}$ by geometric sums and partial summation. For the close one, $r\ge\sqrt Q$ gives sufficient coefficient saving. If $r<\sqrt Q$, its distance to $-\alpha$ is at least $1/(qr)-2Q/(qX)\ge1/(2qr)$, since $q>Q$. Its sum costs at most $O(qr)\ll X/\sqrt Q$ before logarithms. This finishes (2).

## 3. Passing through convolution

Let $T(p)$ be the indicator of an odd $p=2x+1$ in one cell times a character on at most $D$ middle bits. Use zero outside the word range. On that range expand $T$ on the cyclic group of length $2^{b+1}$. The indicator of a contiguous interval and each bit square wave have coefficient absolute sum $O(L)$ by the geometric sum formula. The top prefix is an interval restriction and the low bits give a class modulo 8. Thus the coefficient sum is at most $(C_1 L)^{D+1}$ up to an absolute constant. The possible endpoint $p=2^{b+1}$ is outside the odd class.

By (2) the Fourier supremum of $T(P-S)$ is $\ll X\exp(-c_1\sqrt L/2)$ if $c$ in $D$ is sufficiently small. For the second variable write $P_d(v)=P(v/d)$ on multiples of $d$ in $[1,2X]$, zero elsewhere, and similarly for $S_d$. Their difference has the bound (2) by rescaling. On the first variable restrict to $1\le p<2^{b+1}$. By Parseval, using the Fourier supremum on the differences and the elementary squared norms $O(XL^2)$ on the other factors,
$$
 \sum_m |(TP)*P_d(m)-(TS)*S_d(m)|^2
 \ll X^3\exp(-c_4\sqrt L).
$$
The star is ordinary additive convolution. There are $\exp(O(c\sqrt L))$ characters and only polynomially many cells and labels in $L$. Decreasing $c$ again, Chebyshev and a union bound show that outside $O(X\exp(-c_5\sqrt L))$ centers the cell averages with each character, including the constant, change by $O(\exp(-c_5\sqrt L))$ when replacing both prime factors. One may take $c_5$ fixed first and then $c$ small enough that these errors remain exponentially small in Euclidean norm. Division by cell size costs only a polynomial relative to division by $X$. For a single prime take the zero frequency in the estimate for $T(P-S)$ directly.

## 4. Evaluation of the positive sieve model in a cell

Write $r=(m-p)/d$ and take the model to be zero off divisibility. Fixing the two low bits of $x$ fixes $p\bmod8$ and, on divisibility, $r\bmod8$ too. Write $f=f_2 F$ with $f_2\mid8$ and $F$ odd squarefree, as holds for a primitive real character. In the absence of an exceptional character use $F=1$ and omit all its terms. Let
$$
 B_0=C_Z(p)C_Z(r)\mathbf1_{d\mid m-p}.
$$
We evaluate $B_0$ alone and multiplied by any of $\chi(p),\chi(r),\chi(p)\chi(r)$.

**Nonconstant characters.** Uniformly for each nonempty middle-bit set $I$, the average with $\chi_I$ of each of these four weights is $O(\exp(-c_6\sqrt L))$. To see this, parameterize the middle word by $z$. Then $p=p_0+8z$ and $d\mid m-p$ fixes a class of $z\bmod d$. Use the truncation in Section 2 for odd prime divisors of $pr$. The root counts after parameterizing that class are exactly those of [the upper sieve](parity-tails.md). For a product $a$ of sieving primes the exclusions intersect in at most $2^{\omega(a)}$ classes modulo $da$. Split each into $F$ classes modulo $daF$ to make the character factors constant. This modulus suffices also when factors overlap since a change by $daF$ changes $r$ by a multiple of $8F$. Here $\omega$ counts distinct prime divisors.

The odd moduli $daF$ are distinct as $a$ varies and all are at most $X^{o(1)}$. Apply (1) of [the progression argument](parity-tails.md) with the divisor weight absorbing $2^{\omega(a)}$. Summing over the extra lifts costs at most $F\le Q$. Choose $\lambda$ in Section 2 smaller than the fixed saving from that argument after converting $\sqrt l$ to $\sqrt L$. The unsigned next sum and rounding errors are negligible by Section 2. This proves the assertion, including the sieve prefactors. The bound is per character. We use its sum of squares only through degree $2D$.

**Constant character.** With $Z$ fixed at the scale, first compute the ideal periodic mean, that is, the average over a complete common period of the arithmetic conditions. The actual cell mean differs by $O(\exp(-c_7\sqrt{L\log L}))$ by the same truncation and rounding, applied both to the period and to the cell. For $B_0$ the periodic mean is
$$
 \frac4d\prod_{2<\ell\le Z,\ \ell\ {\rm prime}}
 \frac{1-\nu(\ell)/\ell}{(1-1/\ell)^2}
 =(2+o(1))\mathfrak S(m)c_d. \tag{3}
$$
Indeed the 4 is from two odd numbers. The root count is 1 at divisors of $md$ and 2 otherwise. All prime factors of $d$ lie below $Z$. The missing factors from $m$ beyond $Z$ change the product by $1+O(L/Z)$. This proves (3) uniformly.

For the three signed terms consider their periodic mean relative to that of $B_0$. At each prime $\ell\mid F$ with $\ell\nmid md$, the residue of $p$ is uniform off $0,m$ modulo $\ell$. Each single Legendre sign has mean of magnitude at most $1/(\ell-2)$. The product has the same bound, since the complete Legendre sum on $p(m-p)$ has magnitude one. For example on $p\ne0$ substitute $m/p-1$ and use that $p^2$ is a square. At all other primes bound the conditional mean by one. The local averages multiply by the Chinese remainder theorem. The factor at 2 is fixed on the cell. It follows that each relative contribution has magnitude
$$
 \le\prod_{\ell\mid u}\frac1{\ell-2}\ll u^{-1/2},
 \qquad u=F/(F,md).
$$

If $F\le L^J$ with $J$ a large fixed constant, Siegel's theorem gives $1-\beta\gg_J L^{-1/2}$ and hence $X^{\beta-1}=o(1)$. Otherwise discard all $m$ with $F/(F,m)\le L^{B+2}$. There are at most
$$
 \sum_{v\mid F,\ v\le L^{B+2}}(Xv/F+1)
 \ll (X L^{B+2}/F+1)\tau(F)
$$
such centers. Choose $J>2(A+B+4)$ and use $\tau(F)\ll\sqrt F$ and $F\le Q$. This costs $O(X L^{-A})$. On all remaining centers $u>L^2$ for every allowed $d$. The exceptional term with its powers replaced by $X^{\beta-1}$ therefore contributes $o(\mathfrak S(m)c_d)$ in the constant coefficient in either case.

**The varying real powers.** It is important not to multiply a small individual error of order $1/L$ by the number of Walsh tests. Test instead against an arbitrary real polynomial $H$ of degree at most $D$ and $UH^2=1$. The nonconstant bounds for $B_0$ through $2D$ and $W(H^2)\le W(H)^2\le\sum_{i\le D}\binom li$ give $U B_0 H^2\ll\mathfrak S(m)c_d$ after reducing $c$ if necessary. Here $W$ denotes the absolute sum of Walsh coefficients. The range $p<X L^{-J'}$ has $B_0$-mass $o(\mathfrak S(m)c_d)$ for $J'$ sufficiently large in terms of $B,C$, by the trivial supremum $O(L)$ and the cell length. Thus its contribution against $H$ is negligible by Cauchy–Schwarz. Everywhere else both $p$ and $r$ are between $X$ times inverse fixed powers of $L$ and $2X$. Uniformly in $0\le1-\beta\le1$,
$$
 |p^{\beta-1}-X^{\beta-1}|+|r^{\beta-1}-X^{\beta-1}|\ll (\log L)/L
$$
by the bound for $w\exp(-w\log v)$ at $w\ge0$ and $v$ in this range. Cauchy–Schwarz against $B_0$ now makes the full error $o(\mathfrak S(m)c_d)$ uniformly over $H$.

Together, these estimates show that the model and the constant $2\mathfrak S(m)c_d$ differ by $o(\mathfrak S(m)c_d)$ in dual norm against the entire fair unit ball through degree $D$. By Section 3 the same holds for $W_d$. This is (1). For the full cube, restrict a unit test to the cells and average the estimates. The mean of the cell norms is at most one by Cauchy–Schwarz. For a single prime there is one excluded root per odd prime, the periodic mean is 2, and the complete exceptional-character average vanishes if $F>1$. The small-conductor case is covered as above. The rest of the argument only simplifies.

## 5. What happens to hidden disjoint parities?

Let $m$ be any of the good centers, including a choice depending on the scale. Take $k\to\infty$ disjoint nonempty sets of bits of maximum size $o(\sqrt b/\log b)$, and arbitrary signs $\epsilon_i$. Under the uniform law on the actual row,
$$
 \frac1{\sqrt k}\sum_{i=1}^k\epsilon_i\chi_{I_i}\ \Longrightarrow\ {\cal N}(0,1).
$$
The same holds on single primes without an exceptional set. Indeed for every fixed moment order the polynomial eventually has degree at most $D$ after taking that power, and its fair second moment after powering is bounded by the fair Rademacher moments. Thus (1) transfers all fixed moments for the log-weighted law. The fair sums have the Gaussian limit by independence and the Gaussian is moment determinate. To pass to uniform probabilities, the omitted range $p<X L^{-J'}$ has negligible relative count and weight by trivial bounds and (1), while all other log factors are uniformly $(1+o(1))L$. This gives convergence in total variation between the weighted and unweighted laws and hence the same distributional limit.

Consequently both signs and every fixed real interval of positive length have the predicted limiting probabilities. The blocks and signs can depend on the row. Larger blocks or exceptional centers are still subject to the [absolute upper-tail bound](parity-tails.md), which does not entail this limit. This large-scale argument does not supply the same growing degree in every short interval.

## 6. A consequence for a single layer: exact independence of growing order

One can use finer cells to upgrade approximate moments to **exact** joint uniformity of order $\lfloor c_8\sqrt b/\log b\rfloor$ for some $c_8>0$. Here we assert this separately for each row and label, with the same full-scale exceptional count as in (1), or for single primes. We make no growing-order claim for the two endpoints of the common matching.

Fix the Fourier and sieve savings from Sections 2–4. Instead of the original top prefix, take $h=\lfloor\nu\sqrt L\rfloor$ high bits for a sufficiently small fixed $\nu>0$, still fixing the two low bits. The cells are $2^{h+2}$ in number. Section 3 still has a single interval factor in the Fourier expansion. Its union bound and division by cell length now cost $\exp(O(\nu\sqrt L))$ extra, which can be absorbed by first choosing $\nu$ small enough and then the degree constant small enough. The new middle width is $b-h-2\sim b$, and the odd progression and truncation estimates in Section 4 are unchanged. In particular, for each of the four **constant-power** weights there, the nonconstant character estimates are still exponentially small in $\sqrt L$. Their means are still given by the same local products up to exponentially small errors. These constants need not be replaced by their limits for what follows.

Discard the cells with high-bit integer below $\lceil 2^{h/2}\rceil$. Their total fair mass is $O(2^{-h/2})$. In every retained cell $p$ varies by a relative $O(2^{-h/2})$ and $r$ by a relative $O(2^{-h})$. Fix the powers $p^{\beta-1},r^{\beta-1}$ at one point of the interval, allowing a positive real argument for the second power. The change is $O(2^{-h/2})$ uniformly, by the derivative with respect to the logarithm. Its contribution to any individual character is at most this bound times $O(U B_0)$. The cell mean remains $\gg\mathfrak S(m)c_d$. Indeed the large-conductor local bounds are uniform in the frozen powers of magnitude at most one, and in the small-conductor case both arguments exceed $\sqrt X$ on the retained cells. The one-prime case has the same assertions with constant mean scale.

It follows that in **each retained cell** the actual prime weights normalized there have individual nonconstant middle moments $O(\exp(-c_9\sqrt L))$ through degree $D$, reducing its constant if necessary. Give equal probability to the retained cells. A full-word character using a middle position has the same upper bound in absolute value. One using only outer positions has absolute expectation at most $O(2^{-h/2})$ by comparison with all cells. Thus the maximum nonconstant moment through $D$ is at most $O(\exp(-c_{10}\sqrt L))$.

Put $t_*=\lfloor c_8\sqrt b/\log b\rfloor$ with $2t_*\le D$. Form the column $v$ of all characters through $t_*$ starting with the constant, and put $G=\mathbb E vv^\top$ in this mixture. The off-diagonal entries are among the small moments. Since the dimension is $\exp(O(c_8\sqrt b))$, taking $c_8$ sufficiently small gives $\|G-I\|_{1\to1}=o(1)$ in maximum absolute column sum. The multiplier $v^\top G^{-1}e_0$ is uniformly $1+o(1)$ by the inverse series and sets the moments to $e_0$ exactly. The probabilities can be rational by approximation within the rational affine system, retaining positivity on the chosen support.

In particular, any fixed-order failure on a sequence of large centers would have to escape this growing-order result. The statement counts exceptions globally and gives no effective starting scale.

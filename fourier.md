# Switching a prime to a calibrated product in a linear phase

**Research draft · v1.8.** This lemma is for the [symmetric neighbor argument](flips.md). Its saving is summed over small moduli. Losing one small-modulus factor per progression would spoil the application with two products.

## 1. Formula

Put $L=\log X$, $T=\exp(K(\log L)^2)$ for fixed $K>0$, and $e(t)=\exp(2\pi i t)$. On $X/4\le m\le3X$ use
$$
 P(m)=(\log m)\mathbf1_{m\ {\rm prime}},\qquad
 S(m)=(\log m)\mathbf1_{m=\ell r,\ \ell,r\ {\rm prime},\
                    m^{1/4}\le\ell\le m^{\mathrm e/(3+\mathrm e)}}.
$$
Here $\mathrm e=\exp(1)$. The smaller prime is unique. For $D=S-P$, any fixed $A$ and intervals $I\subset[X/4,3X]$ we claim
$$
 \sum_{d\le T}\max_{a\bmod d}\sup_{\alpha,I}
 \left|\sum_{\substack{m\in I\\ m\equiv a\bmod d}} D(m)e(\alpha m)\right|
 \ll_{A,K} X L^{-A}. \tag{1}
$$
Nonunit classes contribute zero for large $X$. The upper endpoint of the factor range makes the continuous densities agree **exactly**.
$$
 (\log m)\int_{m^{1/4}}^{m^{\mathrm e/(3+\mathrm e)}}
 \frac{dy}{y\log y\log(m/y)}
 =\int_{1/4}^{\mathrm e/(3+\mathrm e)}\frac{du}{u(1-u)}=1. \tag{2}
$$

## 2. Off small rational arcs

Here are details to specify the strength of minor-arc input needed. For $P$ and $S$ separately, without a progression, for any fixed $J$ there exists a fixed $B$ such that a sum greater than $X T^{-J}$ in absolute value forces
$$
 1\le v\le T^B,\qquad \|v\alpha\|\le T^B/X.
$$
We give the elementary argument. For $P$ use the [threefold convolution identity](dense.md) with upper limit $3X$, ignoring prime powers at cost $O(\sqrt X L^2)$. Split the factors into dyadic boxes, at most $L^{O(1)}$ choices. If a free variable has scale $\ge\sqrt{3X}$ this is Type I. Otherwise group the variables by the rule in Section 2 there to get two lengths $\gg X^{1/3}$ with product comparable to $X$. All coefficients are bounded by a fixed divisor function times logarithms. For $S$ the two dyadic prime variables already have lengths $\gg X^{1/4}$, with product comparable to $X$. Split $\log m$ as a sum of two logarithms. At fixed smaller variable the restrictions on the other variable are an interval.

Truncate the grouped coefficients at $T^{C}$, for sufficiently large fixed $C$ depending on $J$. The lost absolute sum is negligible by the fixed divisor moment estimates and Cauchy–Schwarz. Throughout this paragraph the implicit powers of $T$ depend on $J$ and $C$. In Type I, on a scale $U\ll\sqrt X$ for the grouped variable, geometric summation and partial summation give a bound by
$$
 T^{O(1)}\sum_{u\asymp U}\min(X/U,1/\|u\alpha\|).
$$
Thus a large sum forces $\gg U/T^{O(1)}$ integers with $\|u\alpha\|\le T^{O(1)}U/X$. In Type II, with lengths $U,V$, Cauchy–Schwarz in the first variable, expansion over the second and geometric summation give a squared bound
$$
 T^{O(1)} UV\left(U+\sum_{1\le j\ll V}\min(U,1/\|j\alpha\|)\right).
$$
The first term is negligible since $V\gg X^{1/4}$. Hence a large sum forces $\gg V/T^{O(1)}$ integers with $\|j\alpha\|\le T^{O(1)}V/X$.

For either length $Z=U$ or $V$, one solution suffices if $Z\le T^{O(1)}$ with a large enough fixed exponent. Otherwise write $\rho\gg T^{-O(1)}$ for the density and $\Delta=T^{O(1)} Z/X$ for the width, so $\Delta=o(\rho)$. Two solutions differ by some $v\ll1/\rho$ with $\xi=\|v\alpha\|\le2\Delta$. If $\xi>0$, counting hits along each residue modulo $v$ gives
$$
 \rho Z\ll v(1+Z\xi/v)(1+\Delta/\xi)
 \ll Z\Delta+v\Delta/\xi .
$$
In particular $\xi\ll\Delta/(\rho^2 Z)$. The case $\xi=0$ is automatic. This proves the assertion.

Expand the progression modulo $d$ by additive characters, with coefficient absolute sum one. If no shifted frequency is large, taking $J=4$ suffices after summing over $d$. Otherwise, for the original frequency there are coprime $a_0,v$ with $v\le T^{B+1}$ and
$\alpha=a_0/v+\gamma$ modulo one, $|\gamma|\le T^{B+1}/X$. We treat this possibility separately for each progression.

## 3. Main terms and the possible real zero

Use the prime number theorem with an exceptional character and the Landau–Page theorem, for instance [Tao, Notes 2, Exercise 55 and the discussion following it](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/). Take $W=T^{B+2}=\exp(o(\sqrt L))$. For unit classes $b$ modulo $m_0\le W$ and arguments $x$ between $X^{1/5}$ and $4X$, the density for logarithmically weighted primes in partial sums is
$$
 \frac{1-\mathbf1_{f\mid m_0}\chi(b)x^{\beta-1}}{\varphi(m_0)}\,dx
$$
up to cumulative error $O(x\exp(-c\sqrt L))$. The second term is absent unless there is a possible single primitive real character $\chi$ of conductor $f\le W$ with real zero $\beta>1-c_0/\log W$, taking $c_0$ sufficiently small. Any real zero outside this range that enters the usual formula has negligible term by $L/\log W\gg\sqrt L$. For unweighted primes divide the density by $\log x$ by partial summation.

For $S$ the corresponding density is
$$
 \frac{1+\mathbf1_{f\mid m_0}\chi(b)x^{\beta-1}}{\varphi(m_0)}\,dx.
$$
Indeed sum over unit classes $a,b/a$ of the two prime variables. Linear character terms sum to zero, and the product of the two exceptional factors is $\chi(b)(\ell r)^{\beta-1}$. The change to product and smaller-factor coordinates gives exactly (2) for both terms.

To justify this integral step, partition the two prime variables into multiplicative intervals of ratio $1+\exp(-c_1\sqrt L)$ for small enough $c_1>0$. On whole boxes apply the prime estimates to each factor and freeze the log weight with error $O(\exp(-c_1\sqrt L))$. The number of boxes is $O(L^2\exp(2c_1\sqrt L))$. Together with the $W^{O(1)}$ residue costs this preserves an error $O(X\exp(-c_2\sqrt L))$ for some $c_2>0$. For boundary boxes at fixed first variable $y$, the second variable lies within relative $O(\exp(-c_1\sqrt L))$ of one of a bounded number of endpoints from product or exponent inequalities. Counting integers gives total $O(X L\exp(-c_1\sqrt L)+X^{1/2})$ before log weights since $y\ll X^{1/2}$. The integrals have the same negligible boundary cost. These estimates hold uniformly for subintervals of the product range.

Set $m_0=[d,v]$. Split into unit classes $b$ modulo $m_0$ with $b\equiv a\bmod d$ and sum against $e(a_0 b/v)$. Partially sum $e(\gamma x)$, costing at most $O(T^{B+1})$ on the errors. The ordinary densities cancel. The possible exceptional integral is bounded by $2\int_I x^{\beta-1}\,dx$ times
$$
 \frac1{\varphi(m_0)}
 \left|\sum_{\substack{b\bmod m_0,\ (b,m_0)=1\\b\equiv a\bmod d}}
 \chi(b)e(a_0 b/v)\right|
 \ll \frac{1}{\varphi(d)}\left(\frac f{(f,d)}\right)^{-1/3}, \tag{3}
$$
when $f\mid m_0$. To see the bound, factor by the Chinese remainder theorem. At a prime dividing $d$ use the trivial relative mass of a fixed unit class. At an odd prime $\ell\mid f$ not dividing $d$, the character has local conductor $\ell$ because it is real and primitive. The normalized local sum vanishes if the additive conductor is higher and otherwise is bounded by $\sqrt\ell/(\ell-1)$ by the quadratic Gauss sum. This is at most $\ell^{-1/3}$ except for boundedly many small primes. The conductor at 2 divides 8 and is absorbed in the constant. All other normalized factors are at most one.

If $f\le L^J$ with $J$ fixed, Siegel's theorem gives $1-\beta\gg_J L^{-1/2}$, so the integral is negligible. Otherwise sum (3) over $d$ using
$$
 \sum_{d\le T}\frac{(f,d)^{1/3}}{\varphi(d)}
 \ll (1+\log T)\sum_{g\mid f}\frac{g^{1/3}}{\varphi(g)}
 \ll (1+\log T) f^{o(1)}.
$$
Here $\varphi(gu)\ge\varphi(g)\varphi(u)$ and the ordinary divisor bound suffice. Choose $J$ large in terms of $A$. This proves (1), with ineffective constants. The possible exceptional term had opposite signs in the two densities. Discarding it separately on every progression without the conductor argument would require additional justification.

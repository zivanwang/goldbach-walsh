# Distribution estimates for the moduli used in the weighted sieve

**Research draft · v1.7 · 22 December 2026.** Human-directed work with OpenAI Codex. Unrefereed. [Main statement](chen.md) · [Reverse implication](parity.md) · [中文](zh-v17.md)

The level here is $n^{0.499}$ on a restricted set of moduli. The restriction is essential to the argument. We need one residue $n$ common to all moduli. It may grow with the scale. Our proof of the minor-arc estimate uses an elementary linear-phase variant of the split-modulus Cauchy argument in [Shao and Teräväinen, Propositions 6.5–6.6](https://arxiv.org/pdf/2006.05954#page=29). We give details to specify the dependence on the residue and on the extra prime factor. We do not invoke a level-$1/2$ result for arbitrary moduli with an additive twist.

## 1. Statement

Let $n$ be even, $X=2^k\le n<2X$, $M=X/2$, $N=M/2$, $b=k-2$, $L=\log n$. Put $a=1/10$, $c=3/10$, $\theta=499/1000$, $D=n^\theta$. The index $x=(p-1)/2$ runs on the $b$-bit cube for odd $1\le p<M$.

For real $E\ge1$ put a squarefree $d=p_1\cdots p_j$ in $\mathcal D(E)$ if, in decreasing order of its prime factors,

$$
 p_1\cdots p_{i-1}p_i^2\le E\quad (1\le i\le j).
$$

Include 1. This family is closed under divisors. Whenever $UV=E$ and $U,V\ge1$, such a $d$ can be written $uv$ with $u\le U$, $v\le V$. Place the prime factors in decreasing order in the two products. If neither product can take the next prime, multiplying the two strict capacity violations contradicts the defining inequality.

We use these two families, always with $(d,n)=1$.

* For the **direct** estimate use $\mathcal D(D)$ and also squarefree $d=\ell e$ with $n^a\le\ell<n^c$ prime and $e\in\mathcal D(D/\ell)$.
* For the **switched** estimate use just $\mathcal D(D)$.

Set $w(p)=(\log p)\mathbf1_{p\ {\rm prime},\, p>2}$ in the direct case. In the switched cases $w(p)$ is the multiplicity of $q=n-p$ as a product of primes, with the following conventions. Sum over ordered primes, dividing by the factorial of each interchangeable group size. Coincident primes are allowed with these weights.

| Case | Conditions on the factors | Divisor |
|---|---|---:|
| 0 | Three factors at least $n^c$ | 6 |
| 1 | First in $[n^a,n^c)$, two others at least $n^c$ | 2 |
| 2 | Two factors with $\min(l,r)\ge(lr)^{23/48}$ | 2 |

Each $w$ is supported on odd $1\le p<M$. For the direct case put $m=1$. In a switched case set $m=I/L$, where $I$ is the corresponding constant in [the volume calculation below](#5-the-switched-main-terms).

For a real Walsh polynomial $g$ of fixed degree at most $r$, normalized by the fair-cube mean $U g^2=1$, set

$$
 H_g=\sum_p w(p)g((p-1)/2)^2 .
$$

**Distribution lemma.** Uniformly in $g$ and $n$ as above, $H_g=(m+o(m))M$. For every fixed $A>0$,

$$
 \sum_d\left|\sum_{p:\ d\mid r_p} w(p) g((p-1)/2)^2
                      -\frac{H_g}{\varphi(d)}\right|\ll_{A,r} n L^{-A}.
 \tag{1}
$$

Here $r_p=n-p$ in the direct case and $r_p=p$ in the switched cases. The sum uses the corresponding family. In the underlying prime or prime-product variable the congruence is always to $n$ modulo $d$. The assertion with the actual mass $H_g$ matters. Replacing it inside (1) by just a leading asymptotic would not give the claimed accuracy.

## 2. Linear phases off the major arcs

Write $e(u)=\exp(2\pi i u)$. For any required saving $L^{-A}$, choose $H$ sufficiently large. Call $\alpha$ minor when

$$
 \|v\alpha\|>L^H/n\qquad(1\le v\le L^H),
$$

where the norm is distance to the nearest integer. We prove the sum over the indicated $d$ of the absolute twisted progression sums for $w(p)e(\alpha p)$ is $\ll nL^{-A}$. The unrestricted sum is included at $d=1$.

Below a logarithmic loss means a fixed power of $L$. All exponents in the argument can be fixed before $H$. We use the elementary divisor moment bound $\sum_{j\le Y}\tau_k(j)^h\ll_{k,h}Y(1+\log Y)^{C_{k,h}}$ for fixed positive integers. Indeed $\tau_k^h\le\tau_{k^h}$ by counting arrays of local exponents with prescribed one-dimensional marginals at each prime. The latter mean bound follows by summing over all but one factor.

### An inverse observation

Suppose at least $\rho Z$ positive integers $h\le Z$ satisfy $\|h\alpha\|\le\Delta$, where $\rho\ge L^{-C}$, $Z$ grows at least as a positive power of $n$, and $\Delta$ is at most a negative power. Two solutions have difference $v\le 2/\rho$ with $\xi=\|v\alpha\|\le2\Delta$. For $\xi>0$ count solutions in each residue class modulo $v$. The successive phases move by a signed step of size $\xi$. The number over all classes is

$$
 \ll v(1+Z\xi/v)(1+\Delta/\xi)
 \ll Z\Delta+v\Delta/\xi .
$$

Absorbing the $Z\Delta$ term gives $\xi\ll v\Delta/(\rho Z)$, hence $\|v\alpha\|\ll\Delta/(\rho^2 Z)$, also true for $\xi=0$. When $\Delta\le ZL^{C'}/n$ this contradicts minor status for large enough $H$.

### Type I

Consider a dyadic variable $m\asymp P$ with $P\ll n^{1/2}$, and an unrestricted factor $l$ on an interval subject to $ml<n$ and possibly further interval cutoffs on the product. For $d\asymp T\le D$ with $(n,d)=1$, the condition $ml\equiv n\bmod d$ either gives an empty sum or restricts $l$ to one class. Geometric summation bounds the inner exponential sum by a constant times

$$
 \min\{n/(PT),\ 1/\|\alpha md\|\}.
$$

A logarithmic weight on $l$ costs a logarithmic factor by partial summation. Coefficients on $m$ bounded by fixed divisor functions times logarithmic losses can be truncated at $L^{C_1}$ with arbitrarily small logarithmic error by the divisor moment bound and the first trivial estimate. If there is insufficient saving, at least $PT/L^{O(1)}$ pairs satisfy $\|\alpha md\|\le L^{O(1)}PT/n$. The divisor moment bound and Cauchy–Schwarz give $PT/L^{O(1)}$ distinct products. For $PT$ small one can simply take one such product if $PT$ is polylogarithmic. More generally the inverse observation works as soon as $\rho Z\ge2$ and $\Delta=o(\rho)$, conditions met here unless $PT$ is polylogarithmic. Use $PT\ll n^{0.999}$.

### Type II

Consider $m\asymp P$, $l\asymp Q$ with $PQ\asymp n$ up to logarithmic factors, $P\ge Q$ and $P\ll n^{2/3}$ for the direct case. For the switched case it is enough that $P\ll n^{4/5}$. The product is restricted to an interval below $n$. Coefficients on each variable are bounded by a fixed divisor function times a logarithmic loss. We may assume both coefficients are bounded by $L^{C_1}$, choosing $C_1$ in terms of the desired saving. For the discarded part use Cauchy–Schwarz and the divisor moments on the rectangle. In detail the number of admissible moduli per pair is at most $\tau(n-ml)$, and

$$
 \sum_{m,l:\,ml<n}\tau(n-ml)^h
 \le\sum_{j<n}\tau(j)\tau(n-j)^h\ll_h n L^{O_h(1)} .
$$

The number of pairs with either coefficient too large is arbitrarily small on the logarithmic scale by increasing $C_1$. Hölder with the fourth moments of the coefficients and the divisor count gives the assertion.

Take $V_0=\max(1,P/\sqrt n)$ and $U_0=D/V_0$. Factor each modulus once with $u\le U_0$, $v\le V_0$. In the direct case with an extra prime $\ell$, put it in $u$ first, possible since $U_0\gg n^{\theta-1/6}>n^c$ for large $n$. Apply the two-product rule to the remaining capacities. In dyadic blocks $u\asymp U$, $v\asymp V$ put

$$
 R=P/(UV^2),\qquad K=Q/U.
$$

Both are at least $n^{0.001}/L^{O(1)}$ up to constants, by the choices of the capacities. To take absolute values over moduli, attach coefficients of modulus at most one to the chosen $(u,v)$, zero on unused pairs. Denote this dyadic sum by $T$.

Apply Cauchy–Schwarz over $(u,m)$, absorbing the first coefficient. Expand the square over $v,v',l,l'$ and bound the resulting $m$-sums in absolute value. If $h=(v,v')$, compatibility forces $l\equiv l'\bmod uh$ since $m$ is a unit. Conversely only an upper bound is needed. The allowed $m$ form at most one progression of step $uvv'/h$ on an interval, because $u$ is coprime to $vv'$ and both residues are units. Thus $|T|^2$ is bounded by $PU L^{O(1)}$ times the sum of these progression bounds.

The reference size of this last sum is $Z_0=UV^2 Q K R$, so $PUZ_0=(PQ)^2$. For $l=l'$ use the trivial bound $O(Rh)$ and $\sum_{v,v'}(v,v')\ll V^2 L$. This costs $O(Z_0 L/K)$. For $l\ne l'$ and $h>G$, a large logarithmic power, use $O((V/h)^2)$ pairs $v,v'$ at given $h$, $O(QK/h)$ pairs $l,l'$, and $O(Rh)$, giving $O(Z_0/G)$.

For the rest write $l-l'=uhk$ with $0<|k|\ll K$. The geometric step in the phase is exactly $\alpha u^2 vv'k$. The total here is

$$
 \ll Q\sum_{u,v,v',\,1\le k\ll K}
        \min\{G R,\ 1/\|\alpha u^2 vv'k\|\}.
$$

If the required logarithmic saving fails, after taking $G$ sufficiently large, at least $UV^2 K/L^{O(1)}$ quadruples have norm $\le L^{O(1)}/R$. For $U$ larger than a sufficiently large logarithmic power, pair distinct values of $u$ by Cauchy–Schwarz at the same $(v,v',k)$. This yields $\gg U^2V^2K/L^{O(1)}$ pairs. The multipliers

$$
 j=|u-u'|(u+u')vv'k\ll Z=U^2 V^2 K
$$

have multiplicity at most $2\tau_5(j)$, so there are $Z/L^{O(1)}$ distinct values. For smaller $U$ use the original $u^2vv'k$ directly with the same result up to logarithmic factors. Since $ZR=PQ$ and $Z\ge K$, the inverse observation contradicts minor status. This proves the Type II bound. The proof uses a common residue for all the moduli, and its size has played no role.

### Reduction to the two types

For the direct variable use the convolution identity, valid through $n$,

$$
 \Lambda=\sum_{j=1}^3(-1)^{j-1}\binom 3j
    \mu_0^{*j}*\mathbf1^{*(j-1)}*\log,\qquad
 \mu_0(d)=\mu(d)\mathbf1_{d\le n^{1/3}}.
$$

Indeed $(\mathbf1*\mu_0-\mathbf1_{\{1\}})^{*3}$ vanishes there. Convolve with $\Lambda$ and use $\mathbf1*\Lambda=\log$. Removing prime powers and 2 costs $n^{1/2+o(1)}$ even summed over moduli, by the elementary bound $\tau(n-j)\ll_\varepsilon n^\varepsilon$.

Divide each variable into dyadic intervals. Boxes whose product of lower endpoints is below $n/L^B$ for a sufficiently large fixed $B$ cost arbitrarily little on the logarithmic scale, by divisor moments for $j$ and $n-j$ as above. If a variable has lower endpoint at least $\sqrt n$ it is unrestricted except for an optional logarithm and we have Type I. Otherwise, if a variable has lower endpoint at least $n^{1/3}$ take it as one group. If none does, multiply variables just until crossing $n^{1/3}$. Both resulting group lengths are $O(n^{2/3})$ and Type II applies with the longer group first. One can subdivide grouped ranges into boundedly many dyadic pieces. All coefficient bounds used above follow from divisor counts.

In a switched case the prime-product boxes constructed below have all factors at least $n^a$ for large $n$. For the triples, group a largest scale factor by itself. Its upper endpoint is $O(n^{1-2c}+n^{1-a-c})$, and the other two together are $O(n^{2/3})$ by maximality. The two balanced factors are each $O(n^{25/48})$. These are Type II boxes for the switched moduli. Since $p=n-q$ the phase in the product is $-\alpha$ up to a constant.

## 3. Untwisted distribution in progressions

We record an auxiliary approximation with arbitrarily strong logarithmic accuracy. Define the density $\rho(p)$ on $0<p<M$ to be 1 in the direct case. For a switched product of $j$ factors put $\xi=\log(n-p)/L$ and

$$
 \rho(p)=\frac1{Lh}
       \int \frac{dt_1\cdots dt_{j-1}}{t_1\cdots t_j},
 \qquad t_j=\xi-\sum_{i<j}t_i .
 \tag{2}
$$

Here $h$ is the divisor in the table, and the domain is precisely its inequalities on the exponents $t_i$ of the factors, using $\xi$ in place of the total exponent. In particular, in case 2 both exponents must be at least $23\xi/48$. For $j$ primes integrated with measures $dx_i/\log x_i$, fix their product $n-p$ and use the first $j-1$ logarithmic exponents as coordinates. The resulting density in $p$ is (2), including the stated division by $h$.

For moduli $d\le n^{0.4995}$ use the direct variable $p$ or the switched variable $q=n-p$, respectively. For any interval in $0<p<M$, the sum of $w(p)$ in a **unit** progression of that variable modulo $d$ equals the integral of $\rho(p)$ over the interval divided by $\varphi(d)$, with total absolute error over $d$ of $O_A(nL^{-A})$. The bound allows the maximum over unit residues. It is uniform in the interval. We only need a common interval at each application.

Directly this is [Bombieri–Vinogradov, Theorem 17 of Tao's Notes 3](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/), with powers removed at negligible total cost. A maximum over endpoints, if desired, follows from a logarithmic mesh with a finer saving and monotonicity. For the switched case we detail the argument, also validating the box approximation used above.

Use multiplicative boxes of ratio $1+L^{-B}$ in the individual prime variables, starting at the fixed thresholds when convenient. There are only logarithmically many boxes in the sense $L^{O(B)}$. Boundary boxes along a product cutoff contribute products in intervals of total length $O(n L^{-B})$. The number of ordered representations per integer is bounded by $j!$. Summed over progression errors, this gives $O(n L^{1-B}+n^{0.4995})$ by counting integers in each progression. For a boundary in one individual factor at scale $Y\gg n^a$, there are $O(YL^{-B}+1)$ choices of that factor. With the factor fixed the rest of the product lies in a single progression when the factor is a unit. More simply, for treating **all** individual-factor and ratio boundaries one can use the following estimate.

All such boundary products together have $O(nL^{-B}+n^{1-a})$ tuples. For a fixed threshold this follows by summing $O(n/Y)$ over the factor choices. For case 2, after one prime is fixed the other lies within relative $O(L^{-B})$ of a specified power of the first. Sum $O(nL^{-B}/l+1)$ over first factors $l$ in the boundary range. Along that boundary $l$ is within constant factors of $n^{23/48}$ or $n^{25/48}$ because the product is comparable to $n$. Thus the same bound holds. For a common progression residue $n$, summing absolute boundary errors costs at most the sum of $\tau(n-q)$ over those tuples, negligible by Cauchy–Schwarz for large $B$. This suffices for the minor arcs. To retain the maximum over unit residues for the untwisted calculation, enclose the domain from both sides by unions of whole boxes, evaluate **both** unions in progressions by the next argument and use positivity. Their continuous integrals differ by $O(n L^{-B})$ by the same volume bounds. Boxes crossing an endpoint can be extended a little beyond the product interval for this untwisted comparison. In the minor-arc calculation use only interior boxes, so $q<n$ throughout.

In a whole box, use Dirichlet character orthogonality. The principal contribution is given by integrating the prime densities on the factor intervals, by the prime number theorem with arbitrary logarithmic saving. Removing factors dividing the modulus changes that main count before division by $\varphi(d)$ by $O(n^{1-a} L^{O(1)})$ since all primes in the box are $\gg n^a$. For nonprincipal characters induced from conductor at most $L^J$, use Siegel–Walfisz on one factor, with the same removal bound. There are at most $L^{2J}$ small-conductor characters per modulus. The sum of $1/\varphi(d)$ is $O(L)$.

For larger conductors split into dyadic scales $R$ and write $d=he$ with $e\asymp R$ the conductor. For each fixed $h$ absorb coprimality to $h$ into the coefficients of both groups of factors. If their lengths are $P,Q$ as in the Type II grouping, the character sum factors. By Cauchy–Schwarz, $\varphi(he)\ge\varphi(h)\varphi(e)$, and the [multiplicative large sieve, Proposition 10 in the same notes](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/), this part of the absolute sum costs

$$
 \ll \frac{L^{O(1)}}{\varphi(h)R}
       \sqrt{(P+R^2)(Q+R^2)PQ}.
$$

Indeed the coefficients have squared norms $O(P L^{O(1)})$ and $O(Q L^{O(1)})$. Apart from $L^{O(1)}/\varphi(h)$ this is $O(n/R+n^{9/10}+R\sqrt n)$ using $P,Q\ll n^{4/5}$. Sum over $h$ and dyadic $R\le n^{0.4995}$, choosing $J$ sufficiently large for all boxes. This proves the asserted approximation. The order of choices is the desired precision, then $B$, then $J$, then the logarithmic precision in the prime number theorems.

## 4. Binary tests

The density (2) has bounded variation uniformly on the interval, and in fact equals $(I+O(1/L))/L$ in the switched cases. Indeed $\xi=1+O(1/L)$, the integration domains move by Lipschitz boundaries and every factor exponent stays away from zero. The constants $I$ are the integrals at $\xi=1$ including $1/h$.

We claim a character-weighted sum in (1), before subtracting its main term, is approximated by

$$
 \frac{2}{\varphi(d)}
   \sum_{\substack{1\le p<M\\p\ {\rm odd}}}
       \rho(p)\chi_S((p-1)/2),
 \tag{3}
$$

with arbitrarily strong logarithmic saving in the sum of absolute errors, for each fixed bound on $|S|$. The constant character follows from Section 3 with an $O(1)$ quadrature error before division. For the rest, expand $\chi_S(x)$ in $e(jx/N)$, $0\le j<N$. Each individual bit sign has Fourier absolute sum $O(L)$ by geometric summation of a square wave on its period. Thus the coefficients $c_j$ have absolute sum $O_r(L^{|S|})$ by convolution. The prime-variable phases are $e(\alpha(p-1))$ with $\alpha=j/M$.

For minor $\alpha$, Section 2 applies. The corresponding model sum over odd integers is $O(nL^{-H})$ before division by $\varphi(d)$ by partial summation, using $\|2\alpha\|>L^H/n$. Increase $H$ as necessary. Otherwise $\alpha$ lies within $L^H/M$ of a reduced rational $u/v$ with $v\le L^H$. There are only $L^{O(H)}$ such frequency indices.

When $v$ has an odd factor greater than one, $|c_j|\ll L^{O_{r,H}(1)}/M$. Here are details. In the binary expansion the magnitude is the product over bit positions $l$ of $|\cos(\pi 2^l j/N)|$, with a sine in place of a cosine on selected positions. For the first $m$ positions with $2^m$ the largest power of two at most $M/(100 L^{2H})$, the arguments before multiplication by $\pi$ stay at distance $\gg1/v$ from integers and half-integers, since the odd part of the reduced denominator persists under doubling. The unmodified cosine product over those positions is at most $1/(2^m|\sin(\pi j/N)|)\ll v/2^m$. Each replacement costs $O(v)$, proving the bound. Counting integers in progressions gives $O(nL^{O(1)})$ total absolute cost for a frequency before its coefficient, so these terms are negligible.

For $v$ a power of two, split the underlying prime or prime-product variable into odd classes modulo $v'=\max(v,2)$. Combine each with its progression modulo $d$ by the Chinese remainder theorem, using $(d,n)=1$ and even $n$. Apply Section 3 at modulus $dv'\le n^{0.4995}$ and partially sum the residual phase. The phase variation is $O(L^H)$. In the switched case $q\mapsto n-q$ permutes the odd classes modulo $v'$. The main term on each class is the corresponding integral divided by $\varphi(d)\varphi(v')$. Replacing it by the equally spaced sum on that class costs $O((1+L^H)/\varphi(d))$ per class, by bounded variation and $v'/\varphi(v')=2$. Together these give precisely the odd-slot model (3) for that frequency. All logarithmic costs are absorbed by choosing Section 3 precision last.

The Walsh coefficients of $g^2$ have absolute sum $O_r(L^r)$ by Parseval and Cauchy–Schwarz on $g$ followed by convolution. Thus (3) holds for $g^2$. Its model mass before division by $\varphi(d)$ is $(m+o(m))M$ by nonnegativity and normalization on the full cube. The error at $d=1$, multiplied by $\sum 1/\varphi(d)\ll L$, allows us to use the actual mass throughout (1). Keeping the varying density until this last step avoids multiplying a mere relative $O(1/L)$ estimate by large Fourier norms.

## 5. The switched main terms

For case 0 place the smallest exponent $u$ first. The other two sum to $1-u$ and are both at least $u$. For case 1 the first exponent $u$ is in $[a,c]$ and the other two are at least $c$. In either case the inner integral after symmetry division is

$$
 \frac12\int_d^{1-u-d}\frac{dv}{v(1-u-v)}
       =\frac{\log((1-u-d)/d)}{1-u}
$$

with $d=u$ or $d=c$, respectively. In case 2 use the smaller exponent. The constants are therefore

$$
 I_0=\int_c^{1/3}\frac{\log((1-2u)/u)}{u(1-u)}\,du,\qquad
 I_1=\int_a^c\frac{\log((1-u-c)/c)}{u(1-u)}\,du,
$$

$$
 I_2=\int_{23/48}^{1/2}\frac{du}{u(1-u)}=\log(25/23).
$$

These estimates concern the cost of removing products with specified factor sizes. They do not estimate a prime-pair count at fixed $n$.

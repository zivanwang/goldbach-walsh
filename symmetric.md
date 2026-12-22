# A common first prime at symmetric displacements

**Research draft · v1.4 · 22 December 2026.** Human-directed research with OpenAI Codex. Unrefereed, with no priority claim. The analytic argument depends on a recent preprint. [中文导读](zh-v14.md) · [Short windows without the common-prime requirement](windows.md) · [Exact finite thresholds](radii.md)

## 1. Statement and interpretation

Write $X=2^k$, $X\le n<2X$ even, $M=X/2$, $b=k-2$ and $L=\log X$. Use all odd primes $p<M$ and write $x=(p-1)/2$ on $b$ bits. We keep this same range and bit width for every displacement, including when a shifted target crosses a dyadic boundary.

Fix a nonempty finite set $J$ of distinct **nonzero** integers. Put $m=|J|$, $R=\max_{j\in J}|j|$ and $W_0=\prod_{\ell\le m+2}\ell$ over primes. For a positive multiple $h$ of $W_0$ let $C_h$ consist of the first primes $p$ for which

$$
 q+jh\ \text{is prime for every }j\in J,\qquad q=n-p.
$$

Let $D_h\subset C_h$ additionally require $q$ to have at most four prime factors counted with multiplicity, each at least $z=n^{33/400}$. Primes $q$ are allowed in this definition.

**Theorem, using the quantitative uniformity input below.** Fix $t\ge1$, $A>0$, $0<\epsilon<3/8$. Uniformly for every such $n$ and

$$
 X^{5/8+\epsilon}\le H\le X/(16R),
$$

all but $O_{J,t,A,\epsilon}(H L^{-A})$ multiples $h$ of $W_0$ in $[1,H]$ satisfy both conclusions.

1. $|C_h|\gg_J X/L^{m+1}$. One law on these same first primes makes any $t$ or fewer positions of $x$ jointly uniform, with rational weights arbitrarily close in relative terms to equal weights (fix the tolerance before taking $X$ large).
2. $|D_h|\gg_J X/L^{m+2}$. A common law on $D_h$ gives the same exact independence, with positive rational weights of ratio below three, even after any deletion of fraction at most $10^{-4}9^{-t}$.

The exceptional set may depend on the center $n$. The displacement is fixed **before** drawing $p$. For $J=\{-1,1\}$ one can use almost every multiple of 6 in the indicated range. Both $n-h$ and $n+h$ then have genuine representations using the very same sampled $p$. Longer symmetric patterns use $J=\{\pm1,\ldots,\pm r\}$. The restriction to multiples of $W_0$ is a simple sufficient way to avoid local congruence obstructions.

**Consequence for a failed center.** Let $f$ have Walsh degree at most $t$, mean zero and mean square 1 under the uniform cube law $U$. Suppose $f$ is strictly positive at every genuine prime pair of the center. For every good $h$, more than $1/(64\cdot9^t)$ of $D_h$ has

$$
 f(x)<-3^{-t}/6 .
$$

For these $p$, $q$ must be composite with two to four large factors, yet **all** the $q+jh$ are primes. The same good displacements work for every such $f$ simultaneously. This does not force primality at the center. The excluded slope 0 is precisely where the argument would have to control two parallel prime tests.

## 2. Removing the shifted prime weights in a mean over displacements

Use $\Lambda$ for the von Mangoldt function. For $w=L^B$, let

$$
 \lambda_w(u)=\prod_{\ell\le w}(1-1/\ell)^{-1}\mathbf1_{(u,\prod_{\ell\le w}\ell)=1}.
$$

Equivalently this is one indicator multiplied by the displayed product of constants. Products indexed by $\ell$ below are over primes.

**Replacement estimate.** For any fixed $E,F>0$, choosing $B$ sufficiently large in terms of $E,F,J,\epsilon$, every function $a$ supported on $1\le p<M$ with $|a|\le L^E$ satisfies

$$
 \sum_{1\le h\le H}\left|\sum_p a(p)
 \left(\prod_{j\in J}\Lambda(n-p+jh)-\prod_{j\in J}\lambda_w(n-p+jh)\right)\right|
 \ll HX L^{-F}.
 \tag{1}
$$

Here $a$ can depend on $n$ but not on $h$. The estimate also holds with the first product using prime-only logarithmic weights. Indeed, for each fixed $h,j$, at most $O(\sqrt X\log X)$ arguments are proper prime powers, negligible with the logarithmic weights.

**Analytic input.** We use Joni Teräväinen, [*Quantitative Gowers uniformity of the primes in intervals of length* $X^{5/8+\varepsilon}$, Theorem 1.1, v2](https://arxiv.org/pdf/2610.03707v2#page=2). On every interval $I=(Y,Y+T]$ with $Y\asymp X$, $Y^{5/8+\epsilon/2}\le T\le Y$, for any fixed $s\ge2$ it supplies

$$
 \|\Lambda-\lambda_w\|_{U^s(I)}\ll L^{-G}
 \tag{2}
$$

for any fixed $G$ by taking $B$ large. Here the interval norm is the integer Gowers norm of the zero extension divided by that of the indicator. The paper bounds the difference from a Siegel-corrected model by $O(w^{-2^{-s-2}}+\exp(-(\log Y)^c))$. Its possible exceptional character has conductor at most $w$. By Siegel's theorem, using exponent $1/(2B)$, the real zero satisfies $1-\beta\gg_B L^{-1/2}$. The correction is thus bounded pointwise by $O((\log w)\exp(-c_B\sqrt L))$, also sufficient in this norm. The permitted range of $w$ contains every fixed power of $L$ eventually. Constants are ineffective.

**Proof of (1).** Dualize the absolute values with a function $b(h)$ of modulus at most 1 supported on $[1,H]$. Telescope the product, designating its difference factor. Split the $p$-range into consecutive blocks of length $\lfloor H\rfloor$ with a possible shorter final block. On each block and the given $h$-range, enclose each shifted argument in an interval of integer length $T=\lceil(2R+2)H\rceil$ starting at its blockwise lower end minus 1. For large $X$, the starting points are at least $X/2-RH-O(1)$, the lengths are smaller than those starting points, and (2) applies.

Translate the block variables and embed the rectangle in a cyclic group of prime order $P$ between $10(s+2)T$ and $20(s+2)T$, where $s=m+1$. This is possible by Bertrand's postulate. Use interval supports for the $p,h$ factors and translate each argument interval separately, extending by zero. On their supports the affine forms give exactly the original summands modulo $P$. The group Gowers norm of the difference factor is at most a constant times (2). Indeed any nonzero contributing cube has all vertices in a single interval of length $T$. Taking its base and the increments from the first adjacent vertices gives unique integer lifts, and $P>(s+2)T$ rules out wraparound in any vertex relation. The normalizing count is at most $T^{s+1}$ before taking the $2^s$ root.

There are $s+1$ pairwise nonparallel forms, with linear parts $p,h$ and $-p+jh$ for $j\in J$. For each of the $s$ other forms take a direction in its kernel on which the designated form increments by one. Cauchy–Schwarz along cosets of this direction removes that factor at cost its supremum norm and doubles the remaining factors with a new independent increment. At the next step remove both copies of the next factor, since their dependence on old increments is fixed on each new coset. Continuing gives the $U^s$ bound on the designated factor times the product of the other supremum norms. The final base value is uniform because the designated form is nonconstant. This is the usual generalized von Neumann inequality in two variables.

After undoing normalization each block costs $O_{J}(H^2 L^{E+m-G})$. Sum over $O(X/H)$ blocks and take $G>F+E+m+2$. This proves (1). Inserting $j=0$ would make $-p$ parallel to $p$ and break the direction choice.

## 3. The local model, including the center

We give details of the interaction of the small prime restrictions with the sieve at the center. All estimates here are uniform over the stated multiples $h$. For primes $\ell\le w$ let

$$
 R_\ell=\{n+jh\bmod\ell:j\in J\}\setminus\{0\},\qquad r_\ell=|R_\ell|,
 \qquad B_h=\prod_{\ell\le w}(1-1/\ell)^{-m}
                       \left(1-\frac{r_\ell}{\ell-1}\right).
$$

For $\ell\le m+2$ all shifts coincide with $n$ modulo $\ell$, and $R_2$ is empty. Larger primes have $r_\ell\le m$. Hence $B_h\gg_J1$, by comparison at large primes with $\prod_\ell(1-O_m(\ell^{-2}))$ after removing a fixed initial segment. Also $B_h\ll_J(\log w)^m$.

Let $\beta_h$ be multiplicative on squarefree numbers. Set $\beta_h(\ell)=0$ if $\ell\mid n$ or if $\ell\le w$ and $n\bmod\ell\in R_\ell$. In all other cases set

$$
 \beta_h(\ell)=
 \begin{cases}
  1/(\ell-1-r_\ell)&\ell\le w,\\
  1/(\ell-1)&\ell>w.
 \end{cases}
$$

These give the conditional probability of $p\equiv n$ among allowed units. The nonzero densities are at most $1/2$ for large $X$ and are $1/\ell+O_J(1/\ell^2)$. Indeed a small prime $\ell\le m+2$ always gives zero. Put $V_h(u)=\prod_{\ell<u}(1-\beta_h(\ell))$.

Take a Walsh character $\chi_S$ of any fixed bounded degree. Let $T_d$ be the sum over primes $w<p<M$, $p\nmid n$, $d\mid n-p$, of

$$
 (\log p)\chi_S((p-1)/2)\prod_{j\in J}\lambda_w(n-p+jh).
$$

For every fixed $F'$ we have, at $D=n^{33/100}$,

$$
 \sum_{\substack{d\le D\\d\ {\rm squarefree}}}
 |T_d-\mathbf1_{S=\varnothing}M B_h\beta_h(d)|
 \ll_{J,|S|,B,F'} X L^{-F'} .
 \tag{3}
$$

**Proof.** Use the [binary-weight progression estimate, Section 2 of v1.3](sieve.md), with level enlarged from $n^{0.330}$ to $n^{0.331}$. Its proof is unchanged because $0.331<1/3-1/600$, and $n\asymp M$. This estimate sums the maximum error over reduced residue classes, so the classes may depend on the shift. Omitting $p\le w$ and $p\mid n$ over those moduli still costs only $X^{0.331}L^{O_{B}(1)}$.

If a prime dividing $d$ gives zero density, the actual sum also vanishes. Otherwise the condition on $d$ fixes a reduced class, already allowed at every prime of $d$ below the cutoff. For other primes $\ell\le w$ exclude the classes $R_\ell$. Expand by inclusion–exclusion, keeping through $k=\lceil\log L\rceil$ prime exclusions. The pointwise absolute truncation error is bounded by the sum of products of $k+1$ exclusions, by the binomial identity for alternating partial sums. For the signed weights use the unsigned prime sum to bound this error.

Each term concerns a reduced class modulo $de$ by the Chinese remainder theorem, with $(d,e)=1$, $e\le w^{k+1}=X^{o(1)}$, and at most $m^{k+1}$ classes. Hence $de\le n^{0.331}$ eventually. In summing over $d,e$, a modulus $v$ has multiplicity bounded by $m^{k+1}\tau(v)$ where $\tau$ counts divisors. This divisor factor is harmless. For a maximal progression error $E(v)$ we have $E(v)\ll X L^2/v$ by trivial counting, and $\sum E(v)\ll_F X L^{-F}$ for every fixed $F$. Cauchy–Schwarz and $\sum_{v\le X}\tau(v)^2/v\ll L^4$ still save every fixed logarithmic power in $\sum\tau(v)E(v)$. The latter divisor estimate follows by bounding $\tau(v)^2$ by the four-fold divisor function at each prime power. Also $m^{k+1}$ and the model normalizing factors cost only fixed powers of $L$.

The unsigned main contribution from the truncation, after factoring out $M/\varphi(d)$ and the model constants, is at most

$$
 \frac{1}{(k+1)!}\left(\sum_{3\le\ell\le w}\frac{m}{\ell-1}\right)^{k+1}.
$$

This saves every fixed log power since the inner sum is $O_{m,B}(1+\log\log L)$. Summing $1/\varphi(d)$ costs $O(L)$. The same bound controls completing the model product. Its local factors are precisely $B_h\beta_h(d)$, and the nonconstant main terms are zero. This proves (3).

## 4. Two applications of the model

First set $d=1$. In (1) use the first-prime weights $(\log p)\chi_S(x)$ on the range in (3). Reinserting the omitted primes contributes only $L^{O_{B,m}(1)}$ per shift. For any fixed degree cutoff and precision $L^{-P}$, choose $F$ sufficiently large, then $B$, and use Markov's inequality and a union bound over $O_t(L^{O_t(1)})$ characters. Outside $O(H L^{-A})$ shifts we get simultaneously

$$
 \sum_{p\in C_h}\chi_S(x)\log p\prod_{j\in J}\log(q+jh)
 = \mathbf1_{S=\varnothing} M B_h+O(X L^{-P}).
 \tag{4}
$$

Here and below the exponents in the implicit constants may depend on the precision and degrees, always chosen before $X$. All shifted arguments are comparable to $X$. Removing the log weights gives the required comparison of polynomial squares with the cube, as detailed below.

Next restrict the first-prime weights in (1) to the extra center condition defining $D_h$. It depends on $p,n$ only. For any fixed degree $r$ and $U g^2=1$ with $\deg g\le r$, the Walsh coefficient sum in absolute value of $g^2$ is $O_r(L^r)$ by orthogonality and Cauchy–Schwarz. Thus (3) gives the divisor estimate of the [weighted linear sieve in v1.3, Section 3](sieve.md) for the **model** sequence on $q$, with weights

$$
 a_q=(\log p)g(x)^2\prod_{j\in J}\lambda_w(q+jh),
$$

mass parameter $M B_h$, local densities $\beta_h$ and any fixed log saving in the accumulated error. To specify why the same constants apply, we record the checks.

* Primes with zero density can be given independent artificial flags of probability $1/\ell$ in the sieving argument and the survival factor divided out, exactly as in v1.3. Both the error multiplier and inverse survival factor are bounded by products over all primes up to $z$, costing only logarithmic powers. The nonzero densities differ from $1/\ell$ by $O_J(1/\ell^2)$. Hence $V_h(z)\gg_J 1/L$. For the subsidiary cutoffs $w_\ell=\sqrt{D/\ell}$ with $z\le\ell<n^{3/10}$, all primes between $w_\ell$ and $z$ exceed $w$ eventually, and $V_h(w_\ell)/V_h(z)\le(1+o(1))\log z/\log w_\ell$.
* Use the lower linear sieve at $D=z^4$, then penalize divisors $z\le\ell<n^{3/10}$ with weights $\frac35(1-\log\ell/\log(n^{3/10}))$. The upper sieve on multiples of $\ell$ uses parameter 2 and the same accumulated error up to bounded multiplicity. Here $\beta_h(\ell)\le1/(\ell-1)$ on the entire penalty range. The extra model factors on nonsquarefree sifted integers cost only $(\log w)^{O_m(1)}$ in the negligible error $O_r(L^{r+1}n/z)$.
* With $K=e^\gamma/2$ the resulting lower coefficient in units $K M B_h V_h(z)$ is at least $\log 3-\frac35(\log(40/11)+\frac1{10}\log(4/33))-o(1)>0.4506$ eventually. The upper coefficient is at most $2-2\log(3/2)+o(1)<1.19$ eventually. These are the same integrals as in v1.3. This step uses the [linear sieve, Theorem 2](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/).

Finally (1), with the center restriction, transfers these estimates from the model to actual shifted primes. Apply (1) separately to all Walsh characters through degree $2r$ and use the coefficient bound above. This gives an error $O(X L^{-P})$ for the whole quadratic comparison, uniformly over $g$ on one good set of shifts, with $P$ arbitrarily large by increasing the initial precision. The normalization is $\gg_J X/L$. We do **not** apply (1) to a family of arbitrary weights depending on $h$.

## 5. From moment comparison to simultaneous conclusions

Dropping all the logarithms in (4) amounts to a common factor $L^{m+1}$ with relative error $o(1)$ on $p\ge X/L^{r+m+6}$. The excluded primes contribute $O_{r,m}(X/L^5)$ even when weighted with $g^2$ and $L^{m+1}$, since $\sup g^2\ll_r L^r$. The same estimates apply for $D_h$. Thus with constant masses per point

$$
 \mu_C(p)=\frac{L^{m+1}}{M B_h},\qquad
 \mu_D(p)=\frac{L^{m+1}}{K M B_h V_h(z)}
$$

on their respective sets, we have for each chosen degree limit $r$ the bounds

$$
 \mu_C g^2=1+o(1),\qquad 0.4505\le\mu_D g^2\le1.195
 \quad (U g^2=1,\ \deg g\le r).
$$

Taking $g=1$ proves the size bounds.

Here is the precise order of choices. The [transfer proposition of v1.3](transfer.md) implies that for fixed $t$, fixed Lipschitz tests and any prescribed additive tolerance it suffices to compare squares up to some **finite** degree $r$ within sufficiently small additive slack in the constants. Otherwise take counterexamples at degrees $r=1,2,\ldots$ with slack $1/r$ and invoke that proposition on this sequence. Choose this finite $r$ first, then the replacement precision and $B$. This avoids comparing normalizations at different cutoffs.

For $C_h$ use comparison constants both 1 and the positive and negative parts of $f$. For $U f^2=1$, $\deg f\le t$, one has $U|f|\ge3^{-t}$ by hypercontractivity. Thus, for any fixed $0<\eta<1$, the support function with multipliers $[1-\eta,1+\eta]$ strictly exceeds $Uf$ in every direction once the transfer error is sufficiently small. Convex separation and rational approximation as in v1.3 give exact weights, with ratios to equal weights as close to 1 as desired since $\mu_C(1)=1+o(1)$.

For $D_h$ use the deletion argument of that proposition with $9/20,6/5$. Its strict surplus persists at small fixed error. For the negative-region count use $\Phi(u)=(-u-3^{-t}/6)_+$ with the stronger constants $0.4505,1.195$. Since $U f=0$, $U\Phi(f)\ge3^{-t}/3$. Cauchy–Schwarz gives

$$
 \frac{|\{p\in D_h:f(x)<-3^{-t}/6\}|}{|D_h|}
 \ \ge\ \frac{(\mu_D\Phi(f))^2}{\mu_D(1)\mu_D f^2}.
$$

The strict inequality $(0.4505/(3\cdot1.195))^2>1/64$ leaves room for the fixed transfer tolerance. This proves the consequence and completes the argument.

The proof uses a quantitative preprint and our earlier transfer argument. Neither is being independently formalized here. The finite checks in [the companion note](radii.md) verify different, explicitly bounded statements.

# A common bit law for a prime and a prime or a product of two primes

**Research draft · v1.7 · 22 December 2026.** Human-directed work with OpenAI Codex. Unrefereed. We make no claim of priority. [中文导读](zh-v17.md) · [Distribution estimates](dense.md) · [Reverse implication and finite results](parity.md) · [Numerical constants](check_chen_constants.py)

## 1. Statement

Let $X=2^k\le n<2X$ with $n$ even, $M=X/2$, $N=X/4=2^b$. Use $0\le x<N$ and put $p=2x+1$, $q=n-p$. Consider the following nested sets of words.

* $G$ consists of words with both $p$ and $q$ prime.
* $B$ also allows a prime $p$ with $q=lr$ for primes $n^{1/10}\le l<r$.
* $B_*$ imposes the additional condition $l^{25}\le r^{23}$ on the composite option in $B$. Every word of $G$ is kept.

Thus $G\subseteq B_*\subseteq B$. For a prime $h$ put $\beta(h)=0$ if $h\mid n$ and $1/(h-1)$ otherwise. Extend multiplicatively on squarefree integers. Define

$$
 L=\log n,\quad \theta=0.499,\quad
 \mathfrak S(n)=\prod_{h\ {\rm prime}}\frac{1-\beta(h)}{1-1/h},
 \qquad \mathcal M=\frac{2\mathfrak S(n)M}{\theta L^2}.
$$

The product is bounded below by a positive absolute constant, by the factor 2 and convergence of $\prod_{h>2}(1-1/(h-1)^2)$ over primes.

**Claim.** Fix an integer $t\ge1$. For every sufficiently large even $n$ each indicated set supports an exact order-$t$ law with the following guarantees.

| Set | Lower bound on size | Arbitrary fraction removable, up to | Ratio of largest to smallest remaining probability |
|---|---:|---:|---:|
| $B$ | $0.089\,\mathcal M$ | $10^{-6}9^{-t}$ | $<24$ |
| $B_*$ | $0.006\,\mathcal M$ | $10^{-8}9^{-t}$ | $<360$ |

All remaining words receive positive rational probabilities. There is **one distribution** under which every selection of at most $t$ different bits of $x$ is jointly uniform. These are the bits of $p$ above its last bit. The bound on $n$ is ineffective and may depend on $t$. The constants leave slack and are not optimized.

This improves the [four-factor allowance in our earlier argument](sieve.md). The sieve idea goes back to Chen. See [Tao's exposition of the linear sieve and Chen's argument](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/). For the size of the two factors alone, [Li and Liu, Theorem (1+1.9) on the Goldbach conjecture](https://arxiv.org/abs/2606.05224), report the stronger exponent $0.9$ in their existence problem. We do not claim an improvement on that exponent. The additional goal here is simultaneous control of bit laws with a specified dyadic range and arbitrary deletions.

The argument has three inputs worth checking separately. They are the [restricted distribution lemma](dense.md), the use of the supported upper sieve below, and the [earlier transfer proposition](transfer.md). The programs check the numerical inequalities and finite examples. They cannot certify these analytic steps.

## 2. Target comparison on squares

Let $U$ denote uniform probability on the full cube. For a set $E$ put $\mu_E=\mathcal M^{-1}\sum_{x\in E}\delta_x$. For every fixed degree $d$ we will prove, uniformly for every real Walsh polynomial $g$ of degree at most $d$ with $Ug^2=1$,

$$
 0.006\le\mu_{B_*}g^2\le\mu_B g^2\le5/3,\qquad
 \mu_B g^2\ge0.089
 \tag{1}
$$

for all sufficiently large $n$. The constants must be independent of the fixed degree. Merely testing through degree $2t$ would not give our transfer argument.

Set $a=1/10$, $c=3/10$, $z=n^a$, $y=n^c$, $D=n^\theta$, $s=\theta/a=4.99$. Start with the weights $(\log p)g(x)^2$ on $p$ prime, $3\le p<M$, omitting $p\mid n$. Sieve $q=n-p$. In the switched problems the product $q$ is specified first and we sieve $p=n-q$, with weights described in [the distribution lemma](dense.md) times $g(x)^2$. Omit products with $(q,n)>1$ in the switched sieve. If $p$ is prime, any such omitted product would imply $p\mid n$ and is already absent.

For either sequence, divisibility by squarefree $d$ has model mass $H_g\beta(d)$ with error of total absolute value $O_A(nL^{-A})$ over the appropriate moduli for every fixed $A$. For divisors not coprime to $n$ both the count and model vanish. For the rest use [equation (1) there](dense.md). One may take $H_g$ to be the actual mass after the omissions. Indeed $\sup g^2\ll_d L^d$ by the Walsh expansion. The direct omissions cost at most a logarithmic power per modulus. In a switched problem a factor dividing $n$ has size at least $n^a$ and the total count of affected products is $O(n^{1-a}L)$. Their aggregate incidence over the moduli is at most this bound times $\max_{p<n}\tau(p)=n^{o(1)}$ and a logarithmic power. A change in main mass costs at most an additional factor $O(L)$ by $\sum_{d\le D}1/\varphi(d)\ll L$.

## 3. Which sieve remainders are needed

Write $V(w)=\prod_{h<w}(1-\beta(h))$. Uniformly for $w=n^u$ at fixed positive exponents bounded away from zero,

$$
 V(w)=(1+o(1))\,\frac{e^{-\gamma}\mathfrak S(n)}{uL}
$$

by Mertens' theorem. For the singular product beyond $w$, only $O(1/u)$ of the primes can divide $n$, and the other local errors are summable as $O(1/h^2)$.

Use the linear-sieve functions $F,f$ with $(vF(v))'=f(v-1)$ for $v>1$ and $(vf(v))'=F(v-1)$ for $v>2$. Here $F(v)=2e^\gamma/v$ on $1<v\le3$ and $f(v)=2e^\gamma\log(v-1)/v$ on $2\le v\le4$. We explain the support issue because a remainder summed over **all** moduli up to $D$ has not been proved.

At level $E$ with $\log E/\log w=v>1$ fixed, the upper sieve costs at most $(F(v)+o(1))H_g V(w)$ plus absolute remainders on $\mathcal D(E)$ composed of primes below $w$. To see the restriction, use [the construction in Section 2 of Tao's Supplement 5, around (24)–(26)](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/). Its preliminary factor $d_0\le E_0$ consists of smaller primes. The remaining factor has decreasing prime factors with
$p_1\cdots p_{j-1}p_j^{3+\varepsilon}\le E/E_0^2$
for odd $j$. For even $j$ the preceding test implies $p_1\cdots p_{j-1}p_j^2\le E/E_0^2$, also true at odd $j$. The remaining factor is at most $E/E_0^2$. Appending the smaller factors of $d_0$ preserves the square tests at level $E$ since $d_0^2\le E_0^2$. Thus only the stated errors enter before the remainder is extended to all moduli in the usual formulation.

To accommodate the primes $h\mid n$ in that formulation, attach artificial independent flags of probability $1/h$ for those primes below the cutoff, realized by splitting the weights. The densities are then $1/h+O(1/h^2)$ with an absolute constant. Divide by the common unflagged fraction. For modulus $d=je$ with the flagged part $j$, the remainder becomes $R_e/j$ before division. The family is divisor closed and the extra factors $\sum_{j\mid\operatorname{rad}(n)}1/j$ and the reciprocal unflagged fraction are each $O(L)$. The main artificial factors cancel. All sieve applications can first use a fixed error tolerance and then send it to zero. In particular this argument does not require a uniform rate for varying sieve parameters.

**Lower sieve on the direct sequence.** Let $S$ be its weight left after sieving out primes below $z$. We give the deduction from upper bounds to avoid any separate support assumption on lower weights. At a preliminary cutoff $n^\kappa$ with $\kappa>0$ small and fixed, apply the ordinary lower linear sieve at level $n^{1/5}$. Every squarefree modulus there belongs to $\mathcal D(D)$ since its square is below $D$. Its main coefficient is $f((1/5)/\kappa)=1+O(e^{-1/(5\kappa)})$ by the fundamental lemma.

Now subtract, for each prime $h$ in $[n^\kappa,z)$, the weight divisible by $h$ but with no smaller prime divisor. For $h\nmid n$ apply the upper sieve to this subsequence, of model mass $H_g\beta(h)$, at level $D/h$ with cutoff $h$. An error index $he$ lies in $\mathcal D(D)$ since $h$ is the largest factor, $h^2\le D$ and $e\in\mathcal D(D/h)$. Each $he$ identifies $h$ uniquely. To keep parameters fixed one may partition the exponent $u=\log h/L$ into finitely many intervals $[u_0,u_1)$ and use the smaller level $n^{\theta-u_1}$ and smaller cutoff $n^{u_0}$ on each. This gives an upper bound, with the same support property. Use the Mertens prime reciprocal sum and then let the mesh tend to zero. The contribution of primes dividing $n$ above $n^\kappa$ is negligible even if included with density $1/(h-1)$ in the upper bound.

Dividing by $H_g V(z)$ gives a limiting lower bound

$$
 \frac a\kappa f((1/5)/\kappa)
 -a\int_\kappa^a F(\theta/u-1)\frac{du}{u^2}.
$$

The integral term including $a$ equals $(a/\kappa)f(\theta/\kappa)-f(s)$ by the differential equation. Let $\kappa$ decrease to zero and use exponential convergence of $f$ to 1. We obtain $S\ge(f(s)-o(1))H_g V(z)$.

## 4. Removing the nonqualifying products

Sifted $q$ divisible by a square of a prime at least $z$ cost $O_d(nL^{d+1}/z)$ by summing $n/h^2$. We can disregard all of them, including squares of primes. On the rest let $k(q)$ be the number of prime factors in $[z,y)$. Use the weight

$$
 1-\tfrac12 k(q).
$$

It is at most one and nonpositive for $k(q)\ge2$. For $k(q)=0$ a nonqualifying product with three or more prime factors must have exactly three large factors since $4c>1$. For $k(q)=1$ it must have exactly one small and two large factors, since $a+3c=1$ and $q<n$. Their respective costs are 1 and $1/2$. In the narrower problem additionally subtract the full cost of products with two factors $l<r$ and $l^{25}>r^{23}$. These lie in switched case 2 since $l>(lr)^{23/48}$.

Normalize all logarithmically weighted counts by

$$
 T=\mathcal M L=\frac{2\mathfrak S(n)M}{\theta L}.
$$

The starting lower coefficient is $s f(s)/(2e^\gamma)$ since $H_g\sim M$ in the direct problem.

**Small-factor penalty.** For each prime $\ell\in[z,y)$ not dividing $n$ use the upper sieve on the subsequence with $\ell\mid q$, still at cutoff $z$, with level $D/\ell$. Its index $\ell e$ lies in the extra family of [the direct distribution estimate](dense.md), with $e$ supported below $z$. Even when $\ell^2>D$ this argument works because that prime goes into the larger capacity in the direct Type II split. This is the reason for retaining the extra family. Again the largest prime identifies the subsequence. Discretize $\log\ell/L$ into fixed bins and round the level down as above. Since $(\theta-c)/a=1.99>1$, every upper sieve is within its range. The penalty divided by $T$ is at most

$$
 \frac12\int_a^c\frac{sF((\theta-u)/a)}{2e^\gamma}\frac{du}{u}+o(1).
$$

**Switching.** For each product shape of [the distribution lemma](dense.md), sieve $p=n-q$ up to $n^{1/5}$ at level $D$. This upper-bounds the count with $p$ prime, apart from $O_d(n^{1/5}L^{d})$ for smaller $p$ before its logarithmic factor. Products with a repeated factor may be included, because all these weights are nonnegative and every required squarefree product has multiplicity one. The total input mass is $(I_j+o(1))M/L$. The upper sieve parameter is $5\theta=2.495$, so $F(5\theta)=2e^\gamma/(5\theta)$. Multiply by the trivial bound $\log p\le L$. The resulting cost divided by $T$ is at most $I_j+o(1)$. The coefficient for case 1 must still be multiplied by $1/2$.

Together the lower coefficients for $B$ and $B_*$ are respectively $C_0-o(1)$ and $C_0-I_2-o(1)$, with

$$
 C_0=\frac{s f(s)}{2 e^\gamma}
 -\frac12\int_a^c\frac{sF((\theta-u)/a)}{2 e^\gamma}\frac{du}{u}
 -I_0-\tfrac12 I_1 .
 \tag{2}
$$

For an upper bound on either set just retain the original roughness condition and apply the upper sieve at level $n^{3a}$ and cutoff $z$. Its moduli are in $\mathcal D(D)$ by monotonicity of the defining tests. The coefficient relative to $T$ is at most $\theta/(3a)+o(1)<5/3$ for large $n$.

## 5. A numerical margin with rational verification

Write $J(v)=0$ up to 3 and $J(v)=\int_2^{v-1}\log(w-1)\,dw/w$ above 3 in the range used here. The differential equations give $vF(v)/(2e^\gamma)=1+J(v)$ for $1<v\le s-1$ and

$$
 \frac{s f(s)}{2e^\gamma}=\log(s-1)+\int_3^{s-1}\frac{J(v)}v\,dv.
$$

Substitute $v=(\theta-u)/a$ in the penalty. Its non-elementary part combines with the last integral to give
$\tfrac12\int_3^{s-1} J(v)(1/v-1/(s-v))\,dv$.
Integrate by parts, using $J(3)=0$ and $v(s-v)=s-1$ at $v=s-1$. Thus

$$
 C_0=\frac12\log\frac{(s-1)(\theta-c)}{c}
 -\frac12\int_2^{s-2}\frac{\log(w-1)}{w}
             \log\frac{(w+1)(s-w-1)}{s-1}\,dw
 -I_0-\tfrac12 I_1 .
$$

The program [check_chen_constants.py](check_chen_constants.py) divides each of the three integrals into 1,024 cells. The two volume integrands decrease. In the other integral bound $\log(w-1)$ at the right endpoint and both remaining nonnegative factors at the left. All logarithms are enclosed by the first 24 terms of $2\sum_{j\ge0}z^{2j+1}/(2j+1)$, $z=(x-1)/(x+1)$, with a geometric tail. The comparisons use only rational arithmetic. In particular

$$
 C_0>0.09032,\qquad C_0-I_2>0.00694 .
$$

Finally remove the logarithmic weight on $p$. Below $n/L^{d+5}$ the bound on $\sup g^2$ makes the cost negligible compared with $\mathcal M$ even for unweighted sums. Elsewhere $\log p=(1+o(1))L$ uniformly. Restoring the primes dividing $n$ changes the comparison by a negligible amount. This proves (1).

## 6. From squares to simultaneous exact probabilities

Apply [the transfer proposition](transfer.md) to (1). For a fixed $t$, and uniformly for $\deg f\le t$, $Uf^2=1$, the integrals of $f_+$ and $f_-$ under either measure are between the corresponding fair-bit integrals multiplied by $c_0$ and $C$, up to $o(1)$. Here $(c_0,C)$ is $(0.089,5/3)$ or $(0.006,5/3)$. This is where estimates for **each fixed degree with the same constants** are used.

Let $\mu'$ be the measure remaining after deleting at most a fraction $\delta$ of the words. Assign multipliers to the surviving masses in $[1/2,K]$. The largest attainable integral of $f$ is $K\mu'f_+-\tfrac12\mu'f_-$. By the transfer, (1) and Cauchy–Schwarz on the deleted mass, it exceeds $Uf$ by at least

$$
 \min(Kc_0-1,1-C/2)\,U|f|-KC\sqrt\delta-o(1).
$$

By the fourth moment bound $Uf^4\le 9^t$ and interpolation, $U|f|\ge3^{-t}$. For $B$ take $(K,\delta)=(12,10^{-6}9^{-t})$, and for $B_*$ take $(180,10^{-8}9^{-t})$. Both surpluses are strictly positive for large $n$. Thus the vector of desired moments belongs to the attainable convex set by separation, even on slightly shrinking the multiplier interval. Include the constant moment for normalization. The equations in the probabilities have integer entries, so rational approximation in their affine solution space gives rational weights with the same strict positivity and ratio constraints. Expanding pattern indicators gives exact joint uniformity. This completes the argument.

**What remains open.** None of these lower bounds assigns positive probability specifically to $G$. In the [reverse formulation](parity.md) a missing true law would permit almost complete concentration of a bounded-degree square on the composite part of $B_*$. Proving that the primes exclude such concentration is a separate problem.

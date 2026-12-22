# Prescribing the parity of one summand at every large even center

**Research draft · v1.8 · 22 December 2026.** Human-directed research with OpenAI Codex. Unrefereed. No priority claim. [中文导读](zh-v18.md) · [Bit tests and threshold tests](thresholds.md) · [Symmetric neighbors](flips.md) · [Finite certificates](switch-tests.md)

## 1. The two populations

Let $X=2^k\le n<2X$, $n$ even, $M=X/2$, $N=X/4=2^b$, $L=\log n$. Use $x=0,\ldots,N-1$, $p=2x+1$, $q=n-p$. In this note the symbol $p$ need not be prime. Require it to be a prime at least $z=n^{1/10}$ or a product of two distinct primes both at least $z$.

* $E_1$ additionally requires $q$ prime.
* $E_\ell$ for a prime $\ell$ additionally requires $q=\ell r$ with $r$ prime. Take $\ell$ in $[R,2R)$ with $n^{0.10}\le R\le n^{0.14}$.

For large $n$, the two factors in the second case are distinct, and the sets have disjoint supports for distinct labels. For $\lambda(q)=(-1)^{\Omega(q)}$, counting prime factors with multiplicity, $\lambda=-1$ on the first population and $+1$ on every other one.

**Claim.** Fix $A>0$ and an integer $t\ge1$. At **every sufficiently large** even $n$, the following holds for $E_1$ and, in each indicated interval, for all but $O_{A,t}(R L^{-A})$ primes $\ell$. There is an exact order-$t$ law of the bits of $x$ on the indicated set. Even after arbitrary deletion of at most $10^{-8}9^{-t}$ of the words, all the remaining words can receive positive rational probabilities with largest-to-smallest ratio below 160. Constants are ineffective.

One can first choose a label according to any desired probabilities on the good labels and then draw from its law. Every pattern on at most $t$ positions has probability $2^{-j}$ for $j$ tested positions, **independent of the label**. The same is true of the transcript of any strategy reading at most $t$ distinct bits adaptively, by considering its leaves. In particular one can give a fair choice to the two factor-count parities of $q$.

The price of keeping the center fixed is the two-factor allowance for $p$. No conclusion about the proportion of prime $p$ in either law follows. [The neighboring version](flips.md) keeps the first summand prime but moves the target.

## 2. Normalization and dependencies

This is an extension of our [weighted sieve draft](chen.md) and its [distribution estimates](dense.md). We use their notation $\theta=0.499$, $a=0.10$, $c=0.30$, $y=n^c$, $D=n^\theta$, $s=\theta/a$, the singular product $\mathfrak S(n)$ and the families $\mathcal D(E)$ of squarefree moduli. In decreasing order of prime factors the tests for that family are $p_1\cdots p_{i-1}p_i^2\le E$. The direct family also allows one extra prime $h\in[z,y)$ times an element of $\mathcal D(D/h)$, with product squarefree. All distribution estimates refer to moduli coprime to $n$. The common residue for the prime or product on the opposite side of a divisibility test is $n$. The local density for that test at a squarefree modulus $d$ is $\beta(d)=1/\varphi(d)$ when $(d,n)=1$ and zero otherwise.

Write $j=1$ or $j=\ell$ and $u=\log j/L$. Put

$$
 T_j=\frac{2\mathfrak S(n)M}{j\theta L},\qquad
 m_j=\frac{T_j}{(1-u)L},\qquad
 \mu_j=m_j^{-1}\sum_{x\in E_j}\delta_x .
$$

We show for each fixed degree $d$, outside $O_{A,d}(RL^{-A})$ exceptional primes and always for $j=1$ at large $n$, that every real Walsh polynomial $g$ through degree $d$ satisfies

$$
 0.014\,U g^2\le\mu_j g^2\le(5/3)\,U g^2, \tag{1}
$$

where $U$ is fair probability on the cube. In particular each such set has $\asymp m_j$ elements. Three ingredients require care. The weighted progression bounds must survive a prescribed prime, the passage to individual labels must be justified before selecting the polynomial, and switching the sieve consumes some of the available level.

## 3. The direct remainder with arbitrary signs on the prime labels

Put $w_j(p)=(\log r)\mathbf1_{n-p=jr,\ r\ \mathrm{prime}}$ on odd $1\le p<M$, with the value zero when the indicated representation fails. For $j>1$ drop $\ell\mid n$, costing $O(1)$ labels. Also drop terms with $r\mid n$. Their total number over all labels is $O(R\log n)$, so their divisor-weighted cost is negligible, by $\tau(p)\ll_\epsilon n^\epsilon$. Treat $j=1$ with the analogous omission.

For any character $\chi$ in a fixed bounded degree put

$$
 e_j(d,\chi)=
 \sum_{p:\,d\mid p} w_j(p)\chi((p-1)/2)
 -\mathbf1_{\chi=1}\frac{M}{j\varphi(d)} .
$$

For every $B>0$, uniformly over coefficients $|a_\ell|\le1$,

$$
 \sum_{d\ {\rm direct}}
 \left|\sum_{\ell} a_\ell e_\ell(d,\chi)\right|
 \ll_B nL^{-B}. \tag{2}
$$

We also use $\sum_d|e_1(d,\chi)|\ll_B nL^{-B}$. Here and below sums over prime labels exclude the dropped labels. These assertions concern progressions in the underlying variable $q\equiv n\bmod d$. We give the changes to [Sections 2–4 of the distribution argument](dense.md).

**Minor arcs.** For $j=1$ the same convolution identity for primes and the same Type I and II estimates apply on $n-M<q<n$. The phase in $q$ is reflected and translated. For the sum over $\ell$, the boxes have factors of lengths $P\asymp n/R$, $Q\asymp R$, with coefficients the logarithmic prime weight and the bounded signed prime label respectively. The product restriction is an interval. In the Type II argument use

$$
 V_0=P/\sqrt n,\qquad U_0=D/V_0.
$$

Now $V_0\gg n^{0.36}$ and $U_0\gg n^{0.099}$. The extra prime $h<n^{0.30}$ fits in **the second capacity**. Put it there first and use the greedy factorization for the other factors. For dyadic $u'\asymp U'$, $v'\asymp V'$ of the modulus, $P/(U'V'^2)$ and $Q/U'$ are still $\gg n^{0.001}$. These are precisely the length conditions used after Cauchy–Schwarz in that argument. The longer factor may now be as large as $O(n^{0.9})$. The collision multipliers, divisor estimates and inverse observation there are unchanged. No cancellation assumption on the label coefficients is used.

**Progression main terms.** For $j=1$ use the usual prime progression estimate with interval endpoints. For the product, the main density in the $p$ variable is the constant $\sum a_\ell/\ell$, since the log weight cancels the prime density of $r$. For clarity, in a unit class of modulus $v\le n^{0.4995}$ only labels coprime to $v$ can actually contribute. Restoring the others in the main term costs in total

$$
 \ll n\sum_{\ell}\frac1\ell\sum_{\ell\mid v,\, v\le n^{0.4995}}\frac1{\varphi(v)}
 \ll n L/R.
$$

The calculation in [Section 3 of the distribution argument](dense.md) applies to each fixed interval. Here are details for possibly signed coefficients. Split into multiplicative boxes of ratio $1+L^{-J}$ for a sufficiently large fixed $J$. A boundary of the product interval costs $O(nL^{1-J}+n^{0.4995})$ times a logarithmic factor, even in the sum of maxima over unit classes, since a number has at most two ordered prime representations of this product type. The corresponding main term is bounded by integrating in $r$ separately for each label. In a whole box, for the principal character and small conductors apply the prime number theorem in progressions with logarithmic moduli to the unrestricted prime $r$. The estimates are uniform in the other factor. For a nonprincipal character of small conductor the sum over $r$ has arbitrary logarithmic saving. The principal contribution uses the actual sum of signed labels, with no approximation of their distribution. Removing factors dividing an inducing modulus costs $O(n^{0.9}L^{O(1)})$ before division by the totient for each such character. For larger conductors use the same multiplicative large sieve. The bound at conductor scale $F$, apart from logarithmic factors and the reciprocal totient of the extension factor, is now
$O(n/F+n^{0.95}+\sqrt n F)$
since $P,Q\ll n^{0.9}$. This still gives arbitrary logarithmic saving after the small-conductor threshold is chosen.

**Digits.** Repeat the Fourier calculation for $p=n-q$. For dyadic major arcs the unit residues of $q$ give exactly the odd residues of $p$ modulo the dyadic denominator, since $n$ is even. The model on odd slots is twice the constant density just computed. All nonconstant Walsh characters average to zero there over the full range. The coefficient bound at rationals with an odd factor and the minor-arc argument are unchanged. This proves (2), including arbitrary label signs. Dropped small exceptional sets cost less than the stated errors.

## 4. Passing from the aggregate to almost every label

Equation (2) does **not** say we can put absolute values inside the sum over labels. Instead, for any one fixed vector $(b_d)$ bounded by a fixed logarithmic power, choose $a_\ell$ as the sign of the following inner sum and use (2) to obtain

$$
 \sum_\ell\left|\sum_d b_d e_\ell(d,\chi)\right|\ll_B n L^{-B}. \tag{3}
$$

This works for every desired $B$ by increasing the precision in (2). The vector can depend on $n$ and the interval, but must be the same across its prime labels.

Use the **actual linear weights** in [Sections 3–4 of the earlier sieve note](chen.md) on the first summand $p$.

1. For the lower estimate first sieve below $n^\kappa$ at level $n^{1/5}$, then use Buchstab subtraction and the supported upper weights at the successive smaller-prime cutoffs.
2. For each penalty prime $h\in[z,y)$ use upper weights at cutoff $z$ and level at most $D/h$ on the multiples of $h$.
3. For the overall upper bound use the supported upper sieve at level $n^{3a}$ and cutoff $z$.

Fix the mesh, tolerance and $\kappa$ before taking $n$ large. All these choices depend only on the model, including the omitted primes dividing $n$. For each estimate the weights can be combined into a single vector independent of $\ell$. In the preliminary lower sieve ordinary lower weights supported below $n^{1/5}$ suffice. In the subtractions the largest divisor prime identifies the subsequence. The support check for the upper weights and the artificial flags for divisors of $n$ are exactly those in [Section 3](chen.md). The resulting coefficients cost at most logarithmic powers. We use a **signed linear form** before taking its error in (3). Replacing its error by the sum of absolute errors for every individual modulus first would invalidate this step.

Apply (3) to these finitely many vectors. Markov's inequality at threshold $(n/R)L^{-J}$ and a union bound over the $O_d(L^{2d})$ characters through degree $2d$ allow any prescribed $J$ at the cost of $O_{A,d}(RL^{-A})$ labels. For $Ug^2=1$ the coefficient absolute sum of $g^2$ is $O_d(L^d)$. This gives the required negligible remainders simultaneously for all such $g$ on a good label. The model mass is $M/j$. For $j=1$ apply the direct estimate without Markov. Main terms of the fixed linear forms have the bounds in the earlier sieve proof, before its enlargement of the errors.

Write $S$ for the weighted sum on first summands free of primes below $z$, $S_h$ for its restriction to multiples of $h$. Before the removal of triple products, the lower main coefficient for $S-\tfrac12\sum_{z\le h<y} S_h$ relative to $T_j$ is

$$
 C_{\rm start}=
 \frac{s f(s)}{2e^\gamma}
 -\frac12\int_a^c\frac{sF((\theta-v)/a)}{2e^\gamma}\frac{dv}v .
$$

Here $f,F$ are the linear sieve functions and the sum is over primes. The coefficient can be approached from below to any fixed accuracy by the parameter choices. The upper coefficient for $S$ is at most $\theta/(3a)$ up to an arbitrarily small tolerance.

The word $p=1$ costs at most a logarithmic power per label. Repeated factors of a sifted $p$ cost $O(n/z)$ positions by summing $n/h^2$ over $h\ge z$. Each occurs for at most one prime label in the interval since $q=\ell r$ with $r>2R$. After logarithmic weights this is negligible for $j=1$ and negligible outside $O_A(RL^{-A})$ labels by a second Markov bound.


## 5. Switching with a prescribed factor

After excluding 1 and repeated factors, a rough $p$ with at least three factors contributes positively only in the following cases. There are either three primes at least $y$ (cost 1), or one prime in $[z,y)$ and two at least $y$ (cost $1/2$). This uses $a+3c=1$ and $p<n$. For upper estimates allow repeats, give the second shape its small prime first, and count ordered triples with divisors 6 and 2 respectively.

Use these products as the new sequence on $p$, with weight $g^2$, omitting $(p,n)>1$. Write $H_i$ for their masses, $i=0,1$ according to the number of small factors. Then
$$
 H_i=(I_i+o(1))M/L,\qquad
 \sum_{d\in\mathcal D(D),\ (d,n)=1}
 \left|\sum_{p\equiv n\bmod d} {\rm weight}_i(p)-H_i/\varphi(d)\right|
 \ll_B nL^{-B},
$$
with $I_i$ as in [Section 5 of the distribution note](dense.md). We also have the corresponding remainder estimate for individual characters with their actual masses, before the expansion of $g^2$.

Here are details of the change of range in this application of that note. The product variable is now $p<M$ and carries the digits directly. One can discard $p<n/L^J$ with any required logarithmic saving by taking $J$ large. Indeed the number of divisor incidences is bounded by a constant times
$\sum_{p<n/L^J}\tau(n-p)\ll nL^{1-J}+\sqrt n$
by pairing divisors. We have $\sup g^2\ll_d L^d$. The omission for common factors with $n$ costs $O(n^{1-a+o(1)})$ including incidences and weights. In the remaining product boxes the product of lengths is $\gg n/L^J$. Group the largest prime separately from the other two (or partition by the order of box sizes). The largest prime is at most $n^{1-2c}$ in shape 0 and at most $n^{1-a-c}$ in shape 1. The other two together are $O(n^{2/3})$. The Type II proof therefore applies. Use the same prime product progression calculation and the same dyadic major arcs. In the model density keep $\xi=\log p/L$ until after summing the Walsh expansion. Now $\xi=1+O_J(\log L/L)$ and the volume integral still varies by $O_J(\log L/L)$ by its Lipschitz boundaries. The normalized nonnegative $g^2$ has negligible mass on the discarded slots. This proves both assertions.

For $j=1$ sieve $q=n-p$ at level $D$ up to $n^{1/5}$. The upper coefficient after multiplication by $L$ and division by $T_1$ is at most $I_i+o(1)$, as in the [earlier switching step](chen.md). For $j=\ell$ first require $\ell\mid q$. The input main term is $H_i/(\ell-1)$. Sieve out primes of $q$ below
$$
 w=\sqrt E,\qquad E=D/(2R),
$$
apart from $\ell$. This leaves every $q=\ell r$ needed here since $r>w$. Omitting the test at $\ell$ changes $V(w)$ by a factor $1+O(1/\ell)$. One can use the same artificial flag as for primes dividing $n$.

The error moduli are $\ell d$ with $d\in\mathcal D(E)$ and $(d,\ell)=1$. They belong to $\mathcal D(D)$. Before inserting $\ell$ the earlier tests are unchanged, and the later ones cost a factor at most $2R$. For the inserted test, if it is first use $\ell^2\le D$. Otherwise let $h>\ell$ immediately precede it. The product through $h$ is at most $E/h$, so multiplying this prefix by $\ell^2$ gives at most $E\ell\le D$. Each resulting modulus arises from at most five labels since every label is at least $n^{1/10}$. Thus the full absolute error over labels and these moduli has arbitrary logarithmic saving, including the harmless flag losses. Apply the character union and Markov argument of Section 4 to these errors **before** choosing $g$.

The sieve parameter is 2, with $F(2)=e^\gamma$. Multiplying by $\log r\le(1-u)L$, the upper coefficient relative to $T_\ell$ is at most
$$
 I_i\frac{\theta(1-u)}{\theta-u}+o(1),
$$
since $\log E/L=\theta-u+O(1/L)$ and $\ell/(\ell-1)=1+o(1)$. As throughout, one may take an arbitrary fixed sieve tolerance first. The displayed expression also covers $j=1$ at $u=0$.

## 6. Margin and exact probabilities

The resulting lower coefficient is at least
$$
 C_{\rm start}-(I_0+I_1/2)\frac{\theta(1-u)}{\theta-u}-o(1).
$$
The loss increases with $u$. At $u=0.14$ the limiting expression is strictly above $0.015$ by the rational bounds in [the checker](check_switches.py), using [the integral calculation](chen.md). Since $u\le0.14+O(1/L)$ this leaves room for all fixed tolerances. Throughout the range $\log r=(1-u)L+O(1)$. Restoring any qualifying words removed due to common factors with $n$ costs only the negligible errors already estimated. This proves (1).

For completeness, the transfer in [the previous note](chen.md) uses only **finitely many** square comparison degrees for each fixed target degree $t$ and fixed error tolerance. Indeed, if no cutoff sufficed for that tolerance one could take a sequence of counterexamples satisfying (1) through successively larger degrees, contradicting [the transfer proposition](transfer.md). We can therefore use a single finite union of exceptional sets. No estimate uniform in a growing degree is needed.

Use multipliers in $[1/2,80]$ on the undeleted part of $\mu_j$. For each $\deg f\le t$ with $Uf^2=1$, the maximum integral exceeds $Uf$ by at least
$$
 \min(80\cdot0.014-1,1-(5/3)/2)\,3^{-t}
 -80(5/3)\sqrt{10^{-8}9^{-t}}-o(1)>0 .
$$
Indeed deletion loses at most $(5/3)\sqrt{10^{-8}9^{-t}}$ of the integral of $|f|$ by Cauchy–Schwarz. Apply separation as in [Section 6](chen.md), including normalization, and shrink the multiplier interval slightly. Rational approximation in the affine moment equations yields the stated probability ratio. This finishes the argument.

The exceptional set can depend on the required order. The result does not prescribe a particular small prime for all centers, give an effective starting point, or force a prime in the first coordinate. For the exact distinction between testing a few bits and testing a polynomial in **all** the bits see [the threshold note](thresholds.md).

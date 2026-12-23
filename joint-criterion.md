# A joint residue criterion and the special role of three

**Research note · v1.15 · 23 December 2026.** Human-directed research developed with OpenAI Codex. Unrefereed. [中文导读](zh-v115.md) · [A sharp distance test and a 68-bit example](alternating.md) · [Finite interactions](wheel10.md) · [The unfiltered theorem](single-band.md)

## 1. Which problem is being classified?

Fix $h\ge1$, $r=h^2+2$, $b=r-1$, even $n$, $0\le x<2^b$, $p=2x+1$ and $q=n-p$. For the prime application take $2^{b+2}\le n<2^{b+3}$. Fix arbitrary signs $\sigma_i$ for $0\le i<b$. Write
$$
 y_*=1,\qquad y_i=\sigma_i(-1)^{x_i},\qquad S=\sum_{j}y_j
$$
with the anchor included in the sum. A law is fair when every distinct pair of the $r$ signs has mean product zero. Equivalently, every two bits of $x$ are jointly uniform. Reversing all signs preserves pair products. Whenever the anchor is free, normalize by multiplying all signs by $y_*$ before decoding the word. In this representation
$$
 p=2^b-y_*\sum_{i=0}^{b-1}\sigma_i 2^i y_i .
$$

For a squarefree odd product $D$ the old words obey
$$
 |S|\le h,\qquad \gcd(pq,D)=1 .
$$
This is a unit-residue condition. It excludes a label equal to a tested prime as well as larger multiples. [The full 10-bit census](wheel10.md) treats the proper-divisor convention separately.

Fix an outside word $z$ in sign coordinates, $c=|\sum_j z_j|>h$. We test whether **one** new word $z$ can be added to the old words to support a fair law. Weights are chosen freely and may vanish. Let $w_D$ be the least possible mass on $z$, with $+\infty$ for impossibility. The filter acts on old words. If the new point must pass as well, check it separately.

## 2. Exact reduction for every size

Normalize $z_*=1$. Partition the actual positions by the pair
$$
 (z_i,\ \sigma_i 2^i\bmod D).
$$
Let the groups be indexed by $j=1,\ldots,s$, with sizes $m_j$, signs $v_j$ and residue coefficients $a_j$. Write $U_j$ for the sum in group $j$. List the integer tuples satisfying
$$
 U_j\in\{-m_j,-m_j+2,\ldots,m_j\},\qquad
 |1+\sum_j U_j|\le h,
$$
$$
 P=2^b-\sum_j a_j U_j,\qquad
 \gcd(P(n-P),D)=1 .
$$

**Exact criterion.** Add the distinguished tuple $U_j=m_j v_j$ for $z$. On this list find probabilities with
$$
 \mathbb E U_j=0,\qquad \mathbb E U_j^2=m_j,\qquad
 \mathbb E U_jU_k=0\quad(j\ne k).
$$
Minimizing the distinguished mass gives exactly $w_D$.

Necessity follows by summation. Conversely fill each group uniformly at its prescribed sum and independently given all sums. Every individual mean is zero. The mean of each within-group pair is zero by the squared-sum identity, and cross-group products have mean zero by conditioning. The residue and band tests are constant on each tuple. The distinguished tuple determines just the one point. There are at most $2\varphi(D)$ groups, with $\varphi(D)$ the number of invertible residues. For $D=1$ use the sole residue. At most $1+s(s+3)/2$ tuples need positive mass at an optimum. If more columns are used, a linear dependency among the moment columns including normalization lets one vary the masses until one vanishes. At an optimum such a two-sided variation cannot improve the cost, so it preserves it.

This works even with several interacting primes. For a finite set of tested primes, the products minimal under divisibility among those with $w_D=+\infty$ determine all failures by upward closure. There can be several incomparable minimal failures.

## 3. Stability theorem

Let $D_3=\gcd(D,3)$. In this single-point problem, uniformly over the sign changes, the center and the outside word,
$$
 \boxed{w_D=w_{D_3}}
$$
whenever
$$
 h\ge128,\qquad 36D b^9\exp(-h/(64D^2))<1. \tag{1}
$$
In particular this holds eventually for **every fixed product**, or if $D=o(\sqrt{h/\log h})$. The sufficient bound is conservative. For $D=1,3$ the identity is automatic. After this reduction at most four group sums and fifteen equations including normalization suffice.

The result concerns a fixed family of bands and a single extra word. It does not say that every finite sieve has no effect in smaller dimensions, or that sieving to the square root of $n$ is covered. Primality of $q$ is not inferred from a fixed number of tests.

### A slice lemma

Take $N\le b$ binary coordinates with exactly $K$ ones, with uniform measure $\nu$ on that slice. Consider
$$
 L(x)=c_0+\sum_i a_i x_i \pmod m,\qquad 2\le m\le D.
$$
Suppose that after fixing any at most four coordinates in any possible way, the remaining $N'$ coordinates have fraction $\rho$ of ones. For every nonzero frequency $t\bmod m$ assume there are $J$ disjoint pairs of remaining positions on which the coefficients $ta_i$ are unequal modulo $m$, with
$$
 4\rho(1-\rho)J\ge h/64 . \tag{2}
$$
The pairs may depend on the conditioning and the frequency. Under (1), **every residue** of $L$ supports a law matching all first and second moments of the whole slice.

To prove this, use $e_m(a)=\exp(2\pi i a/m)$. The modulus of the conditional Fourier average at $t$ is bounded by $N'+1$ times
$$
 \max_{\theta}\prod_i|1-\rho+\rho e^{i\theta}e_m(ta_i)|.
$$
Indeed integrate the product against the frequency selecting the prescribed number of ones. The normalizing binomial probability at its integer mean is a mode, hence at least $1/(N'+1)$. Each factor is at most $\exp(-2\rho(1-\rho)\sin^2(\phi_i/2))$ where $\phi_i$ is its phase angle. On each unequal pair the sum of the squared sines is at least $1-\cos(\pi/m)\ge 2/m^2$. The conditional average is therefore at most
$$
 \eta=(b+1)\exp(-h/(64D^2)).
$$
Fourier inversion shows that the conditional probability of the desired residue differs from $\alpha=1/m$ by at most $\eta$. In particular, if $I$ indicates that residue, then $|\mathbb E_\nu[(I-\alpha)M]|\le\eta$ for every squarefree monomial $M$ of degree at most four. Impossible conditioning events contribute zero.

For clarity we give the step turning approximate counts into **exact** moments. Let $\Pi$ be orthogonal projection onto the restrictions of real polynomials of degree at most two, with respect to $\nu$. Its kernel $K_0(x,y)$ is the sum of the products of an orthonormal basis at $x,y$. Permutation invariance makes the diagonal constant, equal to the dimension $d\le1+N+\binom N2\le b^2$. Thus $|K_0|\le d$ by Cauchy-Schwarz.

For fixed $x$ the kernel is a polynomial of degree at most two in $j=|\operatorname{supp} x\cap\operatorname{supp} y|$. Average a polynomial representation over permutations preserving $x$ to see this. If $K>N/2$, first complement every coordinate, changing the constant and signs in $L$ and preserving the hypotheses. Now overlaps start at zero. The coefficients in the basis $1,j,\binom j2$ are successive differences at zero, bounded by $d,2d,4d$ respectively. If fewer overlap values occur, use only the needed terms. Expanding in monomials of $y$ gives total absolute coefficient sum at most $d(1+2N+4\binom N2)\le3b^4$.

On this polynomial space let $E f=\Pi((I-\alpha)f)$. Insert $f=\Pi f$ on the right. The resulting kernel is
$$
 \mathbb E_{\nu,y} K_0(x,y)(I(y)-\alpha)K_0(y,z).
$$
Its absolute value is at most $9b^8\eta$, by the monomial bound and $y_i^2=y_i$. Hence the operator norm for the supremum norm is at most $18b^9\exp(-h/(64D^2))<\alpha/2$. The geometric series gives $g=(\alpha\,\mathrm{Id}+E)^{-1}1$ with $\|\alpha g-1\|_\infty<1$. Therefore $Ig$ is a nonnegative density and $\Pi(Ig)=1$. Integrating against the constant and all degree-two polynomials proves the claim.

### Proof of stability

Since the support only shrinks, $w_D\ge w_{D_3}$. Assume $w_{D_3}$ finite. Orient the candidate so that its signed sum is $c$. The unfiltered necessary condition in [Theorem 1](single-band.md) gives $c^2\ge3r-2$, in particular $c>1.7h$. Its plus group has $(r+c)/2$ positions and its minus group has $k=(r-c)/2$. Write $e_i=\sigma_i(-1)^i$ on the actual positions.

In a fixed group, after conditioning on the anchor, $p$ as a function of the indicators of negative signs has coefficients $2y_*\sigma_i 2^i$. At a nonzero frequency modulo $m$ their equality is determined by $\sigma_i2^i$ modulo $m'=m/\gcd(t,m)$. If $m'$ contains a prime at least 5, adjacent indices cannot give equal coefficients, since that would require $2\equiv\pm1$ modulo that prime. So the largest equal class among any selected indices has size at most $\lceil b/2\rceil$. If $m'=3$, the classes are precisely the two $e_i$ signs.

For a multiset of $N'$ symbols with largest multiplicity $s$, one can form $\min(\lfloor N'/2\rfloor,N'-s)$ disjoint unequal pairs. Pair the largest class against its complement when it is a majority. Otherwise order equal symbols consecutively and match the first half with the next half, dropping the last element if needed.

**Case I.** Either $3\nmid D$ or the actual positions of the candidate plus group include at least $h/16$ of each $e_i$ sign. Use the optimal unfiltered construction in [Section 2](single-band.md), which puts mass $2/(c^2-h^2)$ on the candidate and uses old points oriented to $S=h$. The sum $V$ on the minus group can be restricted to $|V|\le\sqrt{k}+2$. In fact its required second moment is at most $k$, so the lattice interpolation there can use as endpoints the smallest opposite magnitudes of the correct parity at least $\sqrt{k}$ (use 0 when $k=0$). They lie in $[-k,k]$.

Condition on the entire minus group and the anchor. The free actual plus group is now uniform on a slice of size $N\ge(r+c)/2-1$ with absolute sum at most $h+\sqrt{k}+3$. Even after fixing four places its fraction of negatives lies between $1/5$ and $4/5$ for $h\ge128$. For $m'=3$ the smaller class has size at least $h/16-4$. In the other case at least $N-4-\lceil b/2\rceil$ indices remain outside the largest class. Thus at least $h/32$ pairs are available and (2) holds. Pick any residue of $p$ modulo $D$ other than $0,n$ modulo each prime factor. Such a choice exists by coprimality of the factors. Apply the slice lemma separately in every conditioning event. This preserves the constant, each mean and every pair moment on the old law, and hence preserves the optimal cost.

**Case II.** Suppose $3\mid D$ and all but fewer than $h/16$ of the actual plus positions have one common $e_i$ sign. Let $G$ consist of these common positions, with
$$
 N=|G|\ge (r+c)/2-1-h/16.
$$
Use any optimal law for $D_3=3$. On its old part average over permutations of $G$. These permutations preserve $S$, the candidate, and $p\bmod3$. They preserve the combined fairness since the full law may be permuted with the candidate fixed.

Condition on the other positions. On $G$ the resulting law is uniform at its given sum. Each sign must occur at least $N-(r+h)/2$ times since $|S|\le h$. Even after four more places are fixed at least $h/5$ of each remain. Work modulo $m=D/3$, omitting this step if $m=1$. On $G$ the coefficients up to a common invertible factor are $(-2)^i$. For any prime at least 5 the order of $-2$ modulo that prime is at least four, since the first three powers minus one have no such factor. Thus each equal class at a nonzero frequency has at most $\lceil b/4\rceil$ members. There are at least $N'/3$ disjoint unequal pairs, where $N'$ is the remaining size, and $\rho(1-\rho)\ge h/(10N')$. This proves (2). Use the slice lemma to impose a permissible residue modulo $m$. The residue modulo 3 has already been fixed. This preserves the same mass on the candidate and completes the proof.

## 4. What this leaves open

The reduction allows the congruences to interact in small dimension. It even allows one to impose a single exact residue in the proof when only the primes at least five are being added. It makes no assumption about random primes. Its main limitation is the size of the product. The growth in (1) is far too slow to turn all surviving labels into prime pairs by trial division. The next [distance theorem](alternating.md) treats the remaining modulus three, and the [finite census](wheel10.md) separately imposes every proper-divisor test in a small complete window.

# From quadratic tests to a common law on a sign cube

**Research note · v1.3 · 22 December 2026.** Human-directed work with OpenAI Codex, unrefereed. [Prime plus almost prime](sieve.md) · [中文导读](zh-v13.md)

Suppose a sequence of finite measures integrates squares of low-degree polynomials within two fixed factors of the fair cube average. We show that the same comparison transfers to the positive part of every bounded-degree polynomial, up to a vanishing error. The constants must work at **each fixed degree**, even though the final target degree may be small. There is no rate of convergence in this proof.

For related background on limits under the independent input law see Herry, Malicet and Poly, [*Limit distributions for polynomials with independent and identically distributed entries*](https://arxiv.org/abs/2412.06749). We need comparison with a second measure which can have dependent coordinates. We give the argument in full. We make no claim of priority.

## 1. The transfer statement

Let $U_j$ denote uniform probability on a sign cube of dimension $b_j$, and let $\mu_j$ be finite positive measures on the same cubes. Write $U_j g$ for an integral and $\|g\|_2^2=U_j g^2$. Degree always means multilinear degree after using $X_i^2=1$.

**Proposition.** Fix $0<c\le C<\infty$. Suppose for every fixed $r$ and every real polynomial $g$ of degree at most $r$,

$$
 (c-o_r(1))U_j g^2\le\mu_j g^2\le(C+o_r(1))U_j g^2.
 \tag{1}
$$

The errors are uniform over $g$ as $j\to\infty$. For each fixed $t$ and each fixed nonnegative Lipschitz function $\Phi$ on the real line, uniformly over $\deg f\le t$, $\|f\|_2\le1$,

$$
 cU_j\Phi(f)-o(1)\le\mu_j\Phi(f)\le CU_j\Phi(f)+o(1).
 \tag{2}
$$

In particular one may use $\Phi(u)=\max(u,0)$. This statement concerns continuous tests. Passing discontinuities at atoms would need more information.

The obstacle in an argument based only on scalar moments is that the distribution of a high-degree polynomial need not be determined by its moments. We first approximate it by a polynomial in variables that individually have Gaussian moment bounds.

## 2. Decomposition by degree

Assume a failure of (2) along a sequence with a fixed error of one sign. Fix a nonprincipal ultrafilter $\omega$ on this sequence. This lets all bounded scalar sequences have simultaneous limits, preserving inequalities and finite sums and products. For each $r$ take the Hilbert space of sequences of homogeneous Walsh polynomials of degree $r$ with bounded $L^2(U_j)$ norms, identifying sequences whose norm tends to zero along $\omega$. The inner product is the ultralimit of the inner products.

For clarity, completeness follows by taking a Cauchy subsequence with successive distances below $2^{-k}$. Use representatives for which the first $k$ successive distances are below $2^{1-i}$ at steps $i\le k$ on nested sets in $\omega$, also imposing $j\ge k$. On a given index use the representative reached after the largest applicable $k$, or the initial one if none apply. The convergent geometric bound gives a bounded representative of the limit. The degree-zero space consists of scalars.

Take finite orthogonal sums for bounded degrees. Products are well-defined and continuous between such spaces with the output degree bounded by the sum of the input degrees. Indeed, the Boolean hypercontractive inequality $\|g\|_p\le(p-1)^{r/2}\|g\|_2$ for $p\ge2$ and $\deg g\le r$, with Hölder, bounds the $L^2$ norm of a product. The fourth-moment case suffices for multiplication.

For $r\ge2$, let $W_r$ be the closed linear span of the degree-$r$ components of products $uv$ of homogeneous degrees $a$ and $r-a$, $1\le a<r$. Consider elements in $W_r^\perp$ and, at degree one, the entire degree-one space. Call these elements the basic variables for this proof.

Every bounded-degree element is an $L^2$ limit of ordinary polynomials in finitely many basic variables, with weighted degree bounded by its original degree. To see this, project onto $W_r$ and its complement. Approximate the first projection by a finite sum of the indicated top components. Each is the actual product minus terms of lower degree. Induct on degree for both factors and the lower terms, using continuity of products. The finite list of variables can depend on the requested precision. Its length is fixed along the sequence once the precision is fixed.

## 3. Gaussian moment bounds for the basic variables

Let $h$ be a degree-$r$ basic variable represented by $h_j=\sum_{|S|=r}c_{j,S}\chi_S$, with $\chi_S=\prod_{i\in S}X_i$. We claim for every fixed $m\ge1$,

$$
 \lim_\omega U_j h_j^{2m}\le(2m-1)!!\,\|h\|_2^{2m}.
 \tag{3}
$$

For $1\le a<r$ form the matrix indexed by $a$-sets $I$ and $(r-a)$-sets $J$ with entry $c_{j,I\cup J}$ for disjoint sets and zero otherwise. Its operator norm tends to zero along $\omega$. Otherwise take left and right maximizing unit vectors at each index and turn them into homogeneous polynomials in the Walsh basis. The inner product of their product with $h$ would be nonzero, contradicting orthogonality.

Use the symmetric ordered tensor with entries $c_{j,S}/r!$ if its indices are distinct with set $S$, and zero otherwise. Its Frobenius norm squared is $\|h_j\|_2^2/r!$. Each nontrivial matrix flattening has operator norm tending to zero, since ordering merely repeats rows and columns a bounded number of times, with the indicated fixed scaling and zero entries for repetitions.

Replacing the independent signs one by one by independent standard Gaussians can only increase the even moment. Conditional on all other coordinates, expand $(A+Bx)^{2m}$. Odd terms vanish, and Gaussian even moments dominate sign even moments with nonnegative coefficients.

Apply the Gaussian pairing formula to the resulting homogeneous multilinear form. Draw a vertex for each of the $2m$ copies, and join paired slots. A loop gives zero. Pairings in which each vertex sends all its $r$ edges to a single partner contribute in total $(2m-1)!!\,\|h_j\|_2^{2m}$, since each paired pair has $r!$ matching orders. This also covers degree one.

Every other nonzero diagram has two vertices sharing exactly $a$ edges for some $1\le a<r$. Contract those vertices over **all** their common edges. The Frobenius norm of the result is at most the operator norm of the corresponding flattening times its Frobenius norm, hence tends to zero. Merge any two remaining adjacent tensors at a time over all shared indices. Cauchy–Schwarz bounds the resulting Frobenius norm by the product of the input norms. No internal edges are left at any merge. Disconnected components multiply. There are only finitely many diagrams for fixed $r,m$, proving (3).

## 4. Comparison on a finite list, then approximation

Take a finite vector $H_j$ of basic representatives. Its pushforward measures under $U_j,\mu_j$ have bounded masses and are tight by (1) and the second moments. Take their simultaneous weak limits along $\omega$, denoted $\nu,\xi$. Equivalently, use compactness of the closures of the two tight families in the weak topology. Higher even moments of each coordinate are bounded by hypercontractivity and (1), so polynomial integrals pass to these limits by truncation.

By (3), each coordinate under $\nu$ has finite exponential moments of every linear order, as is seen by expanding the hyperbolic cosine. The same holds under $\xi$ by (1) on powers of a coordinate. Hölder gives exponential integrability of all linear combinations under $\nu+\xi$.

Applying (1) to $P(H_j)$ for each fixed polynomial $P$ gives

$$
 c\int P^2\,d\nu\le\int P^2\,d\xi\le C\int P^2\,d\nu.
$$

Polynomials are dense in $L^2(\nu+\xi)$. If a function is orthogonal to them, multiply the measure by that function. The resulting finite signed measure has zero Fourier transform by the exponential series and Cauchy–Schwarz, so is zero. Approximating indicators now gives $c\nu\le\xi\le C\nu$ as measures. Hence the comparison holds for $\Phi(P)$, whose integrals also pass to the limit by polynomial growth.

By Section 2 choose $P(H_j)$ approximating $f_j$ with arbitrarily small limiting $L^2(U_j)$ error. The approximation also has small limiting $L^2(\mu_j)$ error by (1), applied to the difference. Lipschitz continuity and bounded total masses control both changes in the integrals. Sending the approximation error to zero proves (2), contradicting the assumed failure.

## 5. Explicit bounded weights and deletions

Suppose (1) holds with $c=9/20$ and $C=6/5$, and $\mu_j$ is a constant mass per point on a set $B_j$. For each fixed $t$ and all sufficiently large $j$, delete any fraction at most

$$
 \delta=10^{-4}9^{-t}
$$

of its points, obtaining the restriction $\mu'_j$ to the remainder. We claim one may multiply the remaining masses by numbers strictly between $a=4/5$ and $A=12/5$ to reproduce $U_j$ on **all** polynomials of degree at most $t$. This includes normalization and gives a ratio below 3.

For $\|f\|_2=1$, write $f_+=\max(f,0)$ and $f_-=\max(-f,0)$. The largest integral obtainable with multipliers in $[a,A]$ is $A\mu'_j f_+-a\mu'_j f_-$. By (1), (2) and Cauchy–Schwarz on the deleted mass, this exceeds or equals

$$
 U_j f+\min(Ac-1,1-aC)U_j|f|-AC\sqrt{\delta}-o(1).
$$

The minimum is $1/25$. Interpolating the first and fourth moments gives $U_j|f|\ge3^{-t}$, so the surplus is at least $(0.04-0.0288)3^{-t}-o(1)>0$. These bounds are uniform over all directions and deletions.

The attainable vectors of integrals of the Walsh basis form a compact convex set. The strict surplus in every direction implies membership of the target by separation, even if the interval of multipliers is slightly shrunk. The resulting weights on the points can be taken rational. The affine equations have rational coefficients and right sides, so rational solutions are dense in their real solution space, and strict positivity and a ratio below 3 are open conditions. A uniform law on every set of at most $t$ positions follows by expanding the pattern indicators.

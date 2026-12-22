# Many near matches on both sides of every large center

**Research draft · v1.6 · 22 December 2026.** Human-directed work with OpenAI Codex. Unrefereed, with no priority claim. [中文导读](zh-v16.md) · [Count identities and finite examples](panels.md) · [Previous window estimate](windows.md)

Suppose a low-degree polynomial separates the true Goldbach words from the fair bit moments. Can its negative region be starved of primes on one side, or located in different parts of the two prime lists? The following argument rules out both mechanisms at a specified resolution. It does not force equality of the two words.

## 1. Statements

Use the notation of [the count identities](panels.md). Write $L=\log X$, fix $t\ge1$ and $\epsilon>0$, and take a power of two $B=2^r$ with

$$
 X^{8/33+\epsilon}\le B\le N=X/4 .
$$

Partition $[0,N)$ into aligned panels of length $B$. All assertions hold for every sufficiently large even $n\in[X,2X)$ and every such $B$. Constants may depend on the fixed parameters. We retain the omission of word zero. A visible record within a panel has

$$
 i=zB+a,\quad j=zB+c,\quad a\ne c,\quad
 p_i+q_j=n+2(a-c).
$$

**A. Simultaneous entry into the negative region.** There is a constant $\gamma>0$ such that for **every** real mean-zero Walsh polynomial $f$ of degree at most $t$ and uniform second moment one, at least $\gamma N/B$ panels each contain two subintervals $I_0,J_0$, in that order, separated by at least $\gamma B$. Intersect both with $\{f<-\gamma\}$ to obtain $I,J$. Each of the four off-center counts $C_{II},C_{IJ},C_{JI},C_{JJ}$ is at least $\gamma B^2/L^2$.

In particular there are $\gg NB/L^2$ records **in each direction** at displacements of magnitude comparable to $B$, with both endpoint words deep in the same negative region. For an actual separator, every one of these dense tables must satisfy the exact equality

$$
 C_{IJ} C_{JI}=C_{II} C_{JJ}.
$$

This follows from the four-count formula because neither $I$ nor $J$ contains a central hit. An independent lower bound giving even one strict gap for each potential separator would rule out failure. The abundance result by itself allows equality in all the tables.

**B. Measuring the damage required to break a law.** For any subset $S$ of the words, divide each panel into four equal consecutive parts. For each part $D$ in turn take $J,K$ to be the next two parts cyclically, set $I=D\cap S$ and form the visible statistic

$$
 R(S)=\sum_{\substack{D\\ C_{KJ}>0}}
      \frac{C_{IJ}C_{KI}-C_{II}C_{KJ}}{C_{KJ}} .
$$

For any fixed $A_0>0$, **simultaneously for all subsets**,

$$
 0\le |A\cap S|-R(S)\ll_{A_0,\epsilon}N L^{-A_0}.
 \tag{1}
$$

Consequently $0\le\kappa_t(A)-\min_f R(S_f)\ll N L^{-A_0}$ for the deletion threshold and closed sublevel sets in [equation (2) of the first note](panels.md). A positive minimum is a certificate. A zero minimum leaves room for a small number of decisive words. This is an absolute error on the scale of the whole cube. It cannot decide isolated hits.

**C. An exact law on noncentral records.** For any fixed tolerance $\delta>0$ one can retain $\gg NB/L^2$ within-panel records such that a single positive rational probability law on them makes every set of at most $t$ of the $b+r$ bits of $(z,a,c)$ jointly uniform. Each probability is within relative error $\delta$ of equal weight on that retained set. We can even require that $a,c$ differ at between $r/3$ and $2r/3$ bits on every retained record. Thus the two first-prime candidate words agree on all $b-r$ prefix bits, while their suffixes are always far apart in Hamming distance. The shared prefix is counted once. The reference distribution has independent suffixes. A law on these records does not give a law on the hidden diagonal.

The analytic input for all three statements is the local Fourier estimate below. No conjecture on prime pairs at a fixed target enters the argument.

## 2. Prime moments in aligned blocks

Here and below $D$ can denote a dyadic length with $X^{8/33+\epsilon/2}\le D\le N$. Denote by $w$ the weight $\log p$ on odd primes and zero elsewhere. Put $w_1(i)=w(2i+1)$ and $w_2(i)=w(n-2i-1)$, set to zero at $i=0$.

**Block lemma.** Fix a degree $m$ and positive precisions $P,A_0$. Outside $O((N/D)L^{-A_0})$ aligned blocks of length $D$, for both lists $\ell=1,2$ and every character on at most $m$ suffix bits, we have

$$
 \frac{1}{2D}\sum_{a<D} w_\ell(zD+a)\chi_S(a)
 = \mathbf 1_{S=\varnothing}+O(L^{-P}).
 \tag{2}
$$

The exceptional blocks can depend on $n,D$. The estimates are uniform in these parameters. The characters may use any of the suffix bits.

### Local Fourier input

Use $e(x)=\exp(2\pi i x)$ and $\widehat g(\alpha)=\sum g(j)e(j\alpha)$. For any desired $F$ choose $Q=L^U$ with $U$ sufficiently large and set

$$
 \nu(j)=\sum_{q\le Q}\frac{\mu(q)}{\varphi(q)}
             \sum_{a\bmod q,\ (a,q)=1} e(aj/q).
$$

For each of the two ranges $(0,X/2]$ and $(X/2,2X]$, restrict $w-\nu$ to that range and extend by zero to give $g$. Then

$$
 \sup_{|V|=1/(2D)}\int_V|\widehat g|^2\ll X L^{-F}.
 \tag{3}
$$

We use [Matomäki, Radziwiłł and Tao, Proposition 3.4, equations (62) and (63)](https://arxiv.org/pdf/1707.01315#page=35), with the reduction to the model detailed in [the window note, Section 2](windows.md). The exponent $8/33$ is taken directly from (63). The $D$ here has a fixed power of slack. At a dyadic scale $Y$, use a smaller slack in the proposition. The annular estimate (62) controls the part near small denominators outside the central major arcs. Estimate (63) handles the rest. On the central arcs use the prime number theorem in progressions with logarithmic moduli, with the same main term for $\nu$. Passing from the von Mangoldt weight to odd prime logarithms costs $O(\sqrt Y\log^2 Y)$ in global squared norm.

For the lower range, split into dyadic intervals $(Y,2Y]$ down to $Y\asymp X L^{-V_0}$ with $V_0$ fixed and large. The same choice of $Q$ works throughout since $\log Y\sim L$. In the reduction choose the exponents for the minor-arc estimate first, then $U$ with slack, then the width exponent on the major arcs. Enlarging the model cutoff within this allowance only adds major arcs with the same matching main term. The local length $1/(2D)$ is small enough on each piece. Add local norms using $\sum\sqrt Y\ll\sqrt X$. On the omitted initial segment Parseval and $|\nu|\le Q$ cost $O(XL^{-V_0}(L+Q)^2)$ in squared norm. Take $V_0$ large after $U$.

### Passing from sliding frequencies to disjoint blocks

For consecutive integer blocks $J_z$ of length $T=2D$ with common alignment, and any real $\beta$, we claim

$$
 \sum_z\left|\sum_{j\in J_z}g(j)e(\beta j)\right|^2
 \ll T X L^{2-F}. \tag{4}
$$

By duality pair the inner sums with coefficients $c_z$ of squared sum one. Up to a phase and a translation or reflection in frequency, the test transform is

$$
 \left(\sum_{h=0}^{T-1}e(h\alpha)\right)
 \left(\sum_z c_z e(zT\alpha)\right).
$$

The second factor has squared integral $1/T$ on any interval of length $1/T$. Partition the circle into such arcs centered at $j/T$, with $|j|\le T/2$ and duplicate endpoints omitted. The first factor is $O(T/(1+|j|))$. Apply Cauchy–Schwarz on each arc using (3), then sum the harmonic series and square. This proves (4), even if the blocks are listed in reverse order.

For each prime side choose the blocks of integers corresponding to the $D$ odd arguments on that side, filling even slots with zero. On the first side they start with $2zD+1$, and on the second with $n-2(z+1)D$. The possible even boundary at $X/2$ is harmless. A suffix character on the odd slots, zero on even slots, is periodic of period $2D$ with Fourier coefficient absolute sum $O_m(L^m)$. Indeed each bit is a square wave with sum $O(L)$ by geometric summation. Products convolve coefficients. Reflection and translation preserve the norm, and placing a period-$D$ sequence in the odd slots with zeroes in the even slots preserves it as well. Thus (4) and the triangle inequality bound the squared error of replacing $w$ by $\nu$, summed over blocks, by $O_m(D X L^{2+2m-F})$ per character.

In the model, denominators 1 and 2 contribute 2 on odd numbers. For any other contributing denominator $q$ the phase in the suffix variable has odd reduced denominator $d>1$ with $d\le Q$, since $q$ is squarefree. In the complete $D$-word sum, separate the selected bits and runs of unselected bits. Each selected bit costs at most 2, each run at most $d$ by geometric summation since powers of two are units modulo $d$. All nonconstant phases together contribute $O_m(2^m Q^{m+2})$, negligible against $D L^{-P}$. Omitting word zero costs at most $O(L)$ in the actual sums. Use the squared-error bound, then union over both sides and $O_m(L^m)$ characters, with $F$ sufficiently large. This gives (2).

For conclusion B take $D=B/4$. A good part contains at least one prime on each side by (2). A missing denominator requires one of its two anchor parts to be bad, so at most $O((N/D)L^{-A_0})$ target parts are lost. On the others the three-set identity is exact. Charging at most $D$ words per lost part proves (1) without any regularity assumption on $S$.

## 3. Two dense populations in the same negative region

For a real polynomial $h$ of degree at most $t$ on fair bits, write $\|h\|_p$ for its uniform norm. We use $\|h\|_4^4\le9^t\|h\|_2^4$. For completeness, writing $h=A+sB$ in a sign variable, expansion and Cauchy–Schwarz give $\|h\|_4^2\le\|A\|_4^2+3\|B\|_4^2$. Induct over the bits, using that $B$ has degree at most $t-1$. Interpolation then gives $\|h\|_1\ge\lambda\|h\|_2$ with $\lambda=3^{-t}$.

Split each panel into $K$ equal children of length $D=B/K$, where $K$ is a fixed power of two to be chosen. In this section $z$ indexes children in the entire interval. Write $f_z(a)=f(zD+a)$, $m_z=\mathbb E_a f_z$, $s_z=(\mathbb E_a f_z^2)^{1/2}$ under uniform suffixes. With $z$ uniform we have

$$
 \mathbb E m_z=0,\qquad \mathbb E s_z^2=1,\qquad
 \mathbb E s_z\ge\mathbb E|f|\ge\lambda.
$$

Put $Y_z=\lambda s_z/2-m_z$. Its mean is at least $\lambda^2/2$ and its second moment at most 4 since $|m_z|\le s_z$. Hence $\Pr(Y_z\ge\lambda^2/4)\ge\lambda^4/64$ by Cauchy–Schwarz. Discard $s_z>16/\lambda^2$, which costs at most $\lambda^4/256$ by the second moment. Discard the exceptional children of (2) with $m=4t$ and sufficiently large $P$. At least a fixed fraction $\alpha_t>0$ remains, independently of $K$ for large $X$.

On **each** remaining child, normalize either prime weight to probability $\mu$. The first, second and fourth moments of $f_z$ under $\mu$ differ from the uniform ones by $o(1)s_z^j$ at order $j$. Indeed the coefficient absolute sum of $f_z$ is at most $O_t(L^{t/2})s_z$ by Parseval and Cauchy–Schwarz. The $j$-th power has at most the $j$-th power of that bound. Use (2) with $P>2t+2$. Thus interpolation gives $\mathbb E_\mu |f_z|\ge(\lambda-o(1))s_z$, and

$$
 \mathbb E_\mu (f_z)_-
 \ge (\lambda s_z-m_z-o(1)s_z)/2 \ge \lambda^2/8
$$

for large $X$, where $x_-=\max(0,-x)$. The last bound uses $Y_z\ge\lambda^2/4$ and absorbs the error in $\lambda s_z/2$. The second moment is bounded in terms of $t$. By splitting at $\lambda^2/16$ and applying Cauchy–Schwarz above that threshold, both prime populations assign probability $\gg_t 1$ to $f_z<-\lambda^2/16$. Each individual prime weighs at most $\log(2X)$ before normalization, while the total is $(2+o(1))D$. This gives $\gg_t D/L$ prime indices on **each** side inside that same sublevel set.

Now take $K$ large enough that $\alpha_t K/2\ge3$. At least an $\alpha_t/2$ fraction of the parent panels have at least $\alpha_t K/2$ retained children, by counting. Choose two nonadjacent ones in each. Each cross count is $\gg_t D^2/L^2$. The within-child counts have the same lower bound since removal of the diagonal costs at most $D$. As $K$ is fixed, taking $\gamma$ small enough proves A. The good prime-moment blocks did not depend on $f$, so this works for every polynomial, including one selected after seeing the primes.

## 4. A joint distribution with no coincidences

Consider all triples $(z,a,c)$ in the ranges of Section 1, with temporary weights

$$
 \mu(z,a,c)=\frac{w_1(zB+a)w_2(zB+c)}{4NB}.
$$

For each fixed $P$ every character of degree at most $2t$ has integral under $\mu$ within $O(L^{-P})$ of its fair-cube value. To see this, factor the character into a prefix part and two suffix parts. Average over $z$ the product of the prefix sign and the two expressions on the left of (2) with $D=B$. On exceptional blocks each product is $O(L^2)$, so use $A_0>P+3$. On the rest multiply the moment estimates. The constant character gives total mass $1+O(L^{-P})$.

Keep only triples where the Hamming distance between $a$ and $c$ lies in $[r/3,2r/3]$, and where $p_i\ge X/L^{P+4}$. The first cut excludes at most $2\exp(-r/18)$ of the uniform cube by the binomial tail bound. For example, apply the exponential moment method to the sum of $r$ independent signs using $\cosh u\le \exp(u^2/2)$ and $u=1/3$. The second cut excludes $O(L^{-P-4})$ of it. Since the density of $\mu$ relative to uniform is $O(L^2)$, the retained measure $\mu'$ has the same moment estimates. It charges only noncentral records, and on its support every mass is $(1+o(1))L^2/(4NB)$. This also counts the records.

Let $v$ be the column of all characters up to degree $t$, constant first. For $G=\int vv^\top\,d\mu'$, products of two characters have degree at most $2t$. Thus $\|G-I\|_1=O_t(L^{t-P})$ in maximum absolute column sum norm. Take $P>t+3$. Then $G^{-1}e_\varnothing=e_\varnothing+o(1)$ in vector one-norm. Multiply each mass by $v^\top G^{-1}e_\varnothing=1+o(1)$ uniformly. The resulting integral of $v$ is exactly $e_\varnothing$, giving the required positive probability law. The equations for the probabilities have integer entries. Gaussian elimination over the rationals and rational approximation of the free variables preserve the strict positivity and the fixed tolerance for large $X$. This proves C.

**Scope.** The agreement is in the prefix and the two prime tests are on different indices. Even a long shared prefix, dense negative populations on both sides, and exact fixed-order moment matching on the free bits do not supply a positive gap in A. Forcing that gap at every center remains a prime-pair question. The finite programs in this release check the algebraic tests and concrete data. They do not verify the asymptotic argument.

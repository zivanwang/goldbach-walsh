# One change of binary coordinates for many three-factor layers

**Research draft · v1.9 · 22 December 2026.** Unrefereed. No priority claim. [中文导读](zh-v19.md) · [Finite transfers and negative sets](transport.md) · [Experiments](transport-data.md)

## 1. Statement

Let $X=2^k$, $M=X/2$, $N=X/4=2^b$, $L=\log X$. Let $m$ vary over even integers in any interval of length $H$ in $[X,2X)$, where $X^{1/3+\epsilon}\le H\le X$ for a fixed $0<\epsilon<2/3$. Let $p_x=2x+1$ for $0\le x<N$.

Fix an integer $t\ge1$ and constants $A,B,C>0$. Freeze the highest $j=\lceil C\log_2 L\rceil$ bits. On the remaining $l=b-j$ bits take a uniformly random permutation of coordinates followed by independent fair bit flips. Use **one** such map $g$ on every prefix.

**Claim.** Except for $O(H L^{-A})$ centers $m$ in the interval, a fraction $1-O(L^{-A})$ of these maps work as follows. For **every** odd $d\le L^B$ that is a product of two primes, possibly equal, with $(d,m)=1$, one can put a probability law on words $x$ satisfying
$$
 m=p_x+d r=p_{g x}+q',\qquad p_x,r,p_{g x},q'\ \text{all prime}. \tag{1}
$$
Both $x$ and $g x$ have exactly fair joint bits on every choice of at most $t$ coordinates. The law may depend on the label $d$. The same map works for all of them. The starting complement has exactly three prime factors counted with multiplicity, and
$$
 |p_{g x}-p_x|< M/2^j\le M/L^C .
$$
In fact each prefix separately admits an exact order-$t$ law on the suffix. All words satisfying (1) in that prefix may receive strictly positive rational probabilities. The choice of constants and orders is made before $X$ tends to infinity. For $B>2$ at least one such $d$ exists eventually, for example the square of an odd prime not dividing $m$ up to $L^{B/2}$, by the prime number theorem.

The two words are dependent. The claim is about their separate marginals. It does not say that a given three-factor representation can always be moved, that the shift is bounded, or that the center of a chosen window is good. Permuting coordinates is important to the argument. For contrast see the [small fixed masks](transport.md).

## 2. What a random signed permutation does

On an $l$-cube use uniform expectation $U$, characters $\chi_I$, and $\widehat a(I)=U(a\chi_I)$. Take two nonnegative densities $a,c$ of mean one and squared norms at most $L^K$, with $l\asymp L$. Here $a$ is the source and $c$ the destination. Put $g z=\pi z\oplus u$, with $u$ uniform and independent of the coordinate permutation $\pi$. For a fixed set $J$ put
$$
 Z_J=U_z\, a(z)c(g z)\chi_J(z).
$$
Averaging the translation alone gives mean $\widehat a(J)$. Orthogonality in the translation, then averaging the permutation, gives the exact identity
$$
 \mathbb E_g|Z_J-\widehat a(J)|^2
 =\sum_{I\ne\varnothing}|\widehat a(I\triangle J)|^2
 \frac{\sum_{|S|=|I|}|\widehat c(S)|^2}{\binom l{|I|}}. \tag{2}
$$
Indeed each destination character becomes a random sign character in $u$ times its permuted input character. Cross terms with distinct destination indices vanish.

Fix any desired power saving and any fixed maximum size of $J$. For $R<|I|<l-R$ the contribution is at most $L^{2K}/\binom l{R+1}$ by Parseval. Choose $R$ sufficiently large but fixed. For the other terms it suffices to have arbitrarily strong log savings for the **destination** coefficients on the layers $1\le|S|\le R$ and $0\le l-|S|\le R$. Their contribution is bounded by the squared maximum times $L^K$. We need only the **low** nonconstant coefficients of the source to be small for the mean.

Consequently, by Chebyshev and a union over any fixed polynomial in $L$ number of tests and populations, we may ensure $Z_\varnothing=1+O(L^{-F})$ and $Z_J=O(L^{-F})$ for $1\le |J|\le 2t$, with any fixed $F$, outside the required fraction of maps. To use this, choose $F$ first, select an adequate variance saving including the union, then $R$, then the arithmetic precisions. This avoids assuming estimates uniform in growing order.

The difficulty would be the very top layers. Coordinates in the middle are mixed among many sets, but the character involving **all** coordinates is only changed by a global sign. This is why ordinary low-order independence on both sides alone would not justify the variance bound.

## 3. Arithmetic densities on each prefix

Let $P(v)=(\log v)\mathbf1_{v\ {\rm prime}}$, taken as zero at nonpositive or nonintegral arguments. On each prefix use
$$
 W_d(x)=P(p_x)P((m-p_x)/d),
 \qquad W_1(x)=P(p_x)P(m-p_x).
$$
Let $\mathfrak S(m)=\prod_{\ell}(1-|\{0,m\}\bmod\ell|/\ell)/(1-1/\ell)^2$ over primes and
$$
 c_d=\frac1d\prod_{\ell\mid d}\frac{\ell-1}{\ell-2},\qquad c_1=1.
$$
For the labels of Section 1 including 1, every fixed $R_0$ and any desired $F,A'>0$, we claim outside $O(H L^{-A'})$ centers, simultaneously,
$$
 \sum_{x\ {\rm in\ prefix}} W_d(x)\chi_J(x)
 =\mathbf1_{J=\varnothing}\,2^{l+1}\mathfrak S(m)c_d+O_F(XL^{-F})
 \tag{3}
$$
for $|J|\le R_0$ on the suffix. For $d=1$ the same zero-main-term estimate holds if $l-|J|\le R_0$. All constants can depend on the fixed parameters.

### 3.1. Replacing the moving prime

We detail the changes to [the short-window argument](liouville.md). Use [Matomäki, Radziwiłł, Shao, Tao and Teräväinen, Theorem 1.1(ii)](https://arxiv.org/pdf/2411.05770#page=4). For $Y^{1/3+\epsilon'}\le U_0\le Y^{1-\epsilon'}$, on intervals of length $U_0$ starting in $[Y,2Y]$ outside a set of measure $O_D(Y(\log Y)^{-D})$, all the linear exponential sums of $\Lambda-\Lambda^\sharp$ on the interval and subintervals are $O_D(U_0(\log Y)^{-D})$. Here $\Lambda$ is the von Mangoldt function and
$$
 \Lambda^\sharp(v)=\prod_{\ell<R}(1-1/\ell)^{-1}
 \mathbf1_{(v,\prod_{\ell<R}\ell)=1},\qquad R=\exp((\log Y)^{1/10}).
$$
This is the linear-phase specialization with the maximal sum convention of that paper.

For each $d$, replace $P((m-p)/d)$ by $\mathbf1_{d\mid m-p}\Lambda^\sharp((m-p)/d)$, taking it to be zero off divisibility. For each character and prefix the sum over the centers of the absolute errors in (3) costs $O_D(HX L^{-D})$ for arbitrary fixed $D$. Proper powers cost $O(\sqrt X L^3)$ per center. To justify the rest let $T=\lfloor\min(H,X^{2/3})\rfloor$. Split $m$ into blocks of at most $T$ consecutive integers and dualize absolute values with bounded coefficients, zero on unwanted centers. Split $p$ on the prefix interval into clipped blocks of length $T$ on a grid. For each center block and prefix all starts of the enclosing intervals for $(m-p)/d$ can use a common $Y\asymp X/d$, since the prefix has length $M/2^j=o(X)$, the grid padding is $O(T)$ and $m-p\ge X/2$. Use enclosing length $3T/d$ in the cited theorem, which fits for some $\epsilon'>0$ since $d\le L^B$.

A real grid offset uniform on $[0,T)$ gives at most $O_{D'}((X/T)L^{-D'})$ exceptional rectangles in expectation per center block. Indeed for the full block $(y,y+T]$ and center block starting at $m_0$ take enclosing start $(m_0-y-T-1)/d$. The starts have spacing $T/d$, so integrate over a shift of one spacing and use the exceptional measure bound. Fix a suitable grid for that block. The model cutoff $R$ was fixed before this choice. On good rectangles the Fourier supremum in $v=m-p$ of the restricted difference sequence on multiples of $d$ is $O_{D'}((T/d)L^{-D'})$ by rescaling the frequency. Fourier inversion and Cauchy–Schwarz on the separate $m,p$ arrays cost at most $O(TL)$ times that supremum, by Parseval. The array on $p$ can include the bit character at no extra cost. Count bad rectangles trivially at $O(T^2 L^2)$ each. Sum over $O(H/T)$ center blocks with $O(X/T)$ rectangles each and take $D'$ sufficiently large. This proves the replacement estimate.

### 3.2. The progression calculation

Fix an allowed $m,d$ and omit $p\le R$, at negligible cost. For each prime $\ell<R$ the model excludes $(m-p)/d\equiv0\bmod\ell$ on $p\equiv m\bmod d$. At $\ell\nmid d$ this excludes $p\equiv m\bmod\ell$ and is automatic avoidance when $\ell\mid m$. At $\ell\mid d$ it discards one of the $\ell$ lifts of the prescribed unit residue. At 2 no odd prime is excluded. Intersections of the nontrivial exclusions give one reduced class modulo $de$, with $e$ the product of the chosen primes, even if $d$ and $e$ share primes.

Use inclusion–exclusion through $k_0=\lceil D_0\log L\rceil$ primes. The unsigned next sum bounds the error also with the bit signs. All moduli through that step are $X^{o(1)}$ and are distinct for fixed $d$. For the low characters use the prime progression estimate in [Section 2 of the sieve note](sieve.md), based on [Shao and Teräväinen, Theorem 4.3](https://arxiv.org/pdf/2006.05954#page=13). Its required prefix version for odd moduli $v\le X^{1/100}$ has main term $2^{l+1}\mathbf1_{J=\varnothing}/\varphi(v)$ and summed maximal unit-class error $O_D(X L^{-D})$.

Here is the adaptation. Expand the prefix indicator times $\chi_J$ on the **full** cyclic word range of length $N$. Its coefficient absolute sum is $O_{R_0}(L^{R_0+1})$, by the geometric sums for an interval and each bit square wave. The constant coefficient is $2^{-j}\mathbf1_{J=\varnothing}$. On a major arc whose rational denominator has a nontrivial odd factor, the product formula over the free low bits has the same first $b-O(\log L)$ cosine factors as before, except for at most $R_0$ sine replacements. Choose the number of factors so $2^{b-O(\log L)}\le\min(2^l,M/(100L^{2D_1}))$ and within a factor two of this minimum, with $D_1$ the major arc exponent. All arguments before multiplication by $\pi$ stay at distance $\gg L^{-D_1}$ from integers and half-integers by the odd denominator. The telescoping cosine product and replacing the bounded number of factors give coefficient $O(L^{O(1)}/M)$. The other factors have modulus at most one, including the fixed prefix factor. The minor arcs and the dyadic main terms now use the same **full interval** prime sums as in the cited proof. This proves the prefix version.

The unsigned main truncation error, apart from mass and logarithmic factors, is bounded by
$$
 \frac1{(k_0+1)!}\left(\sum_{2<\ell<R}\frac1{\ell-1}\right)^{k_0+1}.
$$
The inner sum is $O(\log L)$, so $D_0$ can be chosen for any log saving. Deleting $p\le R$ costs $X^{o(1)}$ even over all retained moduli. At primes dividing $d$ the lift fraction $1-1/\ell$ cancels the model factor, leaving the initial density $1/\varphi(d)$ times the ordinary singular factors away from $d$. Dividing by the ordinary factors at primes of $d$ gives precisely $c_d$ relative to $\mathfrak S(m)$. The omitted tail changes the product by $O(L/R)$ relatively. This proves the low-degree main term.

### 3.3. Characters near the top

For $d=1$ we also need high characters. On a fixed prefix, the product of all suffix signs is a fixed sign times $(-1)^{s_2(p)}$ since $p=2x+1$, where $s_2$ is the binary digit sum. A character omitting at most $R_0$ suffix bits is this product times a low character. We use the power saving
$$
 \sup_{\alpha\in\mathbb R}\left|
 \sum_{v\le M}\Lambda(v)(-1)^{s_2(v)}e^{2\pi i\alpha v}
 \right|\ll M^{1-\delta}
$$
for some $\delta>0$, by [Mauduit and Rivat, *Prime numbers along Rudin–Shapiro sequences*, Theorem 1, equation (8) and the digit-sum example just above it](https://ems.press/content/serial-article-files/32075?nt=1#page=4). In their notation take base two and digit phase $1/2$, so their Fourier decay exponent grows linearly and the carry property holds. Directly, a carry past the extra digits requires a run of ones, and the normalized Fourier product is bounded by pairing adjacent factors $|\sin(\pi u)\sin(2\pi u)|$ whose maximum is less than one.

Remove prime powers at trivial cost. Expand the prefix and omitted bits into additive phases as above, now on the prime argument, and enforce each progression by additive characters of coefficient absolute sum one. Each high-mode progression therefore has power saving even including the logarithmic Fourier loss. There are only $X^{o(1)}$ terms. For the inclusion–exclusion remainder, use the same **unsigned** estimate as in Section 3.2. This gives zero main term. Finally apply Markov to the replacement estimate with sufficient precision, and take the union over labels, prefixes and the polynomially many edge characters. This proves (3).

## 4. Finishing the transfer

For even $m$, $\mathfrak S(m)\gg1$ by the convergent product off the divisors of $m$, and $c_d\ge1/d$. The average of $W_d$ on each prefix is therefore $\gg L^{-B}$ and its supremum is $O(L^2)$. Normalize $W_d$ and $W_1$ by their respective prefix means to get the densities $a,c$ of Section 2. Since (3) has any desired precision, dividing by the mass preserves any required log saving after increasing the original precision. Both squared norms are bounded by a fixed power of $L$. Apply (2) to all the labels and prefixes simultaneously.

Inside each prefix start with weights proportional to $a(z)c(gz)$. This support consists exactly of (1) on the prefix. For all good maps the normalizing expectation is near one and the nonconstant moments through $2t$ are $O(L^{-F})$. Let $v$ list the Walsh characters through degree $t$ on the suffix, constant first. Its dimension is $O_t(L^t)$. The matrix $G=\mathbb E vv^\top$ in this starting law has diagonal one and off-diagonal entries $O(L^{-F})$. Choosing $F>t+2$ gives $\|G-I\|_{1\to1}=o(1)$. The positive multipliers $v^\top G^{-1}e_0=1+o(1)$ then set all moments exactly. Rational approximation within the integer moment equations preserves positivity. Give the prefixes equal probability. This yields order $t$ for the entire input word and hence for the output by the signed permutation.

For any fixed target degree $t$ we may instead ask for order $4t$. By the [negative-region estimate](transport.md) the resulting law sends probability at least $9^{-t}/16$ to $f(gx)\le-3^{-t}/4$ for **each** mean-zero, unit-second-moment polynomial $f$ through degree $t$, simultaneously. This is a pointwise guarantee on the law for each test, with potentially different negative words. In particular a separator cannot exist at the good centers.

**Quantifiers.** For each required $t,A,B,C,\epsilon$ all choices of accuracy and auxiliary degrees above are finite and independent of $X$. The good map may depend on $m$, and the good centers can depend on the window. This argument allows exceptional centers even with very large $A$. It gives neither a fixed-size move nor transfer from the entire starting layer with preassigned weights. The existence of the prime-pair population at good centers already follows from the easier low-frequency estimates. The added assertion is simultaneous matching of many prescribed three-factor populations by a common change of coordinates that fixes the high bits.

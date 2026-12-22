# Four parity patterns with prescribed factor counts

**Research draft · v1.8.** [中文导读](zh-v18.md) · [Linear-phase lemma](fourier.md) · [All factor counts](liouville.md) · [Finite examples](switch-tests.md)

## 1. Statements

Use $X=2^k\le n<2X$, $n$ even, $M=X/2$, $L=\log X$, and the $k-2$ bits of $x=(p-1)/2$ for odd $1\le p<M$. Use the two types

* $P$ for a prime,
* $S$ for a product of primes $\ell r$ with the smaller factor $\ell$ in $[(\ell r)^{1/4},(\ell r)^{\mathrm e/(3+\mathrm e)}]$, where $\mathrm e=\exp(1)$.

As functions, $P,S$ denote the respective indicators times the logarithm of the argument. Take $S(1)=0$. These types have opposite values of $(-1)^{\Omega}$. The choice of interval gives [equal continuous densities](fourier.md).

Fix $t\ge1$, $A,B>0$ and a tolerance $\eta>0$. Each assertion below holds for all sufficiently large $X$, except for $O(H L^{-A})$ shifts in its stated range, with constants depending on the fixed parameters. All conclusions hold simultaneously within that assertion.

**One equation.** For $X/L^B\le H\le X/16$, take even $1\le h\le H$. For the single equation $p+q=n+h$, **all four** ordered types $PP,PS,SP,SS$ separately have
$$
 (1+o(1))M\mathfrak S(n+h)/L^2
$$
words, with $\mathfrak S$ as in [the two-prime estimate](liouville.md). In this assertion $p$ itself can be of either type.

**Two equations with a shared prime.** Now require $p$ prime. Put
$$
 q_-=n-h-p,\qquad q_+=n+h-p.
$$
Take even $1\le h\le H$, requiring $3\mid h$ if $3\mid n$. For $X^{5/8+\epsilon}\le H\le X/16$ and fixed $0<\epsilon<3/8$, each of the three ordered types $PP,PS,SP$ of $(q_-,q_+)$ has
$$
 (1+o(1))M\,\mathfrak S_3(n,h)/L^3
$$
words. For $X/L^B\le H\le X/16$ the **fourth** type $SS$ also satisfies this. Here
$$
 \mathfrak S_3(n,h)=
 \prod_{\ell\ {\rm prime}}\frac{1-\nu_\ell/\ell}{(1-1/\ell)^3},
 \qquad \nu_\ell=|\{0,n-h,n+h\}\bmod\ell|.
$$
The condition at 3 matters. If $3\mid n$ and $3\nmid h$, one of the three numbers is divisible by 3. The two large ones cannot have this divisor, so only $p=3$ could work. For the admitted shifts the product is bounded below by a positive absolute constant, using $\nu_\ell\le3$ for $\ell\ge5$.

**Bits.** Within each indicated class there is a positive rational order-$t$ law with weight ratio below $1+\eta$. Choose a class first, then use its law. The selected bits have exactly the fair law independently of the class. With four classes one can take the two parities to be independent fair signs. The first-prime **value** may change with the class. Furthermore, even under uniform within-class sampling with equal priors, no degree-$t$ polynomial threshold predicts which of any two classes was chosen with probability above $1/2+\eta$. None of this asserts existence for a prescribed shift.

## 2. A single equation

For $PP$ use [Section 5 of the short-neighborhood argument](liouville.md). To change the second type replace $P$ by $S$ there. For a fixed bit character on the first variable the resulting difference is a convolution evaluated at $n+h$. Dualize the sum of absolute errors over $h$ with coefficients of modulus one. By Fourier inversion, Cauchy–Schwarz and Parseval it costs at most
$$
 \sup_\alpha\left|\sum_{X/4\le m\le3X}(S-P)(m)e(\alpha m)\right|
 \cdot O(\sqrt X L)\cdot O(\sqrt H)
 \ll_F X\sqrt{XH}\,L^{-F}
$$
for arbitrarily large fixed $F$, by [the linear-phase lemma](fourier.md) at modulus one. Here $e(u)=\exp(2\pi i u)$. Since $H\ge X/L^B$ this saves any logarithmic power against $XH$.

The same argument changes the first type with either type fixed on the second variable. Expand the first-variable bit character, extended by zero at even integers, in additive phases with coefficient absolute sum $O_t(L^t)$ by the square-wave calculation. Apply the same lemma to dyadic intervals down to $\sqrt X$, then count smaller terms trivially. The phase bound holds for the odd restriction by expansion of the parity indicator. This proves the same logged character estimates for all four classes by Markov and a finite-degree union bound.

## 3. Two equations with one prime weight retained

Write $\lambda_w(m)=\prod_{\ell\le w}(1-1/\ell)^{-1}\mathbf1_{(m,\prod_{\ell\le w}\ell)=1}$ for the small-prime model, with $w=L^C$. Here the letter $\lambda_w$ is unrelated to the Liouville sign. Fix a character $\chi(x)$ of bounded degree and restrict to odd $p$ via its zero extension. We show that the logged sums for each specified type on $q_\pm$ are
$$
 \mathbf1_{\chi=1} M\mathfrak S_3(n,h)+O_F(XL^{-F}) \tag{1}
$$
for arbitrary required $F$ on the stated good shifts.

First use the [replacement argument for symmetric displacements](symmetric.md), based on [Teräväinen, Theorem 1.1](https://arxiv.org/pdf/2610.03707v2#page=2). The four forms have linear parts $p,h,-p-h,-p+h$. One may replace a prime weight on any of $p,q_-,q_+$ by $\lambda_w$ at cost $O_J(HX L^{-J})$ summed in absolute value over shifts, with $C$ sufficiently large depending on $J$ and the fixed degree. The other two weights can be any of $P,S,\lambda_w$. We give the details for replacing $p$ itself, since its bit multiplier and small starting values require care.

Discard $p<X/L^D$ with $D>J+10$. Split both variables into full blocks of side $\lfloor H/L^{D+2}\rfloor$, discarding the last strips at negligible cost using the logarithmic suprema. In a full block the designated argument is contained in an interval with this length for $p$, or twice this length for a shifted argument. Its start $Y$ satisfies $X/(2L^D)\le Y\le3X$ for large $X$, and the length lies between $Y^{5/8+\epsilon/2}$ and $Y$. For a designated $p$ take exactly its block. Expand the bit multiplier including the odd restriction in linear phases. Such modulation preserves the interval $U^3$ norm. The cited theorem and the removal of the possible real-zero correction as in [the earlier note](symmetric.md) bound the normalized $U^3$ norm of the difference by an arbitrary negative log power. The proper prime powers can be removed separately by counting them before the block split. Dualize the $h$ sum and apply Cauchy–Schwarz along the kernels of each of the three other forms as in that note. The cost per block is its area times the norm bound and logarithmic losses. Summing and restoring the discarded part proves the replacement estimate. The pairwise nonparallel property is essential.

For $PP$ leave $P(p)$ as the anchor, replacing both other weights. Fix $h$ and discard $p\le w$. Among unit classes of $p$ modulo $\ell\le w$, exclude the nonzero residues in $\{n-h,n+h\}$, numbering $\nu_\ell-1$. Use the [prime progression estimate](sieve.md) with inclusion–exclusion as in [Section 3 of the symmetric argument](symmetric.md). Through $k_0+1$ primes with $k_0=\lceil\log L\rceil$, the moduli are at most $w^{k_0+1}=X^{o(1)}$, each with at most $2^{k_0+1}$ classes. The unsigned truncation error is controlled by the next sum, whose main term relative to the input is bounded up to logarithmic factors by
$$
 \frac{1}{(k_0+1)!}\left(\sum_{2<\ell\le w}\frac2{\ell-1}\right)^{k_0+1}.
$$
It saves every fixed log power. The retained density is
$$
 \prod_{\ell\le w}(1-1/\ell)^{-2}
 \left(1-\frac{\nu_\ell-1}{\ell-1}\right).
$$
This equals the truncated product for $\mathfrak S_3$. Completing the product costs $O(L/w)$ relatively, since only primes dividing $2h(n-h)(n+h)$ can give first-order terms. Increase $C$ as needed. The product is at most a fixed log power by Mertens' theorem. Markov's inequality gives (1).

## 4. One product in the short range

Compare $PS$ with $PP$, replacing the two common prime weights, including the one on $p$, by the small-prime model. For a fixed shift, write $m=q_+$, so $p=n+h-m$ and $q_-=m-2h$. The remaining difference is $D(m)=S(m)-P(m)$ times a bit character and two model weights. Each small prime forbids at most two residues in $m$, counting coincident residues once. Expand the model indicators through the same $k_0$ as above. For the truncation error use $|D|\ll L$ and count integers in the next progressions. The main bound has the same factorial saving with $\sum 2/\ell$ in place of $\sum 2/(\ell-1)$, including 2. Endpoint errors for the progressions cost $X^{o(1)}$ times log powers.

For the retained terms expand the bit function into linear phases of $m$. Each modulus occurs with at most $2^{k_0}$ classes, and the moduli are at most $\exp(K(\log L)^2)$ for a sufficiently large fixed $K$. The [linear-phase lemma](fourier.md) therefore saves every fixed log power in total. This proves (1) for $PS$ by comparison. Interchanging $q_+$ and $q_-$ proves it for $SP$.

## 5. Two products in the longer range

Compare $SS$ with $PS$. Replace just the prime weight on $p$ in both counts. Expand its model as before through $k_0$ primes. The truncation is harmless even counting integers $p$ with the other weights bounded by $O(L^2)$. We must bound, summed over the retained squarefree $d$ and after taking arbitrary signs $b(h)$ on the allowed shifts,
$$
 \sum_{p\equiv0\bmod d,\ 1\le p<M}
   \chi((p-1)/2)\sum_h b(h)D(n-h-p)S(n+h-p). \tag{2}
$$
Here $\chi$ is still extended by zero at even $p$. Put $u=n-h-p$, $v=n+h-p$. Now $u+v\equiv2n\bmod 2d$, $v-u=2h$, and $2n-2M<u+v<2n$. Restrict both variables to $[X/4,3X]$. Split $u$ by residues $a\bmod 2d$, forcing the class $2n-a$ of $v$. The inverse map gives integers $h,p$ on these classes. The range and bit multiplier on $p$ together have an additive expansion in $u+v$ of coefficient absolute sum $O_t(L^{t+1})$. Expand the bits as before, and the interval as a cyclic Fourier series of period larger than $16X$ with absolute sum $O(L)$. A half-integer argument of a phase is harmless since only even sums occur.

For one phase write $u=a+2di$, $v=2n-a+2dj$ with a translated choice of representatives if desired. Then $b(h)$ is an array on $j-i$ of squared norm $O(H/d+1)$, and the $S(v)$ array has squared norm $O((X/d+1)L^2)$. Fourier inversion on the difference and Parseval bound the class contribution by
$$
 O\!\left(L\sqrt{(H/d+1)(X/d+1)}\right)
 \sup_\alpha \left|\sum_{\substack{X/4\le u\le3X\\u\equiv a\bmod 2d}}
 D(u)e(\alpha u)\right|.
$$
Crucially, after summing the $2d$ classes the prefactor becomes only $O(L\sqrt{HX})$, since $d=X^{o(1)}$. The sum over $d$ is now bounded by the [linear-phase lemma](fourier.md) at moduli $2d$. Including all logarithmic costs, the error is $O_J(X\sqrt{HX}\,L^{-J})$ for arbitrary $J$. This is where $H\ge X/L^B$ is used. It proves (1) for $SS$ in this range.

## 6. Finishing

Take the character estimates through twice a fixed square degree, with precision large compared with that degree and $A$. Expand $g^2$ at $Ug^2=1$ and use its coefficient absolute sum $O_r(L^r)$ for $\deg g\le r$. Both remaining factors in the two-equation problem have log weight $L+O(1)$, and the first log weight is $(1+o(1))L$ away from $p<X/L^{r+7}$. That initial part has negligible mass by the bound on $\sup g^2$. The same argument removes both logarithms in the one-equation problem. Thus the claimed counts hold and all normalized square averages tend to one. Apply [the finite-cutoff transfer in Section 4](liouville.md) to finish.

These results do not couple the values of $p$ in different classes. They give identical low-order observations under laws supported on disjoint sets. In particular averaging over $h$ cannot be specialized to $h=0$, where the two complementary arguments coincide.

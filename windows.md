# Every sufficiently long window contains many good prime-pair rows

**Research draft · v1.4 · 22 December 2026.** Human-directed work with OpenAI Codex. Unrefereed. [中文导读](zh-v14.md) · [Common first primes at several displacements](symmetric.md)

Here both summands must be prime. Unlike the simultaneous-displacement theorem, the first-prime law is allowed to change with the target. The shorter interval below comes from a stronger external input. We separate the two versions.

## 1. Window statement

Let $X=2^k$, $L=\log X$, $b=k-2$. For $X\le n<2X$ even, retain **all** words $0\le x<2^b$ with $p=2x+1$ and $q=n-p$ prime.

Fix $t\ge1$, $A,\epsilon>0$ and $0<\delta<1$. In **every** interval of $H$ consecutive integers contained in $[X,2X)$ with $H\ge X^{\theta+\epsilon}$, at most $O_{t,A,\epsilon,\delta}(H L^{-A})$ even targets are exceptional. On every other even target there are $\gg X/L^2$ words. One can first remove any fraction at most $\delta^2/(16\cdot9^t)$, then give each remaining word a positive rational weight within relative error $\delta$ of equal weight, making every set of at most $t$ bits jointly uniform.

* The exponent $\theta=8/33$ uses Matomäki, Radziwiłł and Tao (MRT), [*Correlations of the von Mangoldt and higher divisor functions I*, Proposition 3.4](https://arxiv.org/pdf/1707.01315#page=35).
* The exponent $\theta=2/15$ follows **using the additional local estimate** in the [all-center MAP project](https://github.com/jconorgrogan/prime-minor-arcs-2-15/blob/main/STATEMENT.md). We checked the [stated Lean target](https://github.com/jconorgrogan/prime-minor-arcs-2-15/blob/main/Challenge.lean) against the needed hypothesis. We did not independently replay that development. The argument at $8/33$ is independent of this input.

Thus a bad target cannot be surrounded by a full window of failures at these scales. In particular a normalized mean-zero degree-$t$ witness cannot stay nonnegative on every prime pair throughout a window. The theorem permits individual failures. It provides no numerical starting point.

## 2. Local Fourier residual

Use $e(u)=\exp(2\pi i u)$, $\widehat a(\alpha)=\sum_n a(n)e(\alpha n)$ and normalized integration on the circle. Let $w$ be $\log p$ on odd primes and zero elsewhere. For $Q=L^B$ put

$$
 \nu(u)=\sum_{d\le Q}\frac{\mu(d)}{\varphi(d)}
               \sum_{a\bmod d,\ (a,d)=1}e(au/d).
$$

Here $\mu$ is the Möbius function. For any fixed $D$ we can take $B$ sufficiently large so that, with $J=(X/2,2X]$,

$$
 \sup_{|I|=1/H}\int_I|\widehat{(w-\nu)1_J}(\alpha)|^2\,d\alpha
 \ll X L^{-D}.
 \tag{1}
$$

We explain the deduction to record the endpoints and quantifiers. For each $Y=X/2,X$, use the exponential sum of $\Lambda$ on $(Y,2Y]$. The local input bounds its squared integral on the intersection of any arc of length $1/H$ with the complement of the arcs of radius $L^C/X$ about reduced fractions of denominator $\le L^B$, by $\ll X L^{-D}$. We may enlarge $B$, then $C$, and use $\epsilon/2$ to absorb fixed scale changes. This is exactly the all-center hypothesis for $2/15$.

For MRT one can see this directly from (62) and (63). If the intersection is nonempty, take a point there and write it as $a/d+\beta$ by Dirichlet approximation with $d\le Q_0=(\log Y)^{B_0}$ and $|\beta|\le1/(dQ_0)$. Take $B_0$ large for the requested saving and $B$ large enough to cover these denominators. Choose a sufficiently small $\epsilon_0<\epsilon/2$. If $|\beta|\le Y^{-1/6-\epsilon_0}$, the part of the arc outside the major arcs is contained in the annulus in (62) about this fraction, since $1/H=o(Y^{-1/6-\epsilon_0})$ and $C$ can be taken sufficiently large. Otherwise (63) bounds the whole arc with $\sigma=8/33$. We use only the stated integral estimates.

Replacing $\Lambda$ by $w$ loses $O(\sqrt X L^2)$ in global squared norm by Parseval on prime powers. Outside the enlarged major arcs, the corresponding model sum has squared integral $\ll Q^2 X/L^C$ by the geometric-sum tail bound for each frequency and the triangle inequality. The coefficient absolute sum is at most $Q$. On a major arc of center $a/d$ and offset $\beta$, Siegel–Walfisz and partial summation give the main term

$$
 \frac{\mu(d)}{\varphi(d)}\int_Y^{2Y} e(\beta u)\,du
$$

with error $O_P(X L^{-P})$ for arbitrarily large fixed $P$ chosen after $B,C$. The model has the same main term up to $O(1+X|\beta|+Q^3)$ by geometric summation at the other frequencies, which are separated by at least $Q^{-2}$. The total major-arc measure is $O(Q^2 L^C/X)$. Taking $C>D+2B+5$ and then $P$ large proves (1) by adding the two dyadic blocks.

We also use $\|\widehat{(w-\nu)1_{(0,X/2]}}\|_\infty\ll X L^{-D}$ for sufficiently large $B$. This is the classical log-saving minor-arc estimate with the same major-arc calculation, as in [our original note](goldbach-pairs-v1.pdf) and [Tao's circle-method notes, Propositions 18 and 24](https://terrytao.wordpress.com/2015/03/30/254a-notes-8-the-hardy-littlewood-circle-method-and-vinogradovs-theorem/). The required first-side precision below must exceed the log cost of the second model. For that reason we allow a **different**, larger first-side cutoff $Q_1=L^{B_1}$ chosen last, and write $\nu_1$ for its model.

## 3. A convolution estimate on each window

If $r=(w-\nu)1_J$ and $a$ is any finitely supported sequence, then for an arbitrary interval $W$ of $H$ consecutive integers,

$$
 \sum_{n\in W}|(a*r)(n)|^2\ll H X L^{-D}\|a\|_2^2 .
 \tag{2}
$$

Indeed, test against $b$ supported on $W$ and use Fourier inversion and Cauchy–Schwarz. The pairing has magnitude at most $\|a\|_2(\int |\widehat r|^2|\widehat b|^2)^{1/2}$. Modulate $\widehat b$ to move its indices to $[0,H)$, calling the result $G$. Partition the circle into $H$ arcs of length $1/H$. On each arc the supremum of $|G|^2$ is at most its average plus $2\int_{\rm arc}|G G'|$. Summing and using $\|G'\|_2\le 2\pi H\|G\|_2$ bounds the sum of these suprema by $O(H)\|b\|_2^2$. Use (1) and duality to get (2). The location of $W$ is immaterial.

## 4. Walsh moments and the main term

For a subset $S$ of positions let $F_S(p)$ equal the sign product $\chi_S((p-1)/2)$ on odd $p$ and zero on even $p$. Use $F_\varnothing=1$ on all integers. On the first range $P=(0,X/2]$ these functions have periodic Fourier coefficient absolute sum $O_r(L^r)$ for $|S|\le r$, by multiplying square waves. Each square wave has coefficients bounded by a constant times the reciprocal of the nonzero frequency distance from 0 on its period.

The weighted moment at $n$ is $(F_S w1_P)*(w1_J)(n)$. By (2), replacing the second factor by $\nu1_J$ has squared cost $O(H X^2 L^{2-D})$ on $W$. With this replacement made, replace the first prime weight by $\nu_1$. The pointwise error is $O_r(X L^{r-D_1} Q L)$, since the first residual has Fourier supremum $\ll X L^{-D_1}$ before multiplication by $F_S$, while $\|\widehat{\nu1_J}\|_1\ll Q L$ by geometric summation. Choose $D_1$ and then $B_1\ge B$ sufficiently large. This ordering avoids a circular choice of precision.

For $n\in[X,2X)$ the entire first range is allowed apart from the single endpoint $p=X/2$ when $n=X$. Restoring this even endpoint in the model costs at most $O(Q Q_1)$ and does not change any prime count. On expanding both models, nonempty $S$ gives inner sums over all $2^b$ words of the form $\sum_x\chi_S(x)e(\theta' x)$. The reduced denominator $d$ of $\theta'=2(a/q-a'/q')$ is odd, at most $Q Q_1$, since only squarefree denominators occur. If $d=1$ the sum vanishes. Otherwise each consecutive run of unselected bits contributes a geometric sum of modulus at most $d$, and each selected bit contributes at most 2. The bound $2^r d^{r+1}$ times $Q Q_1$ is negligible against $X$ with any fixed log saving.

For $S=\varnothing$ the coincident frequencies give

$$
 \frac X2\sum_{q\le Q}\frac{\mu(q)^2 c_q(n)}{\varphi(q)^2},
 \qquad c_q(n)=\sum_{a\bmod q,\ (a,q)=1} e(an/q).
$$

Other frequencies cost only $O((Q Q_1)^2)$. The full singular series for even $n$ is bounded below by $2\prod_{\ell>2,\ \ell\ {\rm prime}}(1-(\ell-1)^{-2})>0$. For squarefree $q$, $|c_q(n)|\le(q,n)$. If $q\le H$, averaging $(q,n)$ on $W$ gives at most $2\tau(q)$ by summing over divisors. Thus the mean absolute tail from $Q<q\le H$ is $O(Q^{-1/2})$, by convergence of $\sum\sqrt q\,\tau(q)/\varphi(q)^2$. For $q>H$ use the individual bound

$$
 \sum_{q>H}\frac{(q,n)}{\varphi(q)^2}
 \ll H^{-1/2}\sum_{d\mid n}d^{-1/4}
 \le H^{-1/2}\tau(n).
$$

Indeed $1/\varphi(q)^2\ll q^{-7/4}$ and $(q,n)\le\sum_{d\mid q,\ d\mid n}d$. The last expression saves a fixed power since $H$ is at least a fixed positive power of $X$ and $\tau(n)=X^{o(1)}$.

For any requested moment accuracy $XL^{-P_0}$ choose $D$ large enough in (2), then $B$ large enough also for the series tail, then the first-side parameters. Markov's inequality and a union bound over $O_r(L^r)$ characters give, outside $O(H L^{-A})$ rows, positive total weight $\gg X$ on even rows and nonconstant weighted moments $\ll XL^{-P_0}$ through degree $r$.

## 5. From moments to signs

Take $r=4t$ and $P_0>2t+4$. For each degree-$t$ polynomial $f$ normalized by $Uf^2=1$, the absolute coefficient sum is $O_t(L^{t/2})$. For powers 1, 2 and 4 the normalized weighted averages differ from cube averages by $o(1)$ uniformly. Passing to equal weights is harmless. The total word count is $\gg X/L^2$, and first primes below $X/L^{2t+5}$ contribute $o(1)$ even with the factor $\sup |f|^4\ll_t L^{2t}$. On the other words the logarithmic weights are uniformly $(1+o(1))L^2$.

Now use the bounded-deletion argument on page 2 of [the original note](goldbach-pairs-v1.pdf). Briefly, the fourth moment is at most $9^t+o(1)$, so the first absolute moment is at least $3^{-t}-o(1)$. Removing fraction $d$ costs at most $\sqrt d+o(1)$ in first absolute moment before renormalization. The error from the target first moment is at most $d+\sqrt d+o(1)$ on that same scale, smaller than $\delta(3^{-t}-\sqrt d-o(1))$ for $d\le\delta^2/(16\cdot9^t)$. Convex separation and rational approximation give the stated weights.

In particular every mean-zero, mean-square-one $f$ of degree at most $t$ is negative on many actual words of each good row. Its average negative part is at least $3^{-t}/2-o(1)$ and its second moment is $1+o(1)$. Thus more than $1/(16\cdot9^t)$ of the words satisfy $f<-3^{-t}/6$ eventually. This applies simultaneously to all such $f$, including any witness from an exceptional row of the same scale.

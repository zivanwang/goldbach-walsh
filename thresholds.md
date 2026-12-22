# From square tests to polynomial threshold tests, including ties

**Research draft · v1.8.** This note continues the [continuous transfer argument](transfer.md). The issue is a moving threshold polynomial that may vanish on a substantial fraction of the cube. For background see [Diakonikolas, Kane and Nelson on degree two](https://arxiv.org/abs/0911.3389). This is a qualitative argument. No priority claim is intended.

## 1. Statement

Let $U$ denote uniform probability on a varying sign cube, and $\mu$ a finite positive measure on it. Use multilinear representatives. Assume fixed $0<c\le C<\infty$ work for every fixed $r$ in
$$
 (c-o_r(1))Ug^2\le\mu g^2\le(C+o_r(1))Ug^2
 \qquad(\deg g\le r)
 \tag{1}
$$
uniformly in $g$ along a sequence. Then for every fixed $t$, uniformly over all real polynomials $f$ of degree at most $t$, the events $E=\{f>0\}$ and $E=\{f\ge0\}$ satisfy
$$
 cU(E)-o_t(1)\le\mu(E)\le CU(E)+o_t(1). \tag{2}
$$
The coefficients may vary arbitrarily. The polynomial may read **every coordinate**.

We use the [earlier proposition](transfer.md) for fixed nonnegative Lipschitz functions of bounded-degree polynomials with bounded $L^2(U)$ norm. A fixed norm bound larger than one is absorbed into the Lipschitz function.

## 2. A small interval for low influences

For a multilinear $f$ on independent signs, independent standard Gaussians, or a mix, one has
$$
 \mathbb E f^4\le 9^t(\mathbb E f^2)^2,\qquad \mathbb E f^2=\sum_S\widehat f(S)^2 .
$$
Indeed, writing $f=A+x_i B$ and averaging in the last variable gives at most $A^4+6A^2 B^2+3B^4$. Thus $\|f\|_4^2\le\|A\|_4^2+3\|B\|_4^2$ by Cauchy–Schwarz. Induct using $\deg B\le t-1$.

We first show, uniformly in the dimension and the polynomial with $\|f\|_2=1$, that $\Pr(|f(G)|\le\eta)\to0$ as $\eta\downarrow0$ for a standard Gaussian vector $G$. By the fourth moment bound,
$$
 \Pr(|f(G)|\ge1/2)\ge \rho_t:=9/(16\cdot9^t).
$$
This follows by bounding the second moment off this event by $1/4$ and applying Cauchy–Schwarz on it. Take $k\ge2$ independent copies $G_i$ and an independent uniform $\Theta$ on the unit sphere in $\mathbb R^k$. With probability at least $1-(1-\rho_t)^k$ the restriction
$$
 P(\theta)=f\left(\sum_{i=1}^k \theta_i G_i\right)
$$
has sphere supremum norm at least $1/2$, by evaluating at the axes. At fixed $k,t$ the unit sphere of polynomial **restrictions** in the supremum norm is compact. Every nonzero restriction has a zero set of surface measure zero, by stereographic projection and clearing denominators. A convergent subsequence therefore precludes any positive lower bound on the measure of sublevel sets at widths tending to zero for these normalized restrictions. Choose $k$ large first and then $\eta$ small. Unconditionally $\sum_i\Theta_i G_i$ is standard Gaussian, which proves the assertion.

Let $I_i(f)=\sum_{S\ni i}\widehat f(S)^2$, so $\sum_i I_i(f)\le t$ at unit norm. Given $\epsilon>0$, there exist $\delta,\tau>0$ depending only on $\epsilon,t$ such that
$$
 \|f\|_2=1,\quad \max_i I_i(f)\le\tau
 \quad\Longrightarrow\quad U(|f|\le\delta)\le\epsilon . \tag{3}
$$
Take a smooth majorant of the interval indicator supported on $[-2\delta,2\delta]$ and bounded by one. Choose $\delta$ by the Gaussian estimate with tolerance $\epsilon/2$. Replace signs by Gaussians one at a time. In $A+x_i B$ the terms through order two of Taylor expansion about $A$ have matching averages. The remaining cost is $O_{\delta,t}(I_i(f)^{3/2})$ by the mixed fourth moment estimate for $B$. The total is $O_{\delta,t}(t\sqrt\tau)$. This proves (3).

## 3. A bounded tree and the jump at zero

Start at a nonzero polynomial, normalized to have norm one. In **one round** query any free variable of influence greater than $\tau/4$ if there is one, stopping after at most $m$ queries. Keep the scale unchanged throughout the round. At a split on coordinate $i$ the conditional average total influence on the remaining variables drops by exactly $I_i$. This follows by expanding the two restrictions of $A+x_i B$. The expected number of splits is at most $4t/\tau$. Therefore at most $4t/(m\tau)$ fair mass hits the depth cap still requiring a split.

The squared norms on the leaves average to one and their second moment is at most $9^t$ by conditional Jensen. Hence a fraction at least $\rho_t$ by fair mass has squared norm at least $1/4$. Taking $m$ large, a fraction at least $\rho_t/2$ both terminates and has this norm bound. Renormalizing these restrictions to unit norm gives (3). Identically zero leaves are also resolved. Restart on the other leaves at unit norm. A bounded number of rounds leaves at most $\epsilon$ fair mass unresolved. All bounds on depth and leaf count depend only on $t,\epsilon$.

For a resolved nonzero leaf $J$ let $h$ be its unit restriction, viewed as a function of the free bits on the entire cube. Put $\Phi(v)=\min(1,\max(0,v/\delta))$. For either tie rule, pointwise,
$$
 \Phi(\mathbf1_J h)\ \le\ \mathbf1_{J\cap E}\
 \le\ \Phi(\mathbf1_J(h+\delta)).
$$
The two sides differ in fair expectation by at most $\epsilon U(J)$, by (3). Both arguments have bounded degree and bounded second moment, so the continuous transfer applies. On identically zero leaves the answer is constant, and leaf masses themselves satisfy (1) by taking $g=\mathbf1_J$. The same estimate bounds the total unresolved mass under $\mu$ by $C\epsilon+o(1)$. Summing over the bounded tree and then letting $\epsilon$ tend to zero proves (2).

## 4. Consequences for factor-count parity

* For each fixed $t,\epsilon$ there is a finite $K(t,\epsilon)$ such that **any** law with exactly fair patterns through order $K$ changes every degree-$t$ threshold probability from its fair value by at most $\epsilon$. Otherwise a sequence with order tending to infinity would satisfy (1) with $c=C=1$ by expanding squares and violate (2). No quantitative estimate for $K$ follows here.
* For the populations in [the fixed-center note](fixed.md), first choose between $1$ and a good $\ell$ with equal priors, then sample a word **uniformly within the chosen population**. For each fixed degree and any desired precision take the finite square cutoff for (2) as in Section 6 there. For an event $E$ predicting $\ell$, the error probability is at least
$$
 \tfrac12\frac{c}{C}\big(U(E)+U(E^c)\big)-o(1)
 =0.0042-o(1),
$$
with $c=0.014$, $C=5/3$. More precisely any fixed smaller bound, for example $0.004$, holds outside $O_{A,t}(R L^{-A})$ labels for all sufficiently large centers. This rules out perfect classification. It gives a weak numerical error floor.
* If one can **choose the within-class weights**, use order $K(t,\epsilon)$ in both populations. Every degree-$t$ threshold then has accuracy at most $1/2+\epsilon$ with equal priors, even if chosen after seeing both laws. The required order may far exceed $t$. In [a finite example](switch-tests.md) exact order two coexists with a quadratic threshold attaining over 79 percent accuracy.
* For the three classes in [the symmetric construction](flips.md) we get the $1/2+\epsilon$ bound for any two of them with equal priors **even with uniform within-class sampling**. There the comparison constants tend to one.

These conclusions concern one polynomial threshold. Arbitrary Boolean postprocessing of a growing list of signs, access to residues as an extra input, and degrees growing with the word length are outside this assertion.

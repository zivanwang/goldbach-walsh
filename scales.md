# Matched and independent displacements have different scales

**Research draft · v1.5 · 22 December 2026.** Human-directed work with OpenAI Codex. Unrefereed. [中文导读](zh-v15.md) · [Exact reconstruction and finite cases](diagonal.md)

How far out must we look to recover most of a prime-pair row from other targets? Requiring equal displacements on the two sides has a cost. We give matching orders of magnitude for two specific recovery rules and a stability threshold for deletions. The results are about typical centers in a specified interval. They do not prove every center has a pair.

## 1. Results

Use $X=2^k$, $L=\log X$, $M=X/2$, $n$ even in $[X,2X)$. As in [the missing-diagonal note](diagonal.md), take $p_i=2i+1$ for $1\le i<X/4$ and $q_j=n-p_j$. A record $T_{ij}=1$ means both numbers $p_i,q_j$ are prime. At even radius $H$ we observe entries with $0<2|i-j|\le H$. The hidden center is $A_n=\{i:T_{ii}=1\}$. Define three nested sets.

* $F_H$ uses a 1 in row $i$ and a 1 in column $i$, in either direction.
* $O_H$ requires $T_{ij}=T_{li}=1$ with $j,l$ both larger than $i$ or both smaller than $i$. This places the two observed sums on opposite sides of $n$ with possibly different distances.
* $E_H$ further requires $j=l$. The observed sums are then at equal distances from $n$.

In all cases both entries must be observed. We have $E_H\subseteq O_H\subseteq F_H\subseteq A_n$. The set $E_H$ is exactly the set of central first primes with another central first prime within numerical distance $H$.

Fix a proportion $0<\alpha<1$. Write $h_F,h_O,h_E$ for the least even radii recovering at least $\alpha |A_n|$ under each rule, assigning infinity if necessary. Fix $0<\eta<1$, $\epsilon>0$, and an interval $W\subseteq[X,2X)$ of length $Y\ge X^{8/33+\epsilon}$.

**Theorem 1.** For all sufficiently large $X$, all but at most an $\eta$ fraction of the even centers of **each** such $W$ satisfy

$$
 c L\le h_F\le h_O\le C L,\qquad
 c L^2\le h_E\le C L^2
$$

for positive constants depending only on $\alpha,\eta,\epsilon$. In particular the ratio $h_E/h_O$ has order $L$ in this sense. These are bounds at fixed confidence. They do not give a limiting constant or a fixed pair of constants valid at every center.

**Theorem 2.** Fix also an order $t\ge1$ and $0<\delta<1$. For any prescribed even radius $C_0 L\le H\le X/8$, on all but at most an $\eta$ fraction of even centers in $W$, the following hold.

* Even after arbitrary erasure of up to $c_0 H X/L^3$ observed ones, $O_H$ still retains at least an $\alpha$ fraction of $A_n$. It supports exact $t$-wise uniformity of the first-prime word $(p-1)/2$. All retained words can have positive rational weights within relative error $\delta$ of equal weights on that retained set. The same holds for $F_H$.
* At cost at most $C_1 H X/L^3$ erased ones, there is a **consistent** modification of the two lists for which the new center passes order $t-1$ but fails order $t$. Order zero means nonempty.

The constants can depend on the fixed parameters, and the exceptional set in Theorem 2 may depend on $H$. An erasure means one observed positive cell is lost. In the first assertion we need only trust the remaining ones. In the second assertion the alteration deletes selected second summands, so the surviving observations really do come from two Boolean lists. This is an alternative-list model, with no claim of altering which integers are prime. The sharp cost concerns the guarantee of exact independence, not the number of individual words needed for a sparse law.

**Inputs and scope.** We use the [short-window argument of v1.4](windows.md) at the MRT exponent $8/33$, based on [Matomäki, Radziwiłł and Tao, Proposition 3.4](https://arxiv.org/pdf/1707.01315#page=35). No $2/15$ or quantitative Gowers estimate is needed. For the entire interval $[X,2X)$ the [original almost-all theorem](goldbach-pairs-v1.pdf) suffices. Precisely, for any fixed required orders the input supplies, except on $o(Y)$ centers, the bounds and properties

$$
 |A_n|\ge c_* X/L^2,\qquad
 \text{exact order }t\text{ after arbitrary deletion of fraction }
 d_*=\delta^2/(16\cdot 9^t),
$$

with the stated near-equal weights, and an undeleted order-$(2t-1)$ law. We may use $t=1$ when only size is needed. The counting estimates below work on any window of length at least a fixed positive power of $X$ for which the indicated input is available.

## 2. An interval sieve bound used in the proof

For even $h\ge2$ put

$$
 S(h)=\prod_{\ell\mid h,\ \ell>2,\ \ell\ {\rm prime}} \frac{\ell-1}{\ell-2}.
$$

In any interval of length $T\ge3$ the number of primes is $O(T/\log T)$, and the number of integers $a$ with both $a,a+h$ prime is $O(T S(h)/\log^2 T)$, uniformly in the interval and the shift. Also for $j=1,2$,

$$
 \sum_{2\le h\le H,\ h\ {\rm even}} S(h)^j\ll H.
$$

The last estimate follows by expanding the product over squarefree odd divisors. Each local increment is $O(1/\ell)$ and averaging divisibility contributes another $1/\ell$.

Here are details of the upper sieve, following the standard [Selberg sieve method](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/). Sieve the one or two forms by primes up to $D=\lfloor T^{1/12}\rfloor$. Prime values at most $D$ cost $O(D)$ input integers. Let $\nu(\ell)$ count the forbidden residues, one for a single form, and two for a pair except at primes dividing $h$, where there is one. Put $g(\ell)=\nu(\ell)/\ell$ and $u(\ell)=g(\ell)/(1-g(\ell))$. Extend these functions and $\nu$ multiplicatively on squarefree integers, and write $G=\sum_{r\le D}^{*}u(r)$ with the star denoting squarefree terms.

For squarefree $d\le D$ choose weights by the triangular equations

$$
 \sum_{d\le D,\ r\mid d}^{*}\lambda_d g(d)=\mu(r)u(r)/G.
$$

Möbius inversion gives $\lambda_1=1$ and $|\lambda_d|\le u(d)/g(d)\le d$. Squaring the sum of weights for divisors of the product of the forms majorizes the sifted indicator. The count of residues at modulus $v$ has interval error $O(\nu(v))$ by the Chinese remainder theorem. The main quadratic form is

$$
 \sum_{d,e\le D}^{*}\lambda_d\lambda_e g([d,e])
 =\sum_{r\le D}^{*}\frac1{u(r)}
   \left(\sum_{r\mid d,\ d\le D}^{*}\lambda_d g(d)\right)^2
 =1/G .
$$

Here $1/g((d,e))=\sum_{r\mid(d,e)}1/u(r)$. The total error is $O(D^6)$ by $|\lambda_d|\le d$ and $\nu([d,e])\le de$.

To lower-bound $G$, expand $\prod_{\ell\le D^{1/10}}(1+u(\ell))$. In its normalized divisor weights the expected log of a divisor is $\sum_{\ell\le D^{1/10}}g(\ell)\log\ell\le (1/5)\log D+O(1)$ by Mertens' estimate. Thus at least half the mass lies below $D$ for large $D$. The product is $\gg\log D$ for one form and $\gg(\log D)^2/S(h)$ for two, by Mertens' product formula and the factors at divisors of $h$. This proves the bounds, absorbing bounded values of $T$ into the constants.

## 3. Why the scales cannot be smaller for most centers

All sums over $n$ below run over even centers in $W$. For a fixed positive even gap $h\le H$, two central first primes at that gap require $p,p+h$ prime and $n-p,n-p-h$ prime. There are $\ll X S(h)/L^2$ possibilities for $p$. For each, the interval sieve gives $\ll_\epsilon Y S(h)/L^2$ choices of $n$, as $\log Y\gg_\epsilon L$. Each pair supplies at most two endpoints. Therefore

$$
 \sum_n |E_H|\ll_\epsilon X Y H/L^4 .
$$

For $F_H$ it is necessary that $p$ have another first prime within $H$. Retain the first pair condition but require only one prime $n-p$. The count becomes

$$
 \sum_n |F_H|\ll_\epsilon X Y H/L^3 .
$$

Use the bounds of Section 2 on the first and second powers of $S(h)$. On rows of size at least $c_* X/L^2$ apply Markov's inequality with $H$ rounded down to the nearest even integer at a small constant times $L^2$ and $L$, respectively. Taking the constants sufficiently small gives the desired lower bounds outside any prescribed small fraction of centers. These estimates concern recovery of an $\alpha$ fraction. They do not rule out an order-$t$ law on fewer points.

## 4. Recovering most words

For $E_H$ the unrecovered first primes are mutually more than $H$ apart, so there are at most $1+M/H$ of them. This deterministic fact gives the upper bound at $C L^2$ on every row of the required size.

For $O_H$ we prove a stronger counting assertion. Fix a small $\kappa>0$. Mark a prime $p$ in $[1,2X]$ if in either one-sided interval of length $H$ next to it, excluding itself, there are fewer than $\kappa H/L$ other primes. The total number marked is

$$
 O\big(X/H+\kappa X/L\big).
$$

For right intervals, take the least remaining marked prime with a deficient right interval and discard it and all marked primes through its right endpoint. Each step removes at most $1+\kappa H/L$ primes and the starting points are more than $H$ apart. Use the reverse ordering for left intervals. This proof requires no asymptotic formula for primes in individual short intervals.

Each marked prime, as either first or second summand, can be used by at most $O_\epsilon(Y/L)$ centers of $W$, by the single-prime interval bound. The aggregate number of central words with a marked summand is therefore

$$
 O_\epsilon\left((L/H+\kappa)X Y/L^2\right).
$$

Fix any $\rho>0$. For $H\ge C_0 L$, take $\kappa$ sufficiently small and $C_0$ sufficiently large. Markov and the input size bound show that, except on an arbitrarily small fraction of centers, at most $\rho |A_n|$ words have a marked summand.

For every unmarked word, the first range admits room for a full step of size $H$ on at least one side, since $H\le X/8$. Choose that direction for $p_i$ and the reverse direction for $q_i$. There are at least $\kappa H/L$ prime partners on each of these two sides. They provide at least that many observations in row $i$ and at least that many in column $i$ with the required opposite displacements. In particular $i\in O_H$. Take $\rho<1-\alpha$ for Theorem 1. A finite union of the exceptional sets above can be kept below the required $\eta$ fraction by choosing their budgets first.

## 5. The erasure threshold

Now choose $2\rho<\min(1-\alpha,d_*)$. To lose an unmarked word from $O_H$ requires erasing all its witnesses in one of the two selected directions. Each erased cell can be charged at most twice, once for its row and once for its column. Thus $e$ erasures lose at most

$$
 \rho |A_n|+\frac{2eL}{\kappa H}
$$

words in total. If $e\le c_0 HX/L^3$ with $c_0$ small enough, this is at most $2\rho|A_n|$. Both $O_H$ and $F_H$ of the surviving data are actual central subsets. The deletion guarantee in the input proves Theorem 2's first assertion without needing the identities of the erased cells.

For the converse, bound the cost of erasing every column indexed by $A_n$. These columns contain all true central second primes. An erased off-diagonal one comes from a pair of first primes at some gap $h\le H$ and a central second prime. The very same count as in Section 3 for $F_H$, now counting the incidences with multiplicity, bounds the sum of these costs over $W$ by $O_\epsilon(XYH/L^3)$. By Markov, outside an arbitrarily small fraction of centers the cost is at most $C_1 HX/L^3$.

A more selective deletion already forces a failure. Take a fixed set $T$ of $t$ bit positions and an exact order-$(2t-1)$ law on $A_n$ from the input. Delete the columns of the central words where $\chi_T=-1$. The second-prime and first-prime numerical ranges are disjoint, so changing these second labels does not change any first label. The new center consists of the old words with $\chi_T=+1$. It fails order $t$. The old law conditioned on this event, of probability $1/2$, passes order $t-1$. Indeed for every nonempty $S$ with $|S|\le t-1$ its new moment is the sum of the old moments on $S$ and $S\triangle T$, both nonempty of degree at most $2t-1$. This also covers $t=1$ with an empty list of lower-order tests.

Thus the cost of destroying the guarantee, even under deletions coming from an actual change of the second list, has order $HX/L^3$ for the indicated typical centers. Different centers may call for different changes. The theorem does not build a single alternative list failing at all those centers.

## 6. Numerical illustration

[check_scales.py](check_scales.py) computes the radii for 90% coverage on 101 equally spaced even targets at each scale, rounding midpoints down to even integers. The entries are medians of the individual radii, in numerical units.

| $k$ with $X=2^k$ | Either direction | Opposite, independent | Opposite, equal |
|---:|---:|---:|---:|
| 12 | 10 | 12 | 36 |
| 14 | 12 | 14 | 60 |
| 16 | 14 | 16 | 72 |
| 18 | 16 | 18 | 90 |
| 20 | 18 | 22 | 120 |
| 22 | 20 | 24 | 150 |

~~~sh
python -B check_scales.py
~~~

This illustration uses the true prime lists to measure coverage via nearest neighbors. It is distinct from the [blind reconstruction test](diagonal.md). The deterministic targets illustrate the definitions and do not prove the limiting scales or estimate the best constants.

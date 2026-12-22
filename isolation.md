# Can a failure of exact independence be isolated?

Version 1.1 · 22 December 2026 · Human-directed research with OpenAI Codex. This is an unrefereed proof for scrutiny.

We give two finite examples on the actual primes, then prove a general limitation on arguments based only on prime density. The examples use the same word convention throughout. The infinite construction deliberately changes the prime set. It cannot settle propagation for the complete primes above an arbitrary cutoff.

## 1. Words and the finite examples

For a subset $\mathcal Q$ of the primes, even $m\in[X,2X)$ and $X=2^k$, define

$$
 A_m(\mathcal Q)=\{x:0\le x< X/4,\quad 2x+1,\ m-(2x+1)\in\mathcal Q\}.
$$

Write $x$ with exactly $b=k-2$ bits. A row passes order $t$ if some probability distribution supported on its words is uniform on each set of at most $t$ different bits. Existence of any distribution is enough. The positive certificates below actually weight *every* admissible word. Order zero means nonemptiness.

| Center $m$ | Words | Last passing order | First failing order | Other even integers verified at that failing order |
|---:|---:|---:|---:|---|
| 24,476 | 140 | 1 | 2 | All 16 in [24,460, 24,492] excluding the center |
| 268,904 | 1,306 | 2 | 3 | All 24 in [268,884, 268,932] excluding the center |

Both rows use the **full primes**. The first is below the GN04 starting point $2^{20}$. The second passes order two. Neither refutes GN04. The results exclude a universal assertion that a failure always has another failure in the indicated neighborhoods. They give no upper bound on gaps in the limit.

**Negative certificates.** For each center [separators.json](separators.json) lists coefficients of nonconstant Walsh characters in increasing degree and then lexicographic order on position tuples, with the low bit numbered zero and sign $(-1)^{\mathrm{bit}}$. Put $F=\sum c_S\chi_S$. Testing the supports by trial division gives $1\le F\le255$ and $1\le F\le2245$, respectively. The expectation would have to vanish at the asserted order, a contradiction. Failure does not depend on the success or convergence of any numerical optimizer.

**Positive certificates.** [check_isolation.py](check_isolation.py) proposes candidates by alternating reflections between the affine equations and lower bounds on weights. A separate integer test certifies each using the argument of page 8 in [the earlier note](goldbach-pairs-v1.pdf). If $V$ lists the character vectors as columns, including the constant, $G=VV^\top$, $M$ is the number of words, $e_0$ selects the constant and $H=2^{35}$, the test checks integers $T,W$ satisfying

$$
 r=\|GT-HI\|_1<H,\qquad
 \min W\cdot(H-r)>\|T\|_1\,\|MH e_0-VW\|_1 .
$$

All matrix norms here are maximum absolute column sums. The exact weights are $(W+V^\top G^{-1}(MH e_0-VW))/(MH)$. The first inequality implies invertibility and bounds the correction, and the second ensures positivity. The program checks overflow bounds before integer matrix products. The proof does not treat floating-point residuals as zero.

Run both commands from the repository root with NumPy installed and assertions enabled.

~~~sh
python -B check_isolation.py
python -B check_reverse.py
~~~

The second checks the [combinatorial diagnostics](reverse.md), including the unusual fact that every six-position assignment occurs at least four times in the second example.

## 2. A limitation of density arguments

We now prove that the pattern of passing orders in a short interval can be prescribed remarkably freely **after deleting a negligible proportion of primes**. This part uses Theorem 1 of the [earlier note](goldbach-pairs-v1.pdf) as a proved input within this project. Both arguments are open to independent checking.

**Theorem.** Fix $t\ge1$, $B>0$ and $0<\eta<1$. There exists a single subset $\mathcal Q$ of the primes with relative density one and infinitely many dyadic scales $X$ with the following behavior. Put $L=\log X$ and $H=\lfloor L^B\rfloor$. At each selected scale there is a center $n$ with all $m_j=n+2j$, $|j|\le H$, in $[X,2X)$. At most $\lfloor L^{1-\eta}\rfloor$ of the indices may be marked. Give each marked index a desired first failing order $a_j\in\{1,\ldots,t\}$. One can prescribe these markings and orders in advance, or at each stage of constructing the subset.

- Every unmarked row admits a $t$-wise uniform distribution.
- Each marked row admits an $(a_j-1)$-wise uniform distribution and no $a_j$-wise uniform distribution.
- Every row in the window still has $\gg X/L^2$ words.

The quantifiers specify a construction for each schedule of markings. They do not permit changing the selected failures after fixing the subset.

In particular one may mark just the center, obtaining isolated failures surrounded by a number of good neighbors growing faster than any **preassigned fixed** power of the logarithm, by choosing a larger $B$. For $B<1-\eta$, one can eventually mark every position if desired, and prescribe arbitrary patterns of the first failing order.

### Two upper bounds, including actual overlap of prime rows

For each fixed $\gamma>0$, uniformly in distinct $m,n\in[X,2X)$, the following counts of integers $p$ in $[1,X/2)$ are bounded by

$$
\begin{aligned}
\#\{p:p,m-p\ \text{prime}\} &\ll_\gamma X/L^{2-\gamma},\\
\#\{p:p,m-p,p+n-m\ \text{prime}\} &\ll_\gamma X/L^{3-\gamma}.
\end{aligned}
$$

The second count bounds the number of *second* primes used by both rows. For shared first primes the same bound follows from the forms $p,m-p,n-p$. The bounds concern the original primes, before any thinning. They show that distinct typical rows have little overlap in either role, even for nearby integers.

Here is an elementary truncated sieve proof. Write $u=2$ or $3$. It suffices to treat $0<\gamma<1$. Choose $\alpha=\gamma/8$, $z=\exp(L^{1-\alpha})$ and $Y=L^2$. Retain primes $Y<\ell\le z$ not dividing $mn(n-m)$ in the triple case or $m$ in the pair case. The forbidden residues are the roots of the forms, precisely $u$ distinct residues at each retained prime. Prime values at most $z$ cost at most $u z$ inputs, by injectivity of each linear form.

Let $V=\prod_\ell(1-u/\ell)$ over the retained primes. We claim
$$
 V\ll \left(\frac{(1+\log Y)^3}{\log z}\right)^u.
$$
Indeed the reciprocal Euler product over all primes up to $z$ is at least $\sum_{d\le z}1/d\ge\log z$. For $y>1$ one has $\sum_{p\le y}1/p\le e\log(1+\log y)$ by taking $s=1+1/\log y$, using $1/p\le e p^{-s}$ there and $\zeta(s)\le1+1/(s-1)$. Thus the small-prime reciprocal product is $O((1+\log Y)^3)$ by taking logs and summing the square errors. The exceptional prime divisors above $Y$ cost a bounded factor, since their number is $O(L)$ and each reciprocal is at most $1/Y$. Now use $1-u/\ell\le(1-1/\ell)^u$.

Truncate inclusion-exclusion after the first even integer $J\ge L^{\alpha/2}$. Bonferroni gives an upper bound. For each selection of $j$ primes the Chinese remainder theorem gives $u^j$ forbidden joint classes, with total counting error at most $u^j$. All errors together cost at most $(J+1)(uz)^J=X^{o(1)}$. For the main terms, with $\lambda=\sum_\ell u/\ell=O(\log L)$, the absolute tail of the product expansion is bounded by $\sum_{j>J}\lambda^j/j!$, smaller than any fixed inverse power of $L$. The bound on $V$ therefore proves both estimates since $u\alpha<\gamma$. No unproved prime-tuple asymptotic is needed.

### Proof of the theorem

Choose a sequence of sufficiently separated dyadic scales, successively. At each stage take $X$ so large that all primes deleted at earlier stages number at most $X/L^3$ and lie below $X/4$. We also require the next scale to exceed $4X$.

Apply the earlier note's Theorem 1 on the full primes with order $2t-1$, relative tolerance $1/2$ and exponent $A>B+3$. Choose good rows that also obey the lower bound $|A_m|\gg X/L^2$ proved there. Each exceptional row forbids at most $2H+1$ centers. Removing these and the boundary strip leaves plenty of even centers, since $(2H+1)O(X/L^A)+O(H)=o(X)$. Choose one center $n$.

For a marked row $m_j$ let $C_j$ be a fixed set of $a_j$ coordinates, for instance the lowest ones. Consider its original representations $p=2x+1$ and $q=m_j-p$. Delete the **second** prime $q$ exactly for words satisfying $\chi_{C_j}(x)=-1$. Perform all these deletions by union. Each such $q$ lies in $(X/2,2X)$, so it is never a first prime of any row in this window.

Fix a row and temporarily ignore its own deletion instruction, if any. An earlier-stage deleted prime can remove at most one of its words. At the current stage a deletion for another marked target $m_i$ can affect this row only when the second prime is shared. Then the original first prime at that other target must be $p+m_i-m_j$. The triple estimate with $\gamma=\eta/2$ bounds all collateral losses in the row by
$$
 X/L^3+O_\eta\big(L^{1-\eta}X/L^{3-\eta/2}\big)
 =o(X/L^2).
$$
Later scales cannot remove any further prime in the window. Thus, before its own instruction, each row loses a vanishing fraction of its words. The robust theorem supplies a $(2t-1)$-wise uniform law with weights at most $3/(2M')$ on its $M'$ remaining words. Unmarked rows are finished.

For a marked row, now impose its own deletion. This conditions the law on $\chi_{C_j}=+1$, an event of probability $1/2$. For every nonempty $S$ of size at most $a_j-1$ the conditional mean of $\chi_S$ is
$$
\mathbb E\chi_S+\mathbb E\chi_{S\mathbin{\triangle}C_j}=0.
$$
Indeed the symmetric difference is nonempty and has size at most $2a_j-1\le2t-1$. The parity of $C_j$ is fixed, ruling out $a_j$-wise uniformity. At least $M'/3$ words remain by the upper bound on atom mass. Distinct words have distinct second primes, so ignoring then imposing the row's own instruction exactly describes the union of all deletions, including overlaps.

Finally the number of primes removed at this stage is at most
$$
 O_\eta(L^{1-\eta}X/L^{2-\eta/2})=o(X/L).
$$
For every cutoff between $X/2$ and half the next selected scale, this bound plus the earlier deletions is $o(X/L)$. The elementary lower bound $\pi(X/2)\gg X/L$ follows, for example, from the [factorial argument](reverse.md). Hence the single set of primes left over has relative density one. This proves the theorem.

## 3. The same global almost-all property survives

In fact, Theorem 1 of the earlier note remains true for the thinned set at every fixed order, with the same tolerance and deletion constant. To verify it, consider an arbitrary large dyadic row scale $Y$, not necessarily a selected scale. Let $X$ be the latest selected scale with $X<4Y$. Later deletions are all above $2Y$. All stages before $X$ together delete at most $X/(\log X)^3=O(Y/(\log Y)^3)$ primes. Each costs at most two words on any row.

Take $m\in[Y,2Y)$ different from the marked targets of stage $X$. A prime $q$ deleted at a marked target $v$ can occur in either role at $m$ only if
$q,\ v-q,\ m-q$
are all prime. Here $q<2Y$ and $v<8Y$. The same truncated sieve estimate applies on this longer interval: the roots are $0,v,m$, the product of their nonzero differences is $O(Y^3)$, and the counting interval has length at most $2Y$. Consequently even after summing over the $O((\log Y)^{1-\eta})$ marked targets, each such row loses $o(Y/(\log Y)^2)$ words. The marked targets themselves fit within any of the allowed exceptional-set bounds.

Apply the good-row moment estimates on page 5 of the earlier note for the desired fixed order. The unthinned rows outside the exceptional set have size $\gg Y/(\log Y)^2$. To pass the first, second and fourth moments through this vanishing fractional deletion, also bound the eighth moment uniformly. The same Walsh calculation at degrees up to eight times the desired order does this: take the saving exponent larger than four times the order plus two, and in the passage to equal weights remove temporarily the initial segment below $Y/(\log Y)^{4t'+4}$ for order $t'$. On the uniform cube, applying the fourth-moment bound to $f^2$ of degree at most $2t'$ gives $\mathbb E f^8\le9^{2t'}(\mathbb E f^4)^2=O_{t'}(1)$. Cauchy–Schwarz now bounds the lost absolute moments up to order four by $o(1)$ uniformly. The reweighting lemma applies afresh, retaining its full deletion allowance.

## 4. Interpretation

A proof that one bad integer forces many bad neighbors **for the full set of primes** must exploit a feature not shared by the thinned set. Global prime density, the existence of many representations at the center, the robust almost-all theorem and the two upper sieve estimates can coexist with isolated failures.

In the constructed windows the conclusion is explicit. Every row in each window except the marked rows passes, with many representations at every target. This local fact alone rules out any uniform nearby-failure principle for arbitrary relative-density-one prime sets. We have not disproved a large-scale implication specific to the full primes or proved that a genuine bad row exists above the GN04 cutoff.

For background on different additive questions about dense prime subsets see [Density versions of the binary Goldbach problem](https://arxiv.org/abs/2405.18576). We make no claim of literature priority.

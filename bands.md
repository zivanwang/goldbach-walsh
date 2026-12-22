# Keeping most of a row while making every moment indispensable

**Research draft · v1.12 · 22 December 2026.** [中文导读](zh-v112.md) · [Full unfiltered example](facet.md) · [Graph tests](overlap.md) · [17-bit verifier](check_band.py)

## 1. A central band of signs

Take $b$ bits, write $z_i=(-1)^{x_i}$ for $0\le i<b$, and append an anchor $z_*=1$. With $r=b+1$, every singleton and every pair product is now an edge product $z_i z_j$ on the $r$ vertices. Fix signs $\sigma_i\in\{1,-1\}$, taking $\sigma_*=1$. Write $y_i=\sigma_i z_i$. A change of signs does not alter any zero requirement. For a nonnegative integer $h$ of the same parity as $r$ and $h^2<r$ consider the band
$$
 {\cal B}=\left\{x:\left|\sum_i y_i\right|\le h\right\}.
$$
On this set
$$
 \sum_{i<j}y_i y_j=\tfrac12\left((\sum_i y_i)^2-r\right)\le (h^2-r)/2<0. \tag{1}
$$
Thus the full collection is impossible.

**Exact multipartite criterion on the band.** Partition the $r$ vertices into nonempty classes and impose zero expectations on all cross-class products. This is feasible on the full band precisely when the number $o$ of classes of odd size is at most $h^2$.

Indeed write $S_j$ for the sum of the $y$'s in class $j$. Cross constraints imply $\mathbb E(\sum S_j)^2=\sum\mathbb E S_j^2\ge o$. Conversely, set all even class sums to zero and all odd class sums to signs. We need exchangeable signs on $o$ places, with pair products of expectation zero and absolute total at most $h$. For $o=0,1$ this is immediate. For $o\ge2$ choose the absolute total by mixing its smallest possible value (0 or 1) and $\min(o,h)$ so its second moment is $o$. This is possible since $h$ and $o$ have the same parity and $h^2\ge o$. Give both signs of a nonzero total equal probabilities and conditionally choose uniformly. Exchangeability gives the required pair expectations.

Within each class fill in signs uniformly with that sum, independently given all the sums. Cross products have the desired expectations by conditioning. Multiply every sign by the one at the anchor to set the anchor to 1. This preserves the band and every product. This proves the criterion.

The full band also realizes every assignment on any $k\le\lfloor(b+h-1)/2\rfloor$ actual positions. The prescribed signs including the anchor sum to at most $k+1$ in magnitude. There are $b-k$ signs still free, enough to bring the absolute sum down to $h$ or below, with the required parity. This bound is tight by prescribing the $k$ signs to agree with the anchor when $k$ is larger.

It follows that the smallest chromatic number of an obstructing graph on the $r$ vertices is exactly $h^2+2$. A graph with fewer colors has at most $h^2$ odd classes by parity and is covered by the feasible cross-class test. Conversely, take $h^2+1$ singleton classes and one remaining odd class. This also illustrates why a statement about disjoint tests alone cannot generally give simultaneous uniformity.

## 2. Deleting one term

Set $r=h^2+2$, so $b=h^2+1$ and $d=\binom r2$ is the number of equations. Omitting any one edge $ab$ leaves a feasible system by the criterion with $\{a,b\}$ as a class and all others singletons. This includes omitting a singleton moment of the original bits. More explicitly, take $y_a=-y_b$ with random orientation. Independently take uniform signs on the other $m=h^2$ positions conditioned on absolute sum $h$. Set the anchor as before. The omitted sign product is always $-1$.

Conversely, (1) forces any law satisfying the other equations to have $y_a y_b=-1$ almost surely and to be on the boundary $|\sum y_i|=h$. For arbitrary tolerances $\delta_{ij}\ge0$ on the absolute moments the necessary and sufficient test is
$$
 \sum_{i<j}\delta_{ij}\ge1.
$$
Necessity follows from (1) and sufficiency follows by mixing the one-omission laws proportionally to the tolerances. The optimal common tolerance is $1/d$. The same reasoning applies on any subset of the band supporting all the one-omission laws. The general weighted version on a complete prime row appears in [the 24,866 example](facet.md).

## 3. An exact experiment on genuine prime pairs

Take $n=570570$, $b=17$, $h=4$. Use $p=2x+1$ with $0\le x<2^{17}$ and both $p,n-p$ prime. Reverse the signs of bits 5, 6 and 9 in (1), numbered from zero. In other words the band condition is $|1+\sum_{i=0}^{16}(-1)^{(x\mathbin{\rm xor}608)_i}|\le4$.

| Population | Number of words | Fairness result |
|---|---:|---|
| Full row | 9,570 | All 153 equations hold for one law |
| Restricted band | 7,294 | All together fail, every proper subsystem is feasible |
| Band boundary | 2,536 | Same as the band |
| Boundary with the omitted pair opposite | 1,184 to 1,375 | The other 152 equations hold, for each omission |

The band on actual primes still realizes every assignment on any seven of the 17 bits. The least cell counts for five, six and seven observed positions are respectively 79, 19 and 1. The checker counts the cells by restricting the full Walsh transform of the band indicator to each set of positions and inverting on that smaller cube.

This uses a **deliberately chosen subset** of genuine prime pairs. The band retains about 76.2% of a full row that works. The unfiltered full-row failure at 24,866 is a separate example. In particular this experiment does not refute any claim about the complete row at 570,570.

Run with Python 3.10+ and NumPy, keeping the graph checker beside the band checker.

~~~sh
python -B check_band.py
~~~

For each omission $ab$ restrict as above. The products involving $b$ are negatives of the corresponding products involving $a$ on the remaining vertices. The sum of products among the remaining vertices vanishes identically. Retain the constant, the 16 products with $a$ and all but one of the 120 remaining products. The resulting matrix $V$ has 136 rows. The script checks the identities and a strictly positive solution on all eligible columns. It also checks the full row with all equations.

For $G=VV^\top$ and $q$ columns the numerical proposal gives integer weights $W$ and approximate inverse $T$ at scale $H=2^{32}$. The integer tests are
$$
 \rho=\|GT-HI\|_{1\to1}<H,\qquad
 (\min W)(H-\rho)>\|T\|_{1\to1}\|VW-qHe_0\|_1 .
$$
The inverse series gives $\|G^{-1}\|_{1\to1}\le\|T\|_{1\to1}/(H-\rho)$. Thus subtracting $V^\top G^{-1}(VW-qHe_0)$ from $W$ gives exact positive rational weights after division by $qH$. The script checks integer accumulation limits and uses unbounded integers for the final inequality.

## 4. Transferring the construction to large populations

The following argument isolates the arithmetic input. It explains why maximal failures after selection can be frequent even if the full populations behave well.

On a sequence of cubes with $b=h^2+1\to\infty$ let $U$ be fair expectation and $f\ge0$ a probability density relative to $U$ supported on the population. Put $\widehat f(I)=U f\chi_I$ and suppose
$$
 U f^2\le b^K,\qquad
 \max_{\substack{I\ne\varnothing\\ \min(|I|,b-|I|)\le R}}|\widehat f(I)|
 \ll_{R,F} b^{-F} \tag{2}
$$
for fixed $K$ and any fixed $R,F$. Only finitely many choices of $R,F$ are needed for each conclusion.

**Claim.** For every fixed $A>0$, except for $O_A(b^{-A})$ of the $2^b$ choices of orientation, the band retains $2\Phi(1)-1+o(1)$ of the original probability, where $\Phi$ is the standard normal distribution function. It fails all equations jointly but supports all the one-omission laws with their respective forced products. The retained fraction approaches about 68.27%. The population itself supports all equations together for large $b$, by the ordinary low-moment inverse test.

### 4.1. Translating a symmetric restriction

For signs $\sigma_i=(-1)^{u_i}$ chosen with $u$ a uniform $b$-bit word, work in the translated variable $z=x\mathbin{\rm xor}u$ with density $f(z\mathbin{\rm xor}u)$. Let $g$ be any of the following functions of the translated bits.

* The band indicator with the standard all-positive orientation.
* For one edge $ab$, the indicator of the boundary with $y_a=-y_b$, multiplied by a product of up to four sign coordinates, including the empty product.

Such a $g$ is bounded by one and invariant under all permutations of positions outside at most six exceptional positions. The anchor is already fixed. Walsh orthogonality gives
$$
 \mathbb E_u\left|U_z f(z\mathbin{\rm xor}u)g(z)-Ug\right|^2
 =\sum_{I\ne\varnothing}\widehat f(I)^2\widehat g(I)^2. \tag{3}
$$
The layers of distance at most $R$ from either end contribute $O_{R,F}(b^{-2F})$ by (2) and Parseval. For any remaining $I$, its orbit under the permutations fixing the exceptional positions has size at least $\binom{b-6}{R-5}$ for $R\ge6$ and large $b$. Indeed both the free part and its free complement contain at least $R-5$ positions, and one may freeze additional positions to total six. Thus $|\widehat g(I)|^2\le1/\binom{b-6}{R-5}$ by symmetry and Parseval. The middle contribution is $O_R(b^{K-R+5})$.

There are $O(b^6)$ tests. Take $R,F$ sufficiently large and apply Chebyshev and a union bound to achieve error at most $b^{-20}$ for all tests at once except for the stated fraction of orientations. The fair band mass tends to $2\Phi(1)-1$ by the central limit theorem, since the fixed anchor shifts the sign sum by only one. The fair mass of each boundary event with opposite endpoints is $\asymp b^{-1/2}$ by the central binomial estimate. For this calculation one can start with all $r$ independent signs and then multiply by the anchor sign. This leaves every even product and all the events unchanged.

### 4.2. Stability of the exact equations on the boundary

Under the fair law conditioned on one of those events work before fixing the anchor. Write $u_1,\dots,u_m$ for the remaining signs with absolute sum $\sqrt m=h$, and $a$ for the independent fair orientation of the opposite pair. Pair products $u_i u_j$ have mean zero by exchangeability. Use the same rows as the numerical check, namely the constant, $au_i$ for every $i$ and all but one $u_i u_j$. The constant and the orientation rows form an identity block orthogonal to the remaining rows.

For the **complete** list of $N=\binom m2$ products among the remaining signs, the moment matrix is $I-D/d_0$ where $D$ joins disjoint two-sets and $d_0=\binom{m-2}2$. Two distinct overlapping products have mean product zero. The disjoint expectation is constant by symmetry and equals $-1/d_0$ since the sum of the $N$ products vanishes identically.

For any edge vector $w$ one has
$$
 w^\top D w=(\sum_e w_e)^2-\sum_i(\sum_{e\ni i}w_e)^2+\|w\|_2^2 .
$$
The all-ones vector is killed by $I-D/d_0$, while on its perpendicular space the quadratic form is at least $(1-1/d_0)\|w\|_2^2$. If one coordinate is set to zero, projection off the all-ones vector retains at least $1/N$ of the squared norm by Cauchy–Schwarz. This gives least eigenvalue $\gg b^{-2}$ after deleting the redundant row, for $h\ge3$.

Let $v$ be the retained row vector written as a column and $G_0$ this fair conditional moment matrix. Then $G_0 e_0=e_0$. On the actual translated population restricted to the event and normalized, (3) and the event mass give a matrix $G$ with entrywise error $O(b^{-19})$ from $G_0$. Its dimension is $O(b^2)$, so the operator error is $O(b^{-17})$ and $\|G^{-1}\|_2\ll b^2$. Consequently
$$
 \|G^{-1}e_0-e_0\|_2\ll b^{-15}.
$$
The multiplier $v^\top G^{-1}e_0=1+o(1)$ uniformly, and it sets the retained moments to $e_0$ exactly. The other required equations follow from the two identities used in Section 3. Rational probabilities follow by density within the rational affine system. This proves all omissions simultaneously as existence statements, with different probabilities. The common impossibility follows from (1).

## 5. Conditional application of the earlier prime estimate

Take $X=2^{b+2}$ and $b=h^2+1$, and consider even centers in any interval of length $H\ge X^{1/3+\epsilon}$ in $[X,2X)$ for fixed $0<\epsilon<2/3$. Use the full row $A_n$ with initial weights proportional to $\log(p)\log(n-p)$.

Assuming [v1.9, estimate (3) for label 1](permutations.md), outside $O_A(H/(\log X)^A)$ centers one obtains the preceding conclusion for all but $O_A(b^{-A})$ orientations, for any fixed $A$. Sum the estimates over the polynomially many high prefixes, with the prefix character signs. For a nonconstant low character supported entirely on the prefix the main terms cancel. For other low characters or those omitting at most a fixed number of bits the suffix estimates have zero main term. Normalization uses the constant main term bounded below in average by an absolute positive constant. The density is $O(b^2)$, so (2) holds to the finite precisions used above. The estimates for characters near full degree are important, since on a boundary the total sign product can be fixed.

The retained fraction holds also for **word counts**. The log weights and uniform probabilities on the row have vanishing total variation distance. Indeed the row contains $\gg X/(\log X)^2$ words by its weighted mass. The range $p<X/(\log X)^5$ is negligible by counting all integers there. On the rest both logarithms equal $(1+o(1))\log X$ uniformly. One can also fix a single orientation for most centers in a specified interval by averaging the failure counts over orientations.

The earlier input draws on [Matomäki, Radziwiłł, Shao, Tao and Teräväinen](https://arxiv.org/abs/2411.05770) and [Mauduit and Rivat](https://ems.press/content/serial-article-files/32075?nt=1#page=4). The application still depends on independent review of the earlier derivation. No such estimate enters the finite verifications. The asymptotic example is a selection effect and does not give infinitely many failures of full prime rows.

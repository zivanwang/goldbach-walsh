# Testing a hidden prime-pair row with grouped counts

**Research note · v1.6 · 22 December 2026.** Human-directed research with OpenAI Codex. Unrefereed. No priority claim. [中文导读](zh-v16.md) · [Estimates for every large center](blocks.md) · [Earlier reconstruction from individual records](diagonal.md)

## 1. What to retain from the neighbors

Let $X=2^k\le n<2X$ with $n$ even. Write $N=X/4=2^b$. On words $0\le i<N$ put $p_i=2i+1$ and $q_i=n-p_i$. The Boolean lists $u_i,v_i$ indicate primality of $p_i,q_i$ respectively, with both flags at word 0 set to zero to match the earlier range. The hidden center is $A=\{i:u_i v_i=1\}$. The visible record $(i,j)$ has $i\ne j$, $u_i v_j=1$ and sum $n+2(i-j)$. The ranges are fixed relative to $n$ even for the other targets.

For word sets $I,J$ let $C(I,J)$ count visible records with $i\in I,j\in J$. If only records inside a panel of $B$ consecutive words are used, the numerical radius is at most $2(B-1)$. Put $a_I=\sum_{i\in I}u_i$, $b_I=\sum_{i\in I}v_i$, $d_I=|A\cap I|$. For **arbitrary** Boolean lists,

$$
 C(I,J)=a_I b_J-d_{I\cap J}.
$$

These counts remember the roles of both summands. Keeping only the number per shift loses information, even if all shifts are given. On three bits set both lists equal to the indicator of $\{1,2,4,7\}$, then set both to the indicator of $\{1,4,6,7\}$. Reflection $i\mapsto8-i$ and swapping the two roles preserve every shift count, including the center, and the endpoints. The first center is pairwise uniform under equal weights. In the second, the highest and lowest bits are never both zero. This counterexample concerns Boolean lists. It makes no claim about a second prime table.

## 2. Four numbers detect a hit

For disjoint $I,J$ abbreviate $C(I,J)$ as $C_{IJ}$. Then

$$
 \Delta=C_{IJ}C_{JI}-C_{II}C_{JJ}
        =d_I C_{JJ}+d_J C_{II}+d_I d_J\ge0.
$$

Expand $(C_{II}+d_I)(C_{JJ}+d_J)=C_{IJ}C_{JI}$ to get the identity. If both within-group counts are positive, **strict inequality is equivalent to a central hit anywhere in the two groups**. Strict inequality always suffices. Without the positivity hypothesis, a single central hit can go undetected.

For three disjoint sets $I,J,K$ we have a more selective test

$$
 \Gamma_I=C_{IJ}C_{KI}-C_{II}C_{KJ}= d_I C_{KJ}. \tag{1}
$$

This is just cancellation of $a_I b_J a_K b_I$. The other two groups need no restriction related to the property tested inside $I$. Any positive $C_{KJ}$ gives the **exact number** by division. With three colors, cycle their roles to recover the total, checking each denominator. Neither test uses a diagonal cell.

### An exact reverse criterion

An order-$t$ law on $A$ makes any $t$ or fewer bits jointly uniform. Allow zero weights. Write $\chi_S(i)=(-1)^{\sum_{j\in S}\mathrm{bit}_j(i)}$. Such a law exists exactly when the origin belongs to the convex hull of the vectors $(\chi_S(i))_{1\le |S|\le t}$ on $A$. This follows by expanding each pattern indicator in the characters. Write $\mathcal F_t$ for the real mean-zero degree-at-most-$t$ Walsh polynomials of uniform second moment one, with $1\le t\le b$. For $f\in\mathcal F_t$ let $S_f=\{i:f(i)\le0\}$.

The fewest central words whose deletion destroys the law is

$$
 \kappa_t(A)=\min_{f\in\mathcal F_t}|A\cap S_f|.
 \tag{2}
$$

Indeed, deleting one such intersection leaves a strict separator, or the empty set. Conversely, strict separation of a surviving nonempty set from the origin puts its entire complement of nonpositive words among the deletions. If the surviving set is empty the inequality is automatic. Only finitely many different sublevel sets occur. An already infeasible set has depth zero.

Split each panel into three colors. For every target color $D$ choose the other two as $J,K$. If all denominators are positive, apply (1) to $I=D\cap S_f$ and sum over panels and colors. The minimum of those sums of **normalized** gaps is exactly (2). In particular strict positivity for each $f$ is equivalent to existence of the law. This criterion requires access to grouped counts for the requested subsets. It does not assert that minimizing over $f$ is cheap. [The companion note](blocks.md) bounds the loss due to zero denominators uniformly over *all* subsets.

## 3. A real cubic obstruction beside two contrasting rows

Fix the degree-three integer polynomial supplied for 268,904 in [the earlier data](diagonal.json), with the indicated 16-bit character convention. Keep this **same** function for all three centers. It has 31,597 negative words, no zeros, and on the 1,306 central words of 268,904 its minimum is 9. Restrict both endpoints to its negative set. Split the 65,536 words into 128 consecutive panels of length 512. For two colors use the two halves. For three use color $\lfloor3r/512\rfloor$ at local position $r$.

| Center | Visible records inside panels | Panels with $\Delta>0$ | Recovered negative hits | All central pairs |
|---:|---:|---:|---:|---:|
| 268,902 | 233,747 | 128 | 1,233 | 2,662 |
| 268,904 | 209,324 | 0 | 0 | 1,306 |
| 268,906 | 234,326 | 128 | 805 | 1,595 |

In all 384 two-color tables every entry is positive. In the first panel of the middle row the table is

$$
 \begin{pmatrix}176&242\\280&385\end{pmatrix},
 \qquad 242\cdot280=176\cdot385=67760.
$$

The corresponding gaps at the two other centers are 2,870 and 1,010. The three-color calculation recovers every count separately before inspecting the center. This shows how an entire negative region can contain dense records on both sides of the missing target and still miss every genuine central pair. A positive count for this one polynomial only rules out this witness. The earlier [independent order-three certificates](diagonal.md) also prove feasibility for both neighboring centers.

[check_panels.py](check_panels.py) tests the formulas on all 21,824 input pairs of lengths 3 through 7, the reflection example and the three prime centers. Its visible-record generator enumerates nonzero displacements only.

## 4. A short moment summary for order two

Write $C_{IJ}(g)$ for the same count weighted by a function $g(i)$ of the **first** word. Using the three disjoint colors as before, define $\lambda_I=C_{KI}/C_{KJ}=b_I/b_J$ when the denominator is positive. Thus

$$
 \lambda_I C_{IJ}(g)-C_{II}(g)=\sum_{i\in A\cap I} g(i). \tag{3}
$$

The first term gives the full rectangle on $I$ including its missing diagonal. This is valid with $I$ the entire color. The calibration is independent of $g$. Sum each channel separately over all colors and panels. For characters of degree at most $2t$ their differences supply the entire Gram matrix

$$
 G_{S,T}=\sum_{i\in A}\chi_{S\mathbin{\triangle}T}(i),\qquad |S|,|T|\le t .
$$

Only $2\sum_{j=0}^{\min(2t,b)}\binom bj$ scalar totals go to the verifier, after aggregation. Preparing them uses grouped off-center records and panel calibrations. For integer-valued $g$, the cross term after scaling is integral since the multiplicity at each first word is $b_I u_i$. No floating normalization is needed.

If $G$ is invertible and $P(i)=\sum_S(G^{-1}e_\varnothing)_S\chi_S(i)$ is strictly positive on the **whole cube**, its restriction to $A$ is a probability law of the desired order. The equations follow from $GG^{-1}e_\varnothing=e_\varnothing$. The positivity check needs no list of central pairs. Failure of this sufficient test alone has no converse.

### Finite certificate at 1,048,576

Set $b=18$, $t=2$, and use 1,024 panels of 256 words. Color local word $r$ by $\lfloor3r/256\rfloor$, and take $J,K$ cyclically after $I$. Among the 1,631,567 observed records only within-panel offsets of numerical size at most 510 are used. The smallest denominator is 56. The two unweighted totals are 545,028 and 540,789. Their difference gives 4,239 central words.

The [two arrays](summaries.json) of 4,048 integers each are ordered by degree 0 through 4 and then lexicographically by the increasing tuple of bit indices starting at zero. They imply, for **every** 18-bit word,

$$
 0.129 < 4239 P(i)<2.017 .
$$

Here is how to check the strict inequalities with integers. Let $D=2^{40}$ and take any proposed integer matrix $R$ of size 172. Compute $E=D I-GR$, $\rho=\|E\|_1$ (maximum absolute column sum). If $\rho<D$, then $G$ is invertible and the geometric series gives

$$
 \|D G^{-1}e_\varnothing-R e_\varnothing\|_1
 \le \|R\|_1\rho/(D-\rho).
$$

Evaluate the proposed first column as a Walsh polynomial on all words with an exact integer transform. The right side bounds the absolute error at **each** word. [check_summaries.py](check_summaries.py) uses a floating inverse only to suggest $R$, bounds all fixed-width operations, and checks the final inequalities with Python integers.

~~~sh
python -B check_panels.py
python -B check_summaries.py --summary-only
python -B check_summaries.py
~~~

Use Python 3.10+, NumPy and assertions enabled. The short mode proves the certificate given the two arrays. Full mode regenerates them from noncentral records before separately checking all 4,048 moments against the true center. The earlier [radius-four result](diagonal.md) already settles feasibility at this one target with a subset of 501 words. Here we trade radius for aggregate verification and strictly positive weights on **every** central word. This is still a single instance of the order-two question.

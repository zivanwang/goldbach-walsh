# A prime row where all 78 equations are necessary

**Research note · v1.12 · 22 December 2026.** [中文导读](zh-v112.md) · [Standalone integer check](check_facet.py) · [Smaller graphs](overlap.md) · [An infinite family of restricted examples](bands.md)

## 1. A sharp finite example on a full row

For even $n$ put $b=\lfloor\log_2 n\rfloor-2$ and use the **entire** designated set
$$
 A_n=\{0\le x<2^b: p=2x+1,\ n-p\ \text{both prime}\}.
$$
All counts here use this particular first-summand window. Set $z_i=(-1)^{x_i}$ with bit indices starting at zero. Use the $d=b+\binom b2$ coordinates
$$
 v(x)=(z_i,\ z_i z_j)_{i,\ i<j}
$$
in singleton order followed by lexicographic pair order. A probability law on $A_n$ is pairwise uniform precisely when $\mathbb E v=0$, by the two-bit indicator expansion. A single equation for $z_i z_j$ prescribes the mean of the parity sign. To get a uniform two-bit table one needs both singleton equations too.

**Finite theorem.** For $n=24866$, $b=12$ and $|A_n|=136$. The 78 equations cannot hold simultaneously. Every proper subset can hold. In particular, if all bits must be individually fair, then checking every pair except any one of the 66 pairs is always possible. The omitted pair can be chosen arbitrarily, with a different law each time.

Every one of the 7,920 four-position assignments occurs among the 136 words. For five positions there are 166 missing assignments, counting the choice of positions. This is a separate check on support coverage.

All 78 omission problems share one set of 78 first primes, listed in [the verifier](check_facet.py). The law giving the **least possible error on the omitted equation** is unique in each case, and it gives positive mass to every one of those same 78 words. The verifier uses Python arbitrary-precision integers and requires no package or auxiliary data file.

The center is below the $2^{20}=1,048,576$ starting point in the saved GN04 bit-moment statement. No refutation of that problem or of the Goldbach conjecture follows.

## 2. One inverse proves all assertions

Here is a general criterion. Take a finite family of vectors in $\mathbb R^d$ and a nonsingular matrix $B$ of $d$ of its columns. Suppose
$$
 B R=D I,\qquad D>0,\qquad C_j=\sum_i R_{ij}.
$$
Assume every column of $R$ has all entries strictly of the same sign and $C^\top v\ge D$ on the family, with equality exactly on the selected columns. Then the following statements hold.

* The linear functional $C^\top v$ excludes zero. In fact $C^\top B=D\mathbf1^\top$.
* For any omission $j$ put probabilities $R_{ij}/C_j$ on the selected columns. They are positive, sum to one and give mean $(D/C_j)e_j$. Conversely, if all other equations hold then $C_j\mathbb E v_j\ge D$. Equality requires support on the selected columns and invertibility determines the law.
* Every strictly separating linear combination of the coordinates must use **all** of them. Evaluating it on each of the axis means even fixes the sign of each coefficient. At least $d$ columns are necessary for a subset witnessing all omissions because the $d$ axis means are linearly independent. The exhibited common support has this minimum size.

For the declared list $B$ of 78 prime columns the exact checks give
$$
 D=15541776,\qquad \sum_j |C_j|=30668294082744.
$$
The script constructs a scaled inverse by fraction-free elimination, removes a common factor, checks every entry of the matrix identity, then checks column signs and all 136 inequalities including the equality set. No numerical tolerance occurs in these decisions.

## 3. The full error budget

Give each moment its own permitted absolute error $\delta_j\ge0$. The exact criterion for the existence of a probability law with $|\mathbb E v_j|\le\delta_j$ for every $j$ is
$$
 \boxed{\sum_j |C_j|\delta_j\ge D.} \tag{1}
$$
Necessity follows from the separating inequality. For sufficiency put $s=\sum_j|C_j|\delta_j$ and mix the omission laws with probabilities $|C_j|\delta_j/s$. The resulting $j$th moment is $\operatorname{sgn}(C_j)D\delta_j/s$. On equality the moment vector and law are unique. Thus the calculation answers all choices of nonnegative tolerances at once.

In particular the best possible maximum absolute moment error is
$$
 \min_{\mu\ {\rm on}\ A_n}\max_j|\mathbb E_\mu v_j|
 =\frac{215858}{425948528927}
 \simeq 5.0677015024\,10^{-7}.
$$
The verifier also checks the common-budget extremizer directly. A tolerance of $10^{-6}$ on the moments would accept an approximate fit, whereas zero is rigorously impossible. The error is measured in **sign expectations**. Individual two-bit probabilities have different units.

When only one equation may err, the smallest optimum occurs on the product of bits 7 and 11 and is $1295148/82611730865$. The largest occurs on singleton 8 and is $431716/250629441$. All single-omission errors are therefore nonzero even though the common-budget error is tiny. The same proof works with a norm budget by optimizing the weighted sum in (1) over its nonnegative unit ball.

## 4. Reproduction

~~~sh
python -B check_facet.py
~~~

The matrix was located by numerical search, then reconstructed from the first-prime list. The script recomputes the full prime row by trial division before checking the identity. This example was selected for its property. No claim is made that it is the smallest center with that property.

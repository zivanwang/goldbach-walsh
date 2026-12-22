# One point outside a band of signs

**Research note · v1.14 · 23 December 2026.** Human-directed work developed with OpenAI Codex. Unrefereed. No priority claim. [中文导读](zh-v114.md) · [Original bands](bands.md) · [An inverse criterion](one-triple.md) · [The effect of excluding multiples of three](modulo-three.md)

We ask how much independence a second distribution must have to guarantee that its support contains **one point** which, added to an old set, makes exact pairwise uniformity possible. For a family of minimally infeasible sets the answer is usually four, with an infinite sequence of exceptions requiring five. We also find the sharp probability of drawing such a point at the first sufficient order.

## 1. Set-up and results

Take an integer $h\ge1$, $r=h^2+2$ and $b=r-1$. Use $b$ variable signs and one extra sign called the anchor, fixed to $+1$. We may first work with all $r$ signs $y_i$ free and then multiply every sign by the anchor. This preserves every even product, including all edges $y_i y_j$. Uniformity on every pair of actual bits is exactly the condition that all distinct edges have expectation zero. In this note, uniformity through order $t$ means every nonempty product on at most $t$ **distinct actual bits** has zero mean.

Let $S=\sum_i y_i$ and take the entire old band $|S|\le h$. It fails pairwise uniformity since that would require $\mathbb E S^2=r$. Omitting any single edge suffices for feasibility. Take its endpoints opposite with random orientation, and independently fill the other $h^2$ signs uniformly at sum $h$. Their distinct edge expectations vanish by exchangeability and the squared sum. A proof for the more general family is in [the band note](bands.md).

A **repair** is an individual outside word $z$ such that a distribution on the old band together with $z$ can be pairwise uniform. Write $c=|\sum z_i|>h$.

**Theorem 1.** The word repairs the band exactly when

$$
 c^2\ge 3r-2,\qquad \text{and either } c^2\ne 3r\ \text{or }h=1.
$$

In every successful case its minimum mass in the repaired law is $2/(c^2-h^2)$. The old points used in the construction can all lie on $|S|=h$.

**Theorem 2.** Put the second distribution on the entire cube of $b$ actual bits. The least order of uniformity forcing its support to contain a repair is

| Parameter | Least order |
|---|---:|
| $h=1,2$ | 2 |
| $h\ge3$ and $3r$ is not a square | 4 |
| $h\ge3$ and $3r$ is a square | 5 |

The exceptional widths begin $26,362,5042,70226,978122$. The distribution need not itself be usable on the old band. We keep one of its points and choose the repaired weights afresh. Sections 3 and 4 give the sharp mass of the **set of repairs under the second distribution**, a different quantity from the mass in Theorem 1.

## 2. Proof of the individual classification

Orient the candidate to have sum $c>0$, put $k=(r-c)/2$ and $T=\sum_i z_i y_i$. Global sign reversal is harmless. With an anchored representation, orienting the candidate in this argument may reverse its anchor as well.

In a fair law $\mathbb E T^2=r$ and $\mathbb E ST=c$. If the candidate has weight $w$, its squared values are $c^2$ and $r^2$. Every old point has $S^2\le h^2$ and $T^2\ge r\bmod 2$. Thus

$$
 \frac{2}{c^2-h^2}\le w\le
 \begin{cases}1/r & r\text{ even},\\ 1/(r+1)& r\text{ odd}.\end{cases}
$$

For odd $r$ this requires $c^2\ge3r$. At equality the old law must have $|S|=h$ and $|T|=1$. Since $S-T$ is twice the sum over the $k$ negative positions of $z$, it is $2k$ modulo 4. Fixing $S=h$ by global orientation determines which of $1,-1$ is possible for $T$. Thus $ST$ on the old part is constant, of magnitude $h$. But its required conditional mean is $c/r$, impossible when $h>1$. For $h=1$ the four actual words with equal probabilities work.

### Constructing optimal weights

Set $w=2/(c^2-h^2)$, $D=c^2-r$ and $d=c^2-3r+2$. On old points fix $S=h$. Let $V$ be the sum on the $k$ negative positions of the candidate. It ranges over $-k,-k+2,\ldots,k$. All these values are allowed because the other group has $r-k\ge h+k$ signs of the right parity to realize $h-V$.

To have $\mathbb E V^2=\mathbb E SV=k$ in the combined law, using $V=-k$ at the new point, we need the following first two moments **on the old part**.

$$
 \mu=\frac{k(D+2+2c)}{hD},\qquad
 \nu=\frac{k(D+2-2k)}{D}.
$$

Given $V$, fill the two groups independently and uniformly at their specified sums. The combined second moments of $V$ and $S-V$ equal their group sizes, and their mixed moment vanishes. Exchangeability within each group and $\mathbb E S^2=r$ give all edge conditions. Finally set the anchor.

It remains to realize $\mu,\nu$ on that lattice. For a variable of mean $\mu$ between adjacent lattice values $l,l+2$, the least variance is $(\mu-l)(l+2-\mu)\le1$, by interpolating between those two values. Necessity follows by averaging $(V-l)(V-l-2)\ge0$. The largest second moment is $k^2$, reached using the endpoints. Mixing the two laws fills the interval. For a lattice mean the least variance is zero.

Here $\nu\le k^2$ for $k\ge1$, and direct simplification gives

$$
 \nu-\mu^2=\frac{(r^2-c^2)d(D+2)}{4h^2 D^2}.
$$

Thus whenever $d\ge0$ the mean is in range. For $k=0$ use zero, and for $k=1$ the formula gives $\nu=1$. If $d=0$, then $h=2j,c=2t$ and $t^2-3j^2=1$. Consequently $t,j$ have opposite parity. The constant $V=h/2=j$ has the required parity $k=2j^2+1-t$ and realizes the two moments.

For odd $h$, $d\equiv2\bmod8$ and the case $d=2$ was treated above. For even $h$ the first possible positive $d$ is at least 12. Indeed the values 4 and 8 would require $t^2-3j^2=2$ or $3$ respectively. Reduction modulo 3 excludes 2, and for 3 one obtains $3\mid t$ and then $j^2\equiv-1\bmod3$.

For $h\ge5$, $k\ge2$, $d>0$ outside the excluded case, we have

$$
 2r+8\le D\le r^2-9r+16.
$$

Writing $R=r^2-r$, the variance is at least
$$
 \frac{(R-D)(1-(2r-2)/D)}{4(r-2)}.
$$

The numerator is concave in $D>0$. At the left endpoint it is $10(r^2-3r-8)/(2r+8)\ge4(r-2)$ for $r\ge27$. At the right endpoint its first factor is $8(r-2)$ and its second factor is at least $1/2$. Thus the variance is at least one. For $h=4$ the same argument uses $D\ge46$, with left numerator $260\cdot12/46>64$. For $h=3$ the only remaining case is $c=7$, $k=2$, $\mu=18/19$, $\nu=36/19$, attained on 0 and 2. The smaller cases were already covered. This proves Theorem 1.

## 3. Which order guarantees a hit?

For $h=1,2$ every outside point is a repair. A law uniform through order two must leave the band. Order one can stay inside by the one-edge omission construction with a non-anchor edge. The sharp probability at order two is $2/(r^2-h^2)$, by Theorem 1 at $c=r$ and the second moment lower bound.

Now $h\ge3$. Put $Z=S-1$ in the anchored representation. Choose $|Z|$ from $h-1,h+1$ with second moment $r-1$, give either orientation equal chance and fill the $b$ bits uniformly conditional on $Z$. This is three-wise uniform. Indeed all odd moments of distinct signs vanish by symmetry and the second moment gives every pair. Yet $|S|\le h+2$ and $(h+2)^2<3r-2$, so all repairs are avoided.

For a four-wise uniform law we have
$$
 \mathbb E S^2=r,\qquad \mathbb E S^4=3r^2-2r.
$$
These are the independent-sign moments, since the anchor is fixed and all terms have degree at most four. Let $\ell=r\bmod2$, let $m$ be the largest squared sum **failing** the repair test (including the band), and write $K=3r-2+2\ell$. By Theorem 1, $r<m\le K$ with equality $m=K$ precisely in the exceptional case $3r=c^2$.

The polynomial $(S^2-\ell)(S^2-m)$ is nonpositive outside the repair set. Its expectation is $(r-\ell)(K-m)$. Its maximum occurs at $S^2=r^2$. Thus the minimum probability of a hit is at least
$$
 \frac{(r-\ell)(K-m)}{(r^2-\ell)(r^2-m)}. \tag{1}
$$

The bound is sharp. Take squared sums $\ell,m,r^2$ with masses matching the two moments and total mass one. The last mass is (1). The middle mass is $(r-\ell)(r^2-K)/((m-\ell)(r^2-m))$, and the first is positive since $m>r$ and the mean is $r$. Give both signs of each nonzero sum equal chance and fill all $r$ coordinates uniformly. The second and fourth powers fix the distinct pair and four-fold moments by expansion and exchangeability. Setting the anchor sends each product on one to four actual bits to an even product on two or four of these $r$ coordinates. Thus the result is four-wise uniform. This proves the nonexceptional case and constructs a four-wise law missing all repairs in the exceptional case.

## 4. Why a fifth moment is sometimes needed

Assume $c^2=3r$, $h\ge3$. Necessarily $h$ is odd, $h\ge5$ and $c\ge9$. The failing absolute sums end at $c$. The exceptional pairs $(h,c)$ start with $(5,9)$ and the rule

$$
 (h,c)\longmapsto(2h+c,3h+2c)
$$

preserves $c^2-3h^2=6$. Conversely, for $h\ge5$ the inverse $(2h-c,2c-3h)$ has positive entries and smaller first entry. The only smaller positive seed is $(1,3)$, giving $(5,9)$ on the first step.

For an anchored five-wise uniform law the moments of $S$ in orders zero through five are

$$
 1,\quad 1,\quad r,\quad 3r-2,\quad 3r^2-2r,\quad 15r^2-30r+16 .
$$

Consider
$$
 P(s)=(s^2-1)(s^2-c^2)(s+c-2).
$$

At the odd integers with $|s|\le c$ the polynomial is nonpositive. The last factor can be negative there only at $-c$, which is a root. To the left of $-c$ the polynomial is negative. To the right of $c$ it increases. Thus $P(r)$ times the indicator of a repair dominates $P(S)$. Substitution of the moments gives $\mathbb E P(S)=6(r-1)(r-3)$. The sharp minimum probability is

$$
 \frac{6(r-1)(r-3)}{(r+c-2)(r^2-1)(r^2-c^2)} . \tag{2}
$$

To see attainment use nodes $I=\{1,-1,c,-c,2-c,r\}$. For a node $x$ let $L_x(s)=\prod_{y\in I,\ y\ne x}(s-y)$. Give it mass $\mathbb E L_x(S)/L_x(x)$ using the above moment values. Polynomial interpolation matches every moment through degree five, including total mass. The following table gives the numerators scaled by $9/2$, obtained by expansion with $r=c^2/3$.

| Node | $(9/2)\mathbb E L_x(S)$ |
|---|---|
| $1$ | $c^5+2c^4-36c^2-9c+90$ |
| $-1$ | $(c-3)(-c^4+3c^3+9c^2-9c-18)$ |
| $c$ | $(c^2-9)(-c^4+c^3+6c^2-3c-9)$ |
| $-c$ | $(c^2-9)(c-3)(3-c^2)$ |
| $2-c$ and $r$ | $3(c^2-9)(c^2-3)$ |

For $c\ge9$ the signs in node order $1,-1,c,-c,2-c,r$ are $+,-,-,-,+,+$, exactly the denominator signs. Given $S=s$, fill the $b$ actual signs uniformly at sum $s-1$. All nodes are attainable. For exchangeable signs the expectation of a product on $j$ distinct bits is fixed by the moments of their total through order $j$. Expand the $j$th power and use induction on repeated indices. This gives the required five-wise law. Only the node $r$ is a repair, and its mass is (2).

At $h=5$ the 26 actual bits thus have an explicit extremizer.

| Anchored sum $S$ | $1$ | $-1$ | $9$ | $-9$ | $-7$ | $27$ |
|---|---:|---:|---:|---:|---:|---:|
| Probability | $37/80$ | $13/70$ | $299/1440$ | $13/180$ | $39/544$ | $1/4284$ |

The finite [checker](check_band_transfer.py) reconstructs the small laws using rational arithmetic. It tests every candidate layer for $1\le h\le52$ and twelve terms of each infinite family in this note and the [modulus-three note](modulo-three.md). The proofs above handle the unbounded ranges.

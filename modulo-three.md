# A single congruence can destroy a repair

**Research note · v1.14 · 23 December 2026.** Human-directed work developed with OpenAI Codex. Unrefereed. [中文导读](zh-v114.md) · [Individual repair theorem](single-band.md) · [Two actual prime rows](neighbors84.md)

Here we isolate a loss caused by removing labels divisible by three **from the old set**. The new point itself passes this divisibility test. We also show that every one of the old moment conditions remains indispensable. These are statements about a filtered cube. The last section gives a sharp obstruction for its first instance.

## 1. A residue as a sum of signs

Start with $(h,c)=(4,8)$ and iterate
$$
 (h,c)\longmapsto(2h+c,3h+2c).
$$
Thus $c^2=3h^2+16$ and $h,c$ are multiples of four. Put $r=h^2+2$, $b=r-1$, $a=(r+c)/2-2$ and $d=r-a$. Both $a,d$ are odd. Take $r$ signs including an anchor. Split the positions into a group of size $a$ containing the anchor and a group of size $d$. Denote their sums by $A,B$ and put
$$
 S=A+B,\qquad Q=A-B .
$$

For the arithmetic interpretation use $b$ bits of $x$, $z_i=(-1)^{x_i}$, $p=2x+1$. Choose the signs $y_i$ of the two groups so that their contributions to $Q$ are $(-1)^i z_i$. In other words use that sign in the first group and its negative in the second. Set the anchor to 1. As $b$ is odd,
$$
 p=1+\sum_{i=0}^{b-1}2^i(1-z_i)
 \equiv 2-\sum_i(-1)^i z_i\equiv -Q\pmod3.
$$
All sign changes preserve the requested zero moments. Our old set is
$$
 |S|\le h,\qquad 3\nmid Q .
$$
Both tests are unchanged by a simultaneous reversal of the signs.

## 2. Every equation is still needed

As [before](bands.md), the full set of pairwise uniformity conditions on the actual bits is equivalent to zero expectations on the distinct edges of the $r$ signs. The second moment of $S$ precludes this on the band. We now verify that every single-edge omission still works **after the congruence filter**.

Give the omitted endpoints opposite values with uniformly random orientation. Suppose the remaining group sizes are $u,v$ with $u+v=h^2$. Require the remaining sum to be $h$. Conditional on the orientation, write $U$ for the sum in the first remaining group and $h-U$ for the other. We seek
$$
 \mathbb E U=u/h,\qquad \mathbb E U^2=u,\qquad
 2U-h+\sigma\not\equiv0\pmod3
$$
where $\sigma=0$ for two omitted endpoints in one group, and $\sigma=2$ or $-2$ for a mixed pair according to its orientation. These two moments imply $\mathbb E(h-U)^2=v$ and $\mathbb E U(h-U)=0$. Fill each group uniformly conditional on the sums and independently of the other group given those sums. This gives zero moments for the remaining edges. Each remaining sign has conditional mean $1/h$ in either orientation, so edges from an omitted endpoint to the remaining vertices also average to zero. Set the anchor last.

For $h\ge16$ each of $u,v$ is at least $h^2/4\ge 2h$ since $c\le 2h$. The range of $U$ contains all integers of parity $u$ between $-h$ and $2h$. Removing one residue class modulo 3 leaves gaps of at most four. At the required mean $u/h\in[0,h]$, a mixture of its nearest allowed neighbors has variance at most 4. The extreme surviving values in this interval give variance at least $(h-2)^2$. Indeed the first and last allowed values may be up to three units from the interval endpoints, but $u/h$ is at least $h/4$ from 0 and $h$. The required variance $uv/h^2$ lies between $h^2/16$ and $h^2/4$. Interpolation gives the law.

For $h=4$, $a=11$, $d=7$, the following table gives a short direct check. The two pairs of endpoints bracket the mean with variance respectively at most and at least $uv/16$.

| $u$ | $\sigma$ | Near pair | Far pair |
|---:|---:|---|---|
| 9 | 0 | 1, 3 | $-3,9$ |
| 11 | 0 | 1, 3 | $1,9$ |
| 10 | 2 | 2, 6 | $0,8$ |
| 10 | $-2$ | 2, 4 | $-2,10$ |

Consequently even the optimal maximum absolute edge error remains exactly $1/\binom r2$. The sum of edge products is at most $-1$ on the band, and mixing the single-omission laws equally realizes the bound.

## 3. A family of lost points

Choose any two positions in the second group. Write $C$ for the sum of their two signs. Consider the candidate with all first-group signs positive and precisely the chosen two signs positive in the second group. At this candidate
$$
 S=c,\quad Q=r-4,\quad C=2 .
$$
It survives the residue filter, since $h^2-2$ is nonzero modulo 3. It repairs the unfiltered band by [Theorem 1](single-band.md) since $c^2=3r+10$. There are $\binom d2$ such candidates.

Define $L=Q+3C$. Its coefficients are $+2$ on the two chosen positions and $\pm1$ elsewhere. Under pairwise uniformity,
$$
 \mathbb E L^2=r+6,\quad \mathbb E C^2=2,\quad \mathbb E S^2=r .
$$
Therefore the following polynomial has mean zero.
$$
 F=L^2-3C^2-4-\frac{r-4}{2}(S^2-h^2).
$$

On the old boundary $|S|=h$ we have $Q=2A-S\equiv2\bmod4$, since $a$ is odd. If $C=0$ then $L^2\ge4$. If $C=\pm2$ then $4\mid L$ and $3\nmid L$, so $L^2\ge16$. Either way $F\ge0$. In the interior $|S|\le h-2$ the final term contributes at least $(r-4)(2h-2)>16$, again giving $F\ge0$.

At the candidate $L=r+2$ and $F=2r+12>0$. Any fair law would need positive mass on that point by the bound on $S^2$ within the band. This contradicts $\mathbb EF=0$. The form depends on the chosen pair of positions, so the argument is about **individual** additions.

## 4. Paying for the missing multiples of three

For $h=4$ take the original band without the congruence restriction and one of the 21 candidates in Section 3. The following alternative form again has expectation zero under pairwise uniformity.
$$
 g=L^2-3C^2+126-8S^2 .
$$
At the candidate $g=2$. On the band $g\ge2$ except at $|S|=4$, $|C|=2$, $Q=-3C$, where $g=-14$. Indeed the interior is immediate. On the boundary $Q\equiv2\bmod4$ and for $C=\pm2$ the value of $L$ is a multiple of four. Only $L=0$ escapes the lower bound. All such exceptions have $3\mid Q$. Thus the mass on those exceptional old points must be at least $2/(2+14)=1/8$.

The bound is exact. In the next table write $B'=B-C$. Choose each of the three groups of sizes 11, 5, 2 uniformly and independently conditional on their sums. Then set the anchor.

| $(A,B',C)$ | Mass in units of $1/48$ |
|---|---:|
| $(1,1,2)$ | 15 |
| $(1,3,0)$ | 18 |
| $(3,1,0)$ | 6 |
| $(5,1,-2)$ | 6 |
| $(7,-1,-2)$ | 1 |
| $(11,-5,2)$ | 2 |

The three second moments are $11,5,2$ and the three cross moments vanish by direct summation. Only the fourth row has $3\mid Q$ and its mass is $1/8$. The last row is the candidate with the optimal mass $1/24$.

In the [prime experiment](neighbors84.md), the same minimum is attained even when all unscaled old points must be genuine prime pairs and all added multiples of three must arise by scaling both primes in a decomposition of 190,190. That last assertion is finite. The infinite family above requires only the divisibility filter.

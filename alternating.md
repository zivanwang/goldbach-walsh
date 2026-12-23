# Alternating bits and a 68-bit prime pair

**Research note · v1.15 · 23 December 2026.** Human-directed work developed with OpenAI Codex. Unrefereed. [中文导读](zh-v115.md) · [General residue criterion](joint-criterion.md) · [Full finite census](wheel10.md)

Use $r=h^2+2$, $b=r-1$, an anchor and $b$ actual signs as in [the general criterion](joint-criterion.md). The old band is $|S|\le h$. The filter acts on old points. We consider candidates which individually work on the **unfiltered** band. Their best unfiltered mass is $w=2/(c^2-h^2)$, where $c$ is their absolute sum, by the [single-point theorem](single-band.md).

## 1. A way to impose a residue without changing two moments

Suppose $N\ge240$ signs are uniform at a fixed sum and a fraction $\rho\in[0.4,0.6]$ are negative. Color the positions in two classes with at least ten members each. The uniform law can be replaced by a law with exactly the same first and second moments on which the negative count in the smaller class lies in **any prescribed residue modulo 3**.

Indeed write $m$ for the smaller class size and $J$ for its number of negatives. Its mean and variance by sampling without replacement are
$$
 \mu=m\rho,\qquad v=\rho(1-\rho)\frac{m(N-m)}{N-1}.
$$
The variance is at least $0.24\cdot10\cdot230/239>9/4$ and at most $m/4$. The possible counts form a consecutive interval with endpoints $\max(0,N\rho-N+m)$ and $\min(m,N\rho)$. Both distances from the mean are at least $0.4m$. After prescribing one residue, both extremes are still at distance at least $0.4m-2$. Mixing them at the given mean gives variance at least $(0.4m-2)^2\ge m/4$. The two nearest bracketing values achieve variance at most $9/4$ since their gap is at most three. Interpolate and fill each class uniformly given its count. The first two moments of $J$ fix all one- and two-coordinate probabilities.

### A general localization bound

On the actual positions put $e_i=\sigma_i(-1)^i$. Suppose each of the two $e_i$ signs occurs at least 256 times. Except for candidates whose actual bit words differ in at most **18 positions** from one of the two alternating words, imposing $3\nmid p(n-p)$ on the old points preserves the optimal added mass. This conclusion holds for every center $n$ in the stated model.

To see this, orient the candidate $z$ to positive sum $c$ and partition the actual positions by its signs. The larger group has more than 240 positions. If each $e_i$ color occurs at least ten times there, use that group. Otherwise the other group contains at least 247 positions of the deficient color. If it has fewer than ten of the remaining color then $e_i$ agrees with $z_i$ or $-z_i$ outside at most 18 places. This is exactly the stated alternating-bit exception, since the fixed sign mask cancels when comparing $e_i$ with the candidate signs.

On the unfiltered optimal law from Case I of [the stability proof](joint-criterion.md), condition on the other signs, including the anchor. The selected group is uniform at a specified sum. For the smaller candidate group its absolute sum is at most $\sqrt{k}+3$ where $k$ includes the anchor if present. For the larger group of actual size $N$ it is at most $h+\sqrt k+3$, with $h\le\sqrt{2N}$ and $k\le N+1$. Both bounds are below $0.2N$ for the selected group of size $N\ge240$. Within a slice, changing the color count $J$ by one changes $p$ by a nonzero residue modulo 3, since the two colors have opposite coefficients and the anchor is fixed. At least one residue avoids $0,n$. Apply the preceding construction separately under each conditioning. This proves the bound. It is a necessary location for a loss, with no assertion that every point there fails.

## 2. An exact classification on a critical layer

Suppose $3\mid n$, $h$ is even, $h\ge8$ and $c^2=3r-2$. These parameters occur infinitely often. Starting at $(h,c)=(8,14)$, replace them by $(2h+c,3h+2c)$. This preserves $c^2-3h^2=4$. The next pair is $(30,52)$. There are no intermediate cases, since the inverse $(2h-c,2c-3h)$ is positive and has smaller first coordinate for $h\ge 8$, and the next smaller positive even solution before 8 is 2.

Here $b$ is odd. Extend $e_i$ by $e_*=1$. Require at least 19 signs of each kind in this extended vector. Let $d$ be the smaller Hamming distance of the **extended** candidate $z$ to $e$ or $-e$. In particular, here the anchor counts. The following test is exact.

| Distance $d$ | Can one point repair the old band after the modulus-three filter? |
|---|---|
| $0,2,3,4$ | No |
| $1$ or $d\ge5$ | Yes, at mass $1/r$ |

The table tests the old set. If the candidate must also be a unit at 3, require $3\nmid r-2d$ separately. For any other fixed product of primes at least five, [stability](joint-criterion.md) shows the same classification eventually holds under the joint filter.

### Why four distances fail

Orient $z$ to sum $c$. Put $T=z\cdot y$. Any fair completion has $\mathbb E S^2=\mathbb E T^2=r$. The new point contributes $c^2$ and $r^2$. Thus the lower bound on its mass from $S^2$ and the upper bound from $T^2$ coincide at $1/r$. Equality forces $|S|=h$ and $T=0$ throughout the old part. Orient every old point so $S=h$. In particular the sign sums in the two groups of sizes
$$
 a=(r+c)/2,\qquad k=(r-c)/2
$$
are both $h/2$.

Replace $e$ by its negative if necessary so the mismatch set $I$ has size $d$. Put $X_i=z_i y_i$ and $W=\sum_{i\in I}X_i$. On old points $e\cdot y=T-2W=-2W$. Up to sign $p\equiv e\cdot y\bmod3$ by the anchor formula. Thus $3\nmid W$ is necessary and sufficient on the old part. Pairwise fairness and the atom of mass $1/r$ with all $X_i=1$ require
$$
 \mathbb E_{\rm old} X_i X_j=-1/(r-1)\quad(i\ne j),\qquad
 \mathbb E_{\rm old} W^2=\frac{d(r-d)}{r-1}. \tag{1}
$$
For $d=0$ every old word is excluded. For $d=2,4$ the surviving values have $W^2\ge4$ while (1) is strictly smaller. For $d=3$ the surviving values have $W^2=1$ while (1) is larger. For $d=1$ the filter removes nothing from the optimal construction.

### Positive cases

On the two groups the required fixed sums of the $X_i$ are $h/2,-h/2$. For $h\ge30$ both group sizes exceed 240 and their negative fractions are in $[0.4,0.6]$. If $d\ge19$, at least one group has at least ten mismatches and ten matches. Otherwise the minority within each group has at most nine positions. Either $d\le18$ or one sign of $e$ occurs at most 18 times, both excluded. In the independent uniform fillings of the two groups at their given sums, condition on the other group and use Section 1 to keep $W$ nonzero modulo 3. The uniform fillings have the required correlations in (1), since $4ak=(r-1)h^2$.

Suppose now $5\le d\le18$ and $h\ge30$. On the mismatches first choose an exchangeable sign law invariant under reversal, with $3\nmid W$ and second moment (1). Indeed the least allowed magnitude is 1 or 2, the largest at least $d-2$, and their squares bracket $d(r-d)/(r-1)$ for this range. Use a mixture of uniform layers. Its matrix $R=\mathbb E XX^\top$ on these positions has diagonal 1 and off-diagonal $-1/(r-1)$. Prescribe means $\mu_i=h/(r+c)$ on the plus group and $-h/(r-c)$ on the minus group. Tilt the law by the density $1+(R^{-1}\mu)\cdot X$. It has mean one, installs these means and preserves all second moments by reversal symmetry. It is positive because
$$
 R^{-1}=\frac{r-1}{r}\left(I+\frac{\mathbf1\mathbf1^\top}{r-d}\right),\qquad
 \|R^{-1}\mu\|_1\le\frac{d(r-1)}{r-d}\frac{h}{r-c}<1 .
$$
For the last inequality use $c\le2h$, $r\ge902$ and $d\le18$.

Complete each of the two groups uniformly to its required sum, independently given the mismatch signs. There is ample room since each group has size at least $(r-2h)/2>h/2+36$. The first and second moments on the mismatches equal those under the unrestricted uniform fillings. The conditional means of remaining signs are linear in the remaining sums. Pair expectations are quadratic, by the fixed-sum identity within a group and independence across groups. Thus the completions recover all required moments.

For $h=8$, $a=40$, $k=26$. The following finite check handles all remaining positive cases including small groups. Let $u,v$ count mismatches in the plus and minus groups. Write $i,j$ for the sums of $X$ over these two mismatch sets. They range from $-u,-v$ to $u,v$ respectively in steps of two. Retain exactly the states satisfying
$$
 |4-i|\le40-u,\qquad |-4-j|\le26-v,\qquad 3\nmid i+j .
$$
The data in [pell8.json](pell8.json) list zero-based indices in lexicographic order on these states and positive integer weights to normalize. The [verifier](check_lift.py) checks all 358 pairs $(u,v)$ in the claimed positive range. In each case
$$
 \mathbb E(i,j,i^2,ij,j^2)=
 (u/10,-2v/13,u(66-u)/65,-uv/65,v(66-v)/65).
$$
Filling each mismatch set uniformly and independently at those sums matches the unrestricted first and second moments. The same completion argument then applies, omitting any empty groups. Reorient the anchor last.

## 3. A certified 68-bit example

Here the candidate itself is a genuine prime pair. Use
$$
 n=315\cdot 2^{59}=181585136975578398720,
$$
$$
 p=24595658764878960469,\qquad q=156989478210699438251.
$$
Take $h=8$ and $b=65$. The word $x=(p-1)/2$ differs from $\sum_{i\text{ odd},\,i<65}2^i$ only in positions 8 and 25, numbered from zero. Choose the sign mask $\sigma_i=(-1)^{\mathrm{bit}_i(M)}$ with
$$
 M=x\mathbin{\rm xor}(2^{26}-1)=12297829382484218965 .
$$
This mask was chosen for the example. The candidate has 26 negative positions followed by 39 positive ones and a positive anchor. Its sum is 14. The extended $e$ has 24 negative signs, and $d=2$.

Any fair completion would put mass $1/66$ on this point and have $T=0$ on the old part. At the two mismatches, $X_8$ and $X_{25}$ must agree on the surviving old points since their sum cannot be zero modulo 3. They also agree at the candidate. This contradicts zero expected product. In particular **even the old subset consisting of genuine prime pairs at this center cannot be repaired by this one genuine candidate**. The small prime 3 itself cannot bypass the test since $3\mid n$ and $n-3>3$. If arbitrary old band points are permitted again, exactly half of the total mass of any solution must be on multiples of three. Indeed opposite mismatch signs occur with probability one half and are exactly the old points with $3\mid p$.

### The contrast at 5 and 7 can be checked at this very size

The conservative asymptotic condition is unnecessary for this example. Simultaneously imposing $5,7\nmid pq$ on old words, meaning $\gcd(pq,35)=1$, still allows the optimal mass $1/66$. In fact the old first label can be restricted to any one chosen invertible class modulo 35. Since $35\mid n$, its complement is then also a unit.

Start with the uniform two-group construction at the critical layer, before any residue restrictions. Condition on the entire minus group and the anchor. This leaves the 39 actual plus positions $26,\ldots,64$, with $K=17$ or 18 negatives. At fixed anchor the residue is a constant plus or minus a sum of the numbers $2^{i+1}\sigma_i$ at negative positions. Group the latter coefficients modulo 35, getting 12 classes with sizes $m_j$. Write $C_j$ for their negative counts.

For each $K$ and each of the 35 residues, [check_lift.py](check_lift.py) produces a positive law on count tuples of the correct residue. It checks the total count $K$ and the target moments
$$
 \mathbb E C_i=Km_i/39,\qquad
 \mathbb E C_i(C_j-\mathbf1_{i=j})=
 \frac{K(K-1)m_i(m_j-\mathbf1_{i=j})}{39\cdot38}.
$$
Entries involving the last group follow from the fixed total. Uniform conditional fillings reproduce every two-coordinate probability. The script uses a fixed pseudorandom sample to find candidate columns in each residue. The proof uses only the checked integer columns. For the matrix $A$ of moment columns including the constant and target vector $v$ scaled by $39\cdot38$, it verifies $AA^\top z=Dv$ with $D>0$, and $A^\top z>0$ entrywise. Normalize these weights. There is no statistical inference in this check.

### Checking primality

For each number $m$ the verifier lists a base $a$ and prime powers forming a divisor $F$ of $m-1$ with $F^2>m$. It checks each listed small prime by trial division, verifies $a^{m-1}\equiv1\bmod m$, and checks $\gcd(a^{(m-1)/l}-1,m)=1$ for every prime $l\mid F$. At every prime divisor of $m$ the multiplicative order of $a$ is therefore divisible by the full $l$-parts of $m-1$ for those primes. The divisor is at least $F+1$, proving primality.

Run **python -B check_lift.py** with [pell8.json](pell8.json) beside it, Python 3.10+, NumPy and assertions enabled. This is a theorem about a specifically filtered set and a specific addition. The complete row was never assumed to fail. The displayed decomposition itself shows the center has a prime pair.

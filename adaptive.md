# When the changed bits depend on the starting word

**Research draft · v1.10 · 22 December 2026.** [中文导读](zh-v110.md) · [Verifier](check_adaptive.py) · [Prime tuples](incidences.md) · [A sparse matching argument](sparse.md)

## 1. Three sharp finite problems

For an even $n$ put $b=\lfloor\log_2 n\rfloor-2$, $0\le x<2^b$, $p_x=2x+1$. We ask for a law on ordered pairs $(x,y)$ with
$$
 p_x,\ p_y,\ n-p_y\ \text{prime},\qquad \Omega(n-p_x)=3.
$$
Multiplicities count. A law of order $t$ means that **each word separately** has exactly uniform joint bits in every choice of at most $t$ positions. The dependence between words is free. Put $D=p_y-p_x$. Radius means the maximum $|D|$ on positive probability pairs.

**Theorem.** Suppose $3\nmid n$, $b\ge8$, and both words have order at least two. The lower bounds below hold even for a randomized transition depending on the entire input. In each row the same bound is attained at 4194310 for order two and at 67108870 for order three.

| Allowed changes from $x$ to $y$ | Least possible radius across the stated examples | Positive pairs at 4194310 | Positive pairs at 67108870 |
|---|---:|---:|---:|
| At most two bits | 6 | 1047 | 9493 |
| At most two bits and $\lvert D\rvert\ne2$ | 10 | 1349 | 11774 |
| Exactly two bits | 12 | 505 | 4678 |

In the third row the possibility of $|D|=2$ is left open in the lower bound. Our example uses only 6 and 12 in absolute value. The result does not require every center to admit a law.

Throughout let $s\in\{1,-1\}$ represent $n\bmod3$, $\epsilon_i=(-1)^{x_i}$, $z_i=s(-1)^i\epsilon_i$. Call a move exceptional if $p_x=3$ or $p_y=3$. Since the constant and the $b$ bit signs are orthonormal in either law, every atom of either marginal has mass at most $1/(b+1)$ by taking the largest eigenvalue of its contribution to their second moment matrix.

On ordinary moves $p_y\equiv n-p_y\equiv-s\bmod3$, and $p_x\not\equiv0$. Thus $D\not\equiv-s\bmod3$. If the changed set is $J$ then
$$
 D=2s\sum_{i\in J}(-2)^i z_i,\qquad
 \sum_{i\in J} z_i\not\equiv1\bmod3. \tag{1}
$$
In particular a one-bit move always flips a negative $z_i$ to a positive one, except possibly on exceptional moves. Since $x=y$ is impossible and $\sum_i z_i$ has the same mean before and after, one-bit-only transport would need at least half the mass on exceptional moves. This contradicts $2/(b+1)<1/2$.

## 2. Short certificates for the three radius bounds

If the highest changed index is $j$, changing at most two bits gives $|D|\ge2^j$. For a purported smaller radius the even upper limits are therefore 4, 8 and 10, and the changes lie inside $r=3,4,4$ low bits respectively.

Write $u,v$ for the low $r$-bit integers of $x,y$. If $s=-1$ complement both low words, replacing $u,v$ by $2^r-1-u,2^r-1-v$. The ordinary restriction now reads $2(v-u)\not\equiv2\bmod3$ in every case. Let $a_i(u)=(-1)^{u_i}$. For vectors $l,q$ use the test
$$
 F(u,v)=\sum_i l_i(a_i(u)-a_i(v))
       +\sum_{i<j}q_{ij}(a_i(u)a_j(u)+a_i(v)a_j(v)).
$$
The pair indices are in lexicographic order from bit zero. Every such test has expectation zero. Direct substitution gives the following bounds, checked without optimization in the [verifier](check_adaptive.py).

| Excluded radius | $l$ | $q$ | Ordinary cases | Ordinary minimum | Minimum at $u=1$ | Minimum at $v=1$ |
|---:|---|---|---:|---:|---:|---:|
| 4 | −1,1,2 | −3,0,0 | 12 | 2 | 2 | −2 |
| 8 | −2,2,−2,−4 | 1,−1,0,−6,0,0 | 40 | 2 | −6 | −2 |
| 10 | 2,−2,2,0 | 1,−2,0,2,0,0 | 32 | 2 | −10 | 4 |

In computing the two rightmost columns impose distance and flip restrictions only. For $u=2^r-2$ or $v=2^r-2$ the two bounds exchange places by $(u,v)\mapsto(2^r-1-v,2^r-1-u)$. Only the actual words $x=1$ or $y=1$ need these exceptional estimates. Starting at 2, the expected losses are at most $4/(b+1),12/(b+1),12/(b+1)$ respectively, leaving a strictly positive mean. This proves the lower bounds.

## 3. Explicit transitions

For radius 6 take $(i,j)=(0,1)$. For radius 10 take $(i,j)=(2,0)$. In both cases **always flip $i$ and flip $j$ exactly when $z_i=1$**. This is a bijection with unchanged other bits. It gives
$$
 \epsilon'_i=-\epsilon_i,\qquad
 \epsilon'_j=-s(-1)^i\epsilon_i\epsilon_j .
$$
When $s=1$, the possible steps at radius 6 are $-2,6$ with probabilities $3/4,1/4$. At radius 10 they are $-8,6,10$ with probabilities $1/2,1/4,1/4$. Negate the steps for $s=-1$.

Here is exactly what these rules cost in moments. Write $\chi_A=\prod_{u\in A}\epsilon_u$. If the source has order $t$, the output has order $t$ **if and only if**
$$
 \mathbb E\chi_{\{i,j\}\cup A}=0
 \quad\text{for all } A\subseteq[b]\setminus\{i,j\},\quad |A|=t-1, \tag{2}
$$
where $[b]$ denotes the $b$ positions starting at zero. Indeed products involving neither selected bit or just $i$ do not increase degree. Using both cancels $\epsilon_i$. Using $j$ alone among the two raises the degree by one. Only the top input constraints in (2) are extra. In particular **full order $t+1$ is unnecessary**. For the 24-bit order-three case this adds 231 conditions instead of checking all 10626 quartics.

For radius 12 swap positions 0 and 2, and positions 1 and 3. Restrict to odd parity of the four low bits. On this support exactly one of the two swaps changes its two bits. The signed movement is $\pm6$ or $\pm12$. Each low odd pattern has probability $1/8$ by pairwise fairness, since the product of all four signs is fixed at $-1$ and each triple is a signed singleton. The four steps therefore have equal probability. As a coordinate permutation the rule preserves every order. The odd parity constraint prevents order four on this restricted support.

## 4. Certification of the positive laws

Run Python 3.10+ with NumPy and assertions enabled.

    python -B check_adaptive.py --small --integer
    python -B check_adaptive.py --integer

The second command includes the larger example. The optional integer pass is slower. The script sieves odd primes and checks the starting complement by trial removal of its first two factors with multiplicity and a prime test on the remainder. The counts in Section 1 concern all surviving words for the indicated maps, with the odd-pattern restriction in the third row.

Let $V$ have columns indexed by surviving words. Its rows start with the constant and include the source characters and (2). In the radius-12 case reduce duplicates using the fixed low product. The script verifies every required pullback against the retained rows by comparing the entire low truth table together with the unchanged high part. The matrix has 229, 229, 208 rows respectively in the smaller example, and 2556, 2556, 2258 in the larger.

For $m$ columns put $G=VV^\top$. Floating point iterations propose an integer vector $W$ and an integer approximate inverse $T$ at scales $S=2^{32}$ and $H=2^{31}$ respectively. The integer certificate checks
$$
 \rho=\|GT-HI\|_{1\to1}<H,\quad
 (\min W)(H-\rho)>\|T\|_{1\to1}\|VW-mSe_0\|_1.
$$
Indeed $\|G^{-1}\|_{1\to1}\le\|T\|_{1\to1}/(H-\rho)$ by the Neumann series. The rational vector
$$
 W-V^\top G^{-1}(VW-mSe_0)
$$
is strictly positive and solves the exact equations. Divide by $mS$ for probabilities. The fast products use binary64 with absolute integer dot-product bounds below $2^{53}$. The option --integer additionally recomputes both matrix products by signed 64-bit integer arithmetic. The code checks the accumulation bounds. This verifies existence of exact rational weights, without asserting that the floating proposal itself solves the equations.

## 5. What happens at higher orders?

Here is a general sharp statement in the **bit and residue model**. It describes a necessary condition on genuine transfers and has a matching construction for the bit constraints alone. It does not assert primality of the constructed numbers.

Take exactly two changes per move, $t\ge2$, and put
$$
 r=2\lfloor t/2\rfloor+2.
$$
Assume $3\nmid n$ and either there are no exceptional moves or $b\ge2^r$. Then at least $r$ different positions must be used in total and the radius is at least $3\cdot2^{r-2}$.

To prove this, an ordinary double change cannot flip two negative $z$ signs by (1). Since the mean sum of signs is unchanged, double positives and double negatives have the same probability. Thus the total probability of flipping two equal signs is zero without exceptions, and otherwise at most $4/(b+1)$. On any given $r-1$ coordinates, the probability that the signs are all equal is $2^{2-r}$. Their equality indicator is the sum of the all-plus and all-minus indicators, so only even degrees through $r-2\le t$ occur. This exceeds the possible equal-flip probability. This already rules out using only $r-1$ positions. If $b<r-1$ and there are no exceptions, use all $b$ bits instead, whose equality event likewise has positive probability.

An opposite-sign flip at highest index $h\ge r-1$ has size at least $2(2^h-2^{h-2})$, since among smaller powers with the same alternating sign the largest has index $h-2$. At a smaller radius all opposite changes would be confined to the lowest $r-1$ positions, again impossible by the equality event.

For the matching abstract construction take the low $r$ signs uniformly with an odd number of negatives and the others independently fair. This has order $r-1$. Pair indices $r-1,r-3$ together and partition the rest into pairs arbitrarily. In a fixed ordering, **swap the signs in the first pair that differs**. Such a pair exists by odd parity. The differing pair stays first on reversing the move, so this is an involution preserving the law. Each move flips exactly two opposite signs and has magnitude at most $3\cdot2^{r-2}$, by the choice of the top pair and the bound for all smaller indices. It preserves the residue of the first summand modulo 3.

Even simultaneous local nondivisibility by any fixed finite set of odd primes can be included for all sufficiently large $b$. For each low pattern the displacement $D$ is fixed. At each such prime avoid the residues $0,-D,n,n-D$ for $p_x$ to keep both summands before and after coprime to that prime. At primes at least five there are at most four restrictions, and at 3 only two since $3\mid D$. Choose one admissible class by the Chinese remainder theorem. The high word must lie in a single class of a fixed odd modulus $W$, since its coefficient in $p_x$ is a power of two.

Any such high-word class supports order $t$ for large high width $h$. Indeed by additive character expansion, each nonconstant Walsh sum through degree $2t$ over the class is $O_{W,t}(1)$. For a nonzero frequency $a/W$ the full product of $1+e^{2\pi i 2^j a/W}$ telescopes to a bounded geometric sum, and replacement by minus at selected positions costs bounded factors since the modulus is odd. At frequency zero the nonconstant sum is zero. The normalized moment matrix through degree $t$ then differs from the identity in column-sum norm by $O_{W,t}(h^t 2^{-h})$. As in [the inverse test](liouville.md), multiplication by $v^\top G^{-1}e_0$ for the character vector $v$ sets the moments exactly with positive probabilities. Choose the high law separately conditional on each low pattern. Both full words retain order $t$. This only handles finitely many divisibility constraints. It does not impose exactly three factors on the starting complement.

## 6. Why input-dependent weighting matters

Fix $t\ge2$. Suppose a deterministic map on the entire $b$-cube sends **every** order-$t$ law to another such law, and has maximum integer displacement $o(2^b)$ on the entire cube as $b$ grows. For all sufficiently large $b$ it is a signed coordinate permutation. No invertibility assumption is needed.

For each output character through degree $t$, its pullback has degree at most $t$ and mean zero if nonconstant. Indeed the uniform law and its perturbations by $\pm\chi_A/2$ in the density for $|A|>t$ are all order-$t$ laws. This kills every higher coefficient of the pullback. Each of the top $2t-1$ bits changes only within $o(2^b)$ words, by counting near the boundaries of its constant intervals. The difference of the output and input signs has degree at most $t$. A nonzero polynomial of that degree has support at least a $2^{-t}$ fraction, by restricting all variables outside a maximal monomial and using its surviving coefficient. So these top bits are fixed.

If another output bit had a nonzero monomial of degree at least two, choose $t-1$ fixed top bits disjoint from it. Multiplying by those bits sends that monomial to degree greater than $t$, with no cancellation since symmetric difference is injective. This contradicts the pullback property. Thus each output bit is mean-zero linear, and squaring it shows that it is a signed single input bit. Distinct outputs use distinct inputs by pairwise fairness. This proves the assertion.

For related work on permutation symmetries of orthogonal array constraints see [Arquette and Bulutoglu](https://arxiv.org/abs/2104.11006). The argument here concerns maps of small displacement on the whole cube. The new short conditional rules instead explicitly enforce the additional moments in (2) on a chosen law.

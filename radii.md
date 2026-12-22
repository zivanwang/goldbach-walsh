# Exact distances at ten obstructed centers

**Finite research note · v1.4 · 22 December 2026.** Human-directed work with OpenAI Codex. Unrefereed. [中文导读](zh-v14.md) · [The general displacement result](symmetric.md)

We ask how close genuine pairs must be to defeat **every strict separator of the original row**. Each of the ten rows below is obstructed at the indicated order. These examples were deliberately selected, including cases that test an apparent threshold of 12. They are not an unbiased sample.

## 1. Two different radius tests

For the indicated even center $n$, set $b=\lfloor\log_2 n\rfloor-2$. For each odd prime $p<2^{b+1}$ let $q=n-p$ and $x=(p-1)/2$. The bit width and first-prime range stay fixed at the center even if a shifted target lies across a power of two.

* $A$ contains the words with $q$ prime.
* $B_r$ contains the words with $2\le\Omega(q)\le4$ for which **some** positive even $h\le r$ makes both $q-h$ and $q+h$ prime. The number of prime factors $\Omega$ includes repeats. Every point is counted once, using its least such $h$ for the cutoff. Here $n^{33/400}<3$, so the extra roughness test in [the general note](symmetric.md) holds automatically.

The combined radius is the smallest $r$ for which $A\cup B_r$ admits a probability law with every nonconstant Walsh moment through order $t$ zero. The secondary radius requires such a law on $B_r$ alone. Equivalently any $t$ or fewer bits of the word must be jointly uniform. In these finite tests the distance may depend on the word. In the general theorem we fix a single $h$ for an entire law.

| Center | Order | Original words | Combined radius | Combined size at threshold | Secondary radius | Secondary size at threshold |
|---:|---:|---:|---:|---:|---:|---:|
| 16,384 | 2 | 151 | 4 | 235 | 10 | 204 |
| 24,476 | 2 | 140 | 4 | 209 | 12 | 201 |
| 131,072 | 3 | 749 | 6 | 1,190 | 16 | 1,160 |
| 262,144 | 3 | 1,314 | 2 | 1,461 | 12 | 1,493 |
| 262,156 | 3 | 1,319 | 2 | 1,516 | 14 | 1,731 |
| 263,372 | 3 | 1,276 | 2 | 1,536 | 12 | 1,664 |
| 263,374 | 3 | 1,332 | 2 | 1,496 | 12 | 1,563 |
| 268,882 | 3 | 1,322 | 2 | 1,685 | 12 | 1,645 |
| 268,904 | 3 | 1,306 | 2 | 1,491 | 12 | 1,482 |
| 268,934 | 3 | 1,367 | 2 | 1,550 | 12 | 1,575 |

Seven of the secondary radii are 12. Both smaller and larger thresholds occur. None of the ten tests concerns an order-two counterexample at or above $2^{20}$.

## 2. Why the combined threshold detects every separator

Let $f$ be a real polynomial in the bit signs, of degree at most $t$, with uniform cube mean zero and $f>0$ on $A$. At the combined threshold there is a **strictly positive** law on all of $A\cup B_r$. The expectation of $f$ under it is zero by the moment equations. Since $A$ is nonempty, at least one point of $B_r$ has $f<0$. Conversely, below the threshold our strict separator is positive on the entire union, so such a conclusion would fail. This proves sharpness even for this formulation using signs only.

In particular at 268,904 every such cubic or lower-degree witness is negative on at least one of 185 extra words. For that same $p$, both $268902-p$ and $268906-p$ are prime. The central $268904-p$ is composite. The witness may determine which word works. There is no assertion that one word works for every witness, or that these 185 extra words by themselves can satisfy the order-three system.

**A concrete example.** The [original integer cubic](separators.json) at 268,904 has values from 1 to 2,245 on the original 1,306 words. It is negative on **105 of the 185** added words at distance 2. Its minimum there is $-2243$, attained at the word $x=63566$ corresponding to $p=127133$. Indeed,

$
 \begin{aligned}
 268902 &=127133+141769,\\
 268904 &=127133+141771,\\
 268906 &=127133+141773.
 \end{aligned}
$

Both outer second summands are prime. The center is $141771=3\cdot7\cdot43\cdot157$. The count of 105 is specific to the old polynomial. The positivity argument above applies to every separator.

## 3. Reproduction

~~~sh
python -B check_symmetric.py
~~~

Run with Python 3.10+, NumPy and assertions enabled. [check_symmetric.py](check_symmetric.py) enumerates primes and composite factor counts by trial division. Each case in [symmetric.json](symmetric.json) contains two integer separators. The rows are ordered by increasing positive degree then lexicographic position tuple, with bit zero the low bit of $x$ and sign $(-1)^{\mathrm{bit}}$. Integer evaluation must be strictly positive at every word just below each reported threshold. Nested supports then rule out all smaller radii.

At the threshold the program checks the [integer residual inequalities](isolation.md) implemented in [check_subsets.py](check_subsets.py) for the full character matrix including the constant. They prove a strictly positive exact law. Floating-point linear algebra only suggests integers. This proves the 20 finite thresholds independently of the asymptotic argument.

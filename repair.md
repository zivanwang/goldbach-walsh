# How much composite mass repairs a failed row?

**Research note · v1.3 · 22 December 2026.** Human-directed work with OpenAI Codex. Unrefereed. [中文导读](zh-v13.md) · [Asymptotic theorem](sieve.md) · [Earlier sharp moment errors](extrema.md)

For either target below, keep every prime $3\le p<2^{b+1}$ with $b=\lfloor\log_2 n\rfloor-2$. Set $q=n-p$ and $x=(p-1)/2$. For cap $k$ allow $q$ if $\Omega(q)\le k$, where prime factors are counted with multiplicity. No cap allows every such $p$. Here $n^{33/400}<3$ and $q$ is odd, so the extra roughness restriction of the asymptotic theorem would be automatic. We allow zero weights.

The question is the smallest possible probability of a composite $q$ subject to **exact** joint uniformity on any $t$ bits. It differs from minimizing the largest moment error on genuine pairs alone.

| $n$ | $t$ | Cap | Available words | Minimum composite probability | Used genuine pairs | Used composite pairs |
|---:|---:|:---|---:|---:|---:|---:|
| 24,476 | 2 | 2 | 469 | 2.1742428583% | 73 | 6 |
| 24,476 | 2 | 4 | 940 | 2.0197904125% | 74 | 5 |
| 24,476 | 2 | None | 1,027 | 2.0197904125% | 74 | 5 |
| 268,904 | 3 | 2 | 4,807 | 1.3298468333% | 671 | 26 |
| 268,904 | 3 | 4 | 10,812 | 1.2301540683% | 672 | 25 |
| 268,904 | 3 | None | 12,250 | 1.2136797122% | 673 | 24 |

The numbers of used pairs refer to the unique **mass-minimizing** laws. We have not minimized the number of additional pairs. The displayed percentages are rounded. For 24,476 the last two laws coincide exactly, even as distributions on the first prime. Only three semiprimes and two products of three prime factors are used alongside genuine pairs. In the unrestricted 268,904 optimum, the 24 composite second summands split into 9, 4, 8, 1, 2 with respectively 2, 3, 4, 5, 6 prime factors.

### Certificates

Let $V$ list the constant Walsh row first, then all nonconstant Walsh characters through degree $t$ in increasing degree and lexicographic subset order. Signs are $(-1)^{\mathrm{bit}_i(x)}$, low bit first. Columns are in increasing $p$ among the allowed words, numbered from zero. Let $c_j=1$ for a composite $q$ and 0 otherwise. The constraints are $Vv=e_0$ and $v\ge0$, where $e_0$ is the first unit vector.

For each case [repairs.json](repairs.json) gives a set $J$ of columns, positive scales $h,d$ named **ws** and **zs**, and the exact fraction under **ratio**. Put $M=V[:,J]$. The checker proves $M$ is square and invertible and recovers integer vectors $w,z$ satisfying

$$
 Mw=h e_0,\qquad w>0,\qquad M^\top z=d c_J,\qquad
 (V^\top z)_j<d c_j\quad(j\notin J).
$$

The candidate is $w/h$ on $J$ and zero outside. Every feasible $v$ has $c^\top v\ge z^\top Vv/d=z_0/d$. The candidate attains equality. Strict inequalities exclude all other columns from any optimum, and invertibility gives uniqueness. This proves both an attainable upper bound and the lower bound against **every** choice of probabilities.

Run with Python 3.10+, NumPy and assertions enabled.

~~~sh
python -B check_repair.py
python -B check_margins.py
~~~

[check_repair.py](check_repair.py) builds the supports by trial division, uses the [integer solver checks](check_extrema.py) described in [the v1.2 note](extrema.md), and verifies the full inequalities with arbitrary-precision integers. Its **verify** function returns the exact minimum, a dictionary mapping first primes to rational probabilities, the integer dual vector and its scale. [check_margins.py](check_margins.py) checks just the explicit constants of the asymptotic argument by rational enclosures of logarithms. Neither script verifies the analytic theorems, the limiting argument or an effective starting point.

# Exact bit independence on Goldbach pairs

[Read the research note](https://goldbach-walsh-notes.sweet-egret-1192.chatgpt.site/proof.html) · [PDF](goldbach-pairs-v1.pdf) · [Interactive example](https://goldbach-walsh-notes.sweet-egret-1192.chatgpt.site/) · [中文导读及新结果](zh-v115.md)

**Unrefereed research, version 1.15, 23 December 2026.** This project was directed by a human and developed with OpenAI Codex, which produced the derivation, text, implementation and checks. Independent verification is welcome. We make no priority claim. The binary Goldbach conjecture remains open.

## Update · v1.15 · Interacting residue tests

[中文导读](zh-v115.md) · [Joint criterion and stability](joint-criterion.md) · [Alternating bits and a 68-bit example](alternating.md) · [The complete 10-bit window](wheel10.md) · [Download v1.15](https://github.com/zivanwang/goldbach-walsh/archive/refs/tags/v1.15.zip)

For the single-point band problem, a fixed squarefree odd product $D$ eventually gives the same minimum added mass as $\gcd(D,3)$. A separate classification on a critical layer locates losses at four distances from an alternating sign vector. The 68-bit example uses a certified prime pair and a deliberately chosen old band.

On the full 10-bit window, 400 of 2,048 genuine prime rows admit exact pairwise uniformity. With all larger proper-divisor tests in place, 301 centers first fail when 3, 5 and 7 are all tested. Among the 1,365 centers coprime to 3, only 7,840 passes. Its 23 extreme laws are given explicitly. These statements concern the distribution on the prescribed first labels. A failed moment test does not disprove Goldbach.

~~~sh
python -B check_window10.py
python -B check_joint.py
python -B check_lift.py
~~~

Use Python 3.10+ with NumPy and assertions enabled. Keep the source directory intact. No optimization package is needed.

## Update · v1.14 · When one extra point fails

[中文导读](zh-v114.md) · [Sharp single-point classification](single-band.md) · [The modulus-three obstruction](modulo-three.md) · [Two linked prime rows](neighbors84.md) · [Download v1.14](https://github.com/zivanwang/goldbach-walsh/archive/refs/tags/v1.14.zip)

For a family of minimally infeasible bands on $h^2+1$ bits, $h\ge3$, four-wise uniformity guarantees a useful point except when $3(h^2+2)$ is square. The exceptions require five-wise uniformity. At 26 bits the sharp probability at order five is $1/4284$.

On the deliberately filtered row at 570,570, the loss of exactly 21 potential single repairs across the entire cube is explained by removing multiples of three from the old band. Two of those candidates are genuine prime labels. Each fails alone and the pair succeeds. A second optimal construction uses three scaled prime pairs from 190,190, with composite summands after scaling. Separately, two disjoint populations at the center and at symmetric displacements admit identical moments through order four. The full center already admits fairness.

~~~sh
python -B check_band_transfer.py
python -B check_cross_row.py
python -B check_congruence.py
~~~

Use Python 3.10+ with assertions enabled. The last two scripts need NumPy. The last script includes all 131,072 words and the verification of the exact displacement radius 84. Keep check_graph.py from the same directory.

## Update · v1.13 · Can one extra point restore fairness?

[中文导读](zh-v113.md) · [All additions at 24,866](additions.md) · [Higher independence and a single repair](one-triple.md) · [The full 12-bit window](window12.md) · [Download v1.13](https://github.com/zivanwang/goldbach-walsh/archive/refs/tags/v1.13.zip)

At 24,866 exactly 435 of 891 fresh prime labels can individually restore pairwise uniformity on an enlarged support. The only other minimal successes are the pairs {5521, 6329} and {6203, 6329}. A general sufficient condition on an inverse matrix explains how higher independence can force the presence of a single useful point. In this example every three-wise uniform law on the allowed prime labels gives at least 15.30977% mass to useful points, with the sharp value certified.

Across all 8,192 even centers of this bit width the least radii for the combined symmetric test are 0, 2, 4 and 6 with counts 5,600, 2,175, 407 and 10. Displaced pairs can preserve the center in expectation. They do not give a prime complement there. These finite results are below the GN04 cutoff.

~~~sh
python -B check_additions.py
python -B check_probes.py
python -B check_window12.py
~~~

Use Python 3.10+ with assertions enabled. Keep the source directory intact. The last script requires NumPy. For a short check of the general criterion and two highlighted triples, use **python -B check_probes.py --quick**.

## Update · v1.12 · Every one of 78 equations matters

[中文导读](zh-v112.md) · [The full prime row at 24,866](facet.md) · [Trees, coloring and overlap](overlap.md) · [Restricted rows](bands.md) · [Download v1.12](https://github.com/zivanwang/goldbach-walsh/archive/refs/tags/v1.12.zip)

At 24,866 the 136 genuine prime words in the designated window admit a common law for every proper subset of the 78 singleton and pair-product equations, but no law for all 78. One integer inverse gives every single-omission law and the sharp error budget. The optimal maximum absolute moment error is $215858/425948528927$. This center lies below the GN04 cutoff.

The graph tests contrast a star obstruction at 460 with an exact chromatic threshold of four at 24,476. On a separate, deliberately filtered set at 570,570 all 153 equations become indispensable even though the unfiltered row admits exact fairness. The asymptotic extension to selected subsets depends on the earlier prime estimates.

~~~sh
python -B check_facet.py
python -B check_graph.py
python -B check_band.py
~~~

Use Python 3.10+ with assertions enabled. The first script is self-contained. The last two require NumPy. Keep the scripts and graph.json together.

## Update · v1.11 · Hidden parities and shorter moves

[中文导读](zh-v111.md) · [Finite counterexample, tails and a converse](parity-tails.md) · [The matching proof](subroot.md) · [Growing-degree estimates](digital-model.md) · [Download v1.11](https://github.com/zivanwang/goldbach-walsh/archive/refs/tags/v1.11.zip)

For 24,476 every partition of twelve bits admits a law on at most four genuine prime words that makes each block parity fair. Yet the full set of pairwise fairness requirements has a strict quadratic obstruction. The standalone checker verifies all 4,213,597 partitions, the quadratic and the observed-count tables.

~~~sh
python -B check_hidden.py
~~~

Use Python 3.10+ with assertions enabled. No third-party packages are needed for this check.

The research draft gives a sieve bound for extreme parity sums on individual rows and an inverse test using counts on observed positions. A separate analytic argument proposes exact growing-order fairness on most rows at a full dyadic scale. For fixed target order the new common matching changes at most $O(b^{1/4}(\log b)^{3/2})$ bits there. A short-window version gives $o(\sqrt b)$ using the earlier prefix estimate. The analytic claims need independent review and allow exceptional even centers.

## Update · v1.10 · Adaptive changes and a shared matching

[中文导读](zh-v110.md) · [Sharp finite moves](adaptive.md) · [A common matching, upper sieve and obstructions](sparse.md) · [Two-bit prime pairs and triples](incidences.md) · [Download v1.10](https://github.com/zivanwang/goldbach-walsh/archive/refs/tags/v1.10.zip)

At 67,108,870 a rule moving the first prime by −8, +6 or +10 converts three-factor complements to prime complements. All 11,774 eligible starting words can receive positive rational probabilities, with exact three-bit fairness at both ends. The radius 10 is minimal under the restrictions of at most two changed bits and no move of size 2. Two related optima are 6 and 12.

For many sets on a binary cube we prove a common matching result with a sharp square-root bound on the number of changed bits under a prefix probability bound. An application to almost all even centers in short intervals relies on the prefix estimate in the v1.9 draft, including information about the prime-pair layer itself. The analytic steps need independent review.

~~~sh
python -B check_adaptive.py --small --integer
python -B check_adaptive.py --integer
~~~

Use Python 3.10+ with NumPy and assertions enabled. The second command covers all six finite examples. Omit the integer option for a faster pass.

## Update · v1.9 · From three prime factors to one

[中文导读](zh-v19.md) · [Fixed flips and negative regions](transport.md) · [Finite checks](transport-data.md) · [Signed permutations in short windows](permutations.md) · [Download v1.9](https://github.com/zivanwang/goldbach-walsh/archive/refs/tags/v1.9.zip)

At 4,194,308, flipping the bottom three bits of the first prime after removing its final 1 transports an exactly pairwise fair law on 490 words with three-factor complements to a law on genuine prime pairs. Both the number of flips and the maximum movement of 14 are optimal among fixed bit masks. An unbounded family using that same short rule would imply infinitely many twin primes. The more flexible asymptotic argument uses coordinate permutations, allows exceptional centers and needs independent review.

At 24,476 the entire three-factor layer succeeds at order two and the prime-pair layer fails. We certify all 49,455 two-addition verdicts and a lower bound of 24 three-factor words in every strictly separating quadratic's negative set.

~~~sh
python -B check_bridges.py 4194308 --draw 6
python -B check_bridges.py
python -B check_holes.py
~~~

The programs require Python 3.10+ and NumPy with assertions enabled. They check the finite claims independently of the asymptotic argument.

## Update · v1.8 · Factor-count parity and low-order bits

[中文导读](zh-v18.md) · [Finite certificates](switch-tests.md) · [Exact sampler](sample_switch.py) · [Download v1.8](https://github.com/zivanwang/goldbach-walsh/archive/refs/tags/v1.8.zip)

At 24,476 each Liouville sign of the complement permits an exactly pairwise fair law on the bits of the first prime. Restricting to prime complements alone destroys feasibility. For two other centers, 268,904 and 1,048,576, one can independently choose either one or two prime factors on each side of the same equation and still obtain the same fair two-bit observations. The sampler solves and verifies the integer weight equations for all four classes.

The research drafts address [an inverse implication and short neighborhoods](liouville.md), [prescribing a factor with a fixed-center relaxation](fixed.md), [four parity patterns in one or two equations](flips.md), [a linear-phase estimate](fourier.md) and [polynomial thresholds on all the bits](thresholds.md). These arguments need independent review. The inverse observation in [the earlier distribution note](dense.md) now displays the full denominator from the preceding count.

~~~sh
python -B check_switches.py
python -B sample_switch.py 268904 8 --seed 7
python -B sample_switch.py 1048576 8 --seed 7
~~~

Use Python 3.10+ with NumPy and assertions enabled. The programs check finite statements.

## Update · v1.7 · A prime and a two-factor allowance

[Main argument](chen.md) · [Restricted distribution estimates](dense.md) · [Reverse implication and finite cases](parity.md) · [中文导读](zh-v17.md) · [Download v1.7](https://github.com/zivanwang/goldbach-walsh/archive/refs/tags/v1.7.zip)

We propose an argument for simultaneous exact bit laws at all sufficiently large even centers when the second summand can also be a product of two distinct primes with size restrictions. In this setting, failure on the true primes would imply a strong preference for composite complements under a bounded-degree square weight. The analytic argument, including the use of restricted sieve remainders, needs independent review.

At 24,476 exactly two extra words are necessary and sufficient for order two. At 19,898 and 20,432 both the true and extended support sizes agree, yet the true order-two verdicts differ. These finite results use integer certificates and do not depend on the asymptotic argument.

~~~sh
python -B check_chen_constants.py
python -B check_two_repairs.py
python -B check_prime_share.py
~~~

Use Python 3.10+ with assertions enabled. Only the third command requires NumPy. These tests check constants and finite examples.

## Update · v1.6 · Dense neighbors and an empty negative region

[Count identities](panels.md) · [Block estimates](blocks.md) · [Precision and counterexamples](precision.md) · [中文导读](zh-v16.md) · [Download v1.6](https://github.com/zivanwang/goldbach-walsh/archive/refs/tags/v1.6.zip)

Four grouped counts can detect a central hit. Three groups with positive reference counts recover exact totals. At 268,904 a fixed cubic's negative region contains 209,324 within-panel off-center records but no central hit. At 1,048,576 two arrays of 4,048 integers certify positive rational weights on all 4,239 central pairs for exact order two.

The analytic note gives an argument for simultaneous entry of both prime lists into low-degree negative regions for every sufficiently large center. It uses a local estimate of Matomäki, Radziwiłł and Tao. Even dense tables allow equality in the product test. The general argument awaits independent review.

~~~sh
python -B check_panels.py
python -B check_summaries.py --summary-only
python -B check_summaries.py
~~~

Use Python 3.10+, NumPy and assertions enabled. The full mode regenerates the [archived totals](summaries.json) from off-center records.

## Update · v1.5 · What the neighboring rows determine

[Exact reconstruction](diagonal.md) · [Coverage scales and stability](scales.md) · [中文导读](zh-v15.md) · [Download v1.5](https://github.com/zivanwang/goldbach-walsh/archive/refs/tags/v1.5.zip)

Hide the center and reveal a band of neighboring prime-pair records. At 1,048,576 the four shifts $\pm2,\pm4$ force 501 genuine central words, enough for exact order two. At 268,904 radius 26 forces order-three failure, although identifying the whole list needs radius 48. Ten finite tests establish sharp radii in the Boolean observation model.

A separate argument studies recovery of a fixed fraction at typical centers. Allowing unequal distances on opposite sides gives a logarithmic scale, compared with a squared logarithm for equal distances. The bounds reuse the previous window argument and need independent review. Reconstruction alone cannot prove that every target has a representation.

~~~sh
python -B check_diagonal.py
python -B check_scales.py
~~~

Run with Python 3.10+, NumPy and assertions enabled. The scripts check the finite examples and simulations.

## Update · v1.4 · Can a negative region avoid both neighbors?

[Common first prime](symmetric.md) · [Short windows](windows.md) · [Ten finite cases](radii.md) · [中文导读](zh-v14.md) · [Download v1.4](https://github.com/zivanwang/goldbach-walsh/archive/refs/tags/v1.4.zip)

At 268,904, **every** cubic separator is negative at some first prime that works simultaneously for 268,902 and 268,906. The original cubic takes value $-2243$ at $p=127133$. We certify 20 exact radius thresholds at ten deliberately chosen centers.

The general drafts study true prime pairs in short windows and how to use one common first prime at several nonzero shifts. The latter argument uses a recent quantitative Gowers uniformity preprint. Both need independent review. They leave the unshifted center open.

~~~sh
python -B check_symmetric.py
~~~

The verifier uses Python 3.10+ and NumPy with assertions enabled. It checks the finite results only.

## Update · v1.3 · Every sufficiently large even target with one relaxation

[Prime plus almost prime](sieve.md) · [The transfer argument](transfer.md) · [Exact repair costs](repair.md) · [中文导读](zh-v13.md) · [Download v1.3](https://github.com/zivanwang/goldbach-walsh/archive/refs/tags/v1.3.zip)

For each fixed $t$ we give an argument for exact joint uniformity on every $t$ bits at **every sufficiently large even target**, keeping the first summand prime and allowing at most four prime factors in the second. We require each such factor to be at least $n^{33/400}$. Positive rational weights can have largest-to-smallest ratio below three, even after arbitrary deletions of a small fixed fraction. The proof has no effective threshold and allows composite second summands. It needs independent review.

A separate result transfers two-sided comparisons on polynomial squares to positive-part tests on Boolean cubes. The finite study asks how little composite probability suffices at two genuinely obstructed targets. At 268,904 the exact minimum is about 1.32985% if only semiprimes may be added.

~~~sh
python -B check_margins.py
python -B check_repair.py
~~~

The first test checks numerical constants using rational arithmetic. The second checks six optimal distributions and their lower bounds with NumPy and Python integers. These tests do not verify the asymptotic proof.

## Update · v1.2 · When every equation matters

[Constructions and classification](critical.md) · [Exact optima for prime pairs](extrema.md) · [中文导读](zh-v12.md) · [Download v1.2](https://github.com/zivanwang/goldbach-walsh/archive/refs/tags/v1.2.zip)

On 13 signs, keep the words with 4, 7 or 10 positive signs. **Any 376 of the 377 low-order Walsh moments can simultaneously vanish.** All 377 cannot. The optimal largest absolute moment is exactly $1/559$. We give an infinite cubic family, classify symmetric examples at order two, and transfer the obstruction to higher orders and to filtered prime-pair rows.

Six unfiltered 16-bit prime-pair rows exhibit a weaker conflict. Every 15-bit projection admits a three-wise uniform law, yet the full row fails. At 268,904 the optimal distribution is unique and uses 672 of 1,306 words. The checks recover its weights and a matching lower bound with exact integer arithmetic.

~~~sh
python -B check_critical.py
python -B check_quadratic.py
python -B check_extrema.py
python -B check_subsets.py
~~~

The first two checks use the Python 3.10+ standard library. The last two also require NumPy. Run from this source tree with assertions enabled.

## Update · v1.1 · Isolated failures and reverse implications

[Local failures and a density-one construction](isolation.md) · [Reverse implications and the face criterion](reverse.md) · [Integer separators](separators.json)

At 24,476 the full prime support fails pairwise uniformity while the eight even neighbors on each side admit it. At 268,904 it fails three-wise uniformity despite realizing **all 512,512 six-position assignments**. The latter integer passes the two-wise test. Neither contradicts the official order-two problem starting at $2^{20}$.

The notes also give a general face-hitting test for exact weights, a reverse route from singleton probes to bounds for quadratic sums, and a construction prescribing isolated failures after removing a relative-density-zero subset of the primes. The infinite construction changes the set of primes. The full-prime propagation question for sufficiently large integers remains open. These are local derivations, unrefereed and offered for checking.

Run from the repository root with NumPy installed.

```sh
python -B check_isolation.py
python -B check_reverse.py
```

The linked PDF, example site and standalone ZIP are the original **v1.0**. For the v1.1 additions use the files in this repository or [download the v1.1 source tree](https://github.com/zivanwang/goldbach-walsh/archive/refs/tags/v1.1.zip).

## The question

Write an even integer $n$ in $[X,2X)$, with $X=2^k$, as a sum of two primes $p+q$, where $3 \le p < X/2$. Can a small change to uniform sampling of these pairs make every fixed number of bits of $x=(p-1)/2$ jointly uniform?

The note gives an almost-all argument with a robustness guarantee. For fixed $t\ge 1$, $0<\varepsilon<1$ and $A>0$, at most $O_{A,t,\varepsilon}(X/\log^A X)$ even integers in a sufficiently large dyadic interval are excluded. In any other row one may delete an arbitrary fraction of up to

$$
\delta=\frac{\varepsilon^2}{16\cdot 9^t}
$$

of the pairs and still obtain exact $t$-wise uniformity. The positive rational weights on the retained pairs differ from uniform by a relative error below $\varepsilon$. The start of the asymptotic range is ineffective. The exceptional set may contain isolated rows.

## What to reuse

- **Page 2** gives a support-preserving reweighting lemma using low-degree moments and convex separation. It applies independently of any assumptions about primes.
- **Pages 3–5** combine an approximation from the circle method with cancellation of nonconstant Walsh characters. The [analytic input](https://terrytao.wordpress.com/2015/03/30/254a-notes-8-the-hardy-littlewood-circle-method-and-vinogradovs-theorem/) and related work are identified in the note.
- **Pages 6–7** show how three-wise uniformity at neighboring targets yields a count of strict pairs, a parity-bias identity, sparse witnesses for all parity patterns and a concentration estimate.
- **Page 8** gives a finite certificate that turns numerical candidates into exact rational existence proofs for individual rows.

## Reproduce the finite checks

Use Python 3.10 or later with NumPy installed. Leave assertions enabled.

```sh
python -B check_pairs.py
```

The script uses its own prime sieve and needs no network or API keys. Floating-point linear algebra proposes candidates. Integer inequalities, including range bounds on intermediate operations, certify the result. Five cases are checked, including $n=1048576$ at orders two and three. They do not verify the asymptotic statement or the deletion margin.

To run the interactive example locally, open [index.html](index.html) in a browser with its accompanying files in place. [proof.html](proof.html) contains the full proof as searchable text. The initial [download bundle](prime-pairs-v1.zip) includes checksums and a standalone copy of the site.

## 中文导读

把偶数拆成两枚素数，在规定范围内的所有拆法中调整抽样概率。我们研究能否让第一枚素数去掉最低位后的任意指定若干位，都像独立抛硬币那样公平。

研究笔记给出了允许例外的一般论证，独立阶数预先固定，权重接近等权，还可以任意删去一定比例的点。最容易复用的是第 2 页的凸分离引理和第 6 页的奇偶偏差等式。第 8 页给出有限验证的整数判据。论文仍需独立复核，尚未证明对所有偶数成立。

### [追加笔记 v1.15](zh-v115.md)

[模 3、5、7 什么时候会一起造成障碍？](zh-v115.md) 固定模数组合的大维度判据、交替符号串的临界距离、68 位真实素数对实例，以及 2,048 个偶数的完整检验。

### [追加笔记 v1.14](zh-v114.md)

[两个单独无效的素数，放在一起就够了](zh-v114.md)。三对来自 190,190 的素数对能精确解释 570,570 上一处模 3 障碍的代价。另有单点修复的一般分类、无穷多个需要五位公平的例外，以及半径 84 时中心与邻居的两批不相交起点。

### [追加笔记 v1.13](zh-v113.md)

[只借一个起点，够不够？](zh-v113.md) 24,866 有 435 种单点修复和两种最小配对。另有任意阶的充分判据、三位独立强制命中的精确概率、误差临界值及全部 8,192 个偶数的对称偏移实验。

### [追加笔记 v1.12](zh-v112.md)

[78 条公平条件为何缺一不可](zh-v112.md)。24,866 在规定范围内的全部 136 个起点构成一个完整例子。任意去掉一条就有精确解，全部一起无解。另有树形反例、图着色的精确界和大规模筛选实验。

### [追加笔记 v1.11](zh-v111.md)

[真实素数会藏起整组奇偶性吗](zh-v111.md)。穷举 24,476 的全部 421 万多种分组，每组奇偶性都能分别配平，却存在统一二阶独立的障碍。另有逐个偶数的计数检验、比平方根更短的翻位上界和增长阶数研究稿。

### [追加笔记 v1.10](zh-v110.md)

[按起点选位，怎样把三个素因子变成一个](zh-v110.md)。同一个偶数上有三种达到最短半径的规则，两端都能保持三位独立。另有通用匹配的平方根上界、对应的反例和对几乎所有偶数的条件性应用。

### [追加笔记 v1.9](zh-v19.md)

[从三个素因子到一个](zh-v19.md)。六个中心的固定翻位规则能把三因子分解变成双素数分解，并保持两位独立。另有负值区域的统一下界和短区间内的推广研究稿。

### [追加笔记 v1.8](zh-v18.md)

[素因子奇偶性和低阶二进制信息](zh-v18.md)。同一个偶数上可以独立选择两边的素因子奇偶性，仍让任意两位公平。另一个例子显示，即使两种奇偶性各自都能做到，真素数子集仍可能失败。附整数抽样程序和待复核的渐近论证。

### [追加笔记 v1.7](zh-v17.md)

[从四个素因子压到两个的证明稿](zh-v17.md)。反向推导把真实名单的失败和偏向合数搭档的数位权重联系起来。有限部分包括恰好需要两组新增位置的例子和八组真素数占比的严格界。

### [追加笔记 v1.6](zh-v16.md)

[四个数判断中心是否命中](zh-v16.md)。同一片负值区里，两个方向都有大量邻居配对，中心却可能一次都没有。另附一般推导、精度反例和可以只凭汇总数检查的二阶证书。

### [追加笔记 v1.5](zh-v15.md)

遮住中心整行，只看邻居的数据，判断数位独立可能比找齐名单容易得多。[中文说明](zh-v15.md)介绍十个最小判定半径、两种配对规则的距离差别和抗删除界。

### [追加笔记 v1.4](zh-v14.md)

中心失败时，同一枚第一素数能否在左右两侧同时给出真素数对？[中文说明](zh-v14.md)从 127,133 的具体例子出发，介绍十个样本的整数证书、对称位移和短区间内的结果。中心本身仍待解决。

### [追加笔记 v1.3](zh-v13.md)

保留第一枚素数，允许第二个加数有至多四个素因子，每个因子都有明确的下限。笔记给出针对每个充分大偶数的固定阶独立论证，并推导真素数对若失败会留下什么迹象。另有六组最低合数概率的精确证书。详见[中文说明](zh-v13.md)。

### [追加笔记 v1.2](zh-v12.md)

13 位的 377 条一至三阶等式，随便划掉一条都有解，全部保留就无解。我们给出一般构造和二阶对称情形的完整分类。在六个真实偶数上，任意遮住一位都能达到三位独立，但完整的 16 位无法同时满足。详见[中文说明与复算步骤](zh-v12.md)。

### [追加笔记 v1.1](zh.md)

[孤立失败与删减素数的构造](isolation.md)给出了两个真实偶数的严格证书。我们还证明，在允许删除相对密度为零的一批素数后，可以制造任意预先指定的有限阶数失败图案，并让两旁很长的区间全部通过。这说明整体密度和几乎处处结论不足以排除孤立例外。完整素数集上充分大的情形仍待解决。

[反向推导](reverse.md)给出从覆盖性推出精确配权的一般条件，以及从单目标探针计数推到矩阵条件和其他命题的证明。全部六位组合都能出现，仍可能无法实现三位独立。本文档为研究记录，尚未独立同行复核。

## Reuse and attribution

You may copy, redistribute and adapt this note and the accompanying code with attribution to *Exact bit independence on Goldbach pairs*, the version, and this repository. Please identify changes, preserve the scope of the claims and retain the AI provenance statement. References remain the work of their respective authors.

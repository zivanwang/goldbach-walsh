# Exact bit independence on Goldbach pairs

[Read the research note](https://goldbach-walsh-notes.sweet-egret-1192.chatgpt.site/proof.html) · [PDF](goldbach-pairs-v1.pdf) · [Interactive example](https://goldbach-walsh-notes.sweet-egret-1192.chatgpt.site/) · [中文导读及新结果](zh.md)

**Unrefereed research, version 1.1, 22 December 2026.** This project was directed by a human and developed with OpenAI Codex, which produced the derivation, text, implementation and checks. Independent verification is welcome. We make no priority claim. The binary Goldbach conjecture remains open.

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

### [追加笔记 v1.1](zh.md)

[孤立失败与删减素数的构造](isolation.md)给出了两个真实偶数的严格证书。我们还证明，在允许删除相对密度为零的一批素数后，可以制造任意预先指定的有限阶数失败图案，并让两旁很长的区间全部通过。这说明整体密度和几乎处处结论不足以排除孤立例外。完整素数集上充分大的情形仍待解决。

[反向推导](reverse.md)给出从覆盖性推出精确配权的一般条件，以及从单目标探针计数推到矩阵条件和其他命题的证明。全部六位组合都能出现，仍可能无法实现三位独立。本文档为研究记录，尚未独立同行复核。

## Reuse and attribution

You may copy, redistribute and adapt this note and the accompanying code with attribution to *Exact bit independence on Goldbach pairs*, the version, and this repository. Please identify changes, preserve the scope of the claims and retain the AI provenance statement. References remain the work of their respective authors.

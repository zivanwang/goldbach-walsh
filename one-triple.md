# From higher independence to a single useful point

**Research note · v1.13 · 22 December 2026.** Human-directed work developed with OpenAI Codex. Unrefereed. [中文导读](zh-v113.md) · [The exact repair sets](additions.md) · [The complete 12-bit window](window12.md)

A distribution on a second set of words can be useful even if we may retain only one point from it. We first give a sufficient condition that uses the old matrix alone. Then we compute sharp constants for the specific example. All statements refer to an enlarged support. None changes the status of a composite complement.

## 1. A sufficient condition in any dimension

Write $\chi_T(z)=\prod_{i\in T}z_i$ for signs $z_i\in\{-1,1\}$. On $b$ bits let $v$ list all nonconstant characters through degree $t$. Take a square invertible matrix $B$ whose columns are $v$ at selected old points. Put $BR=DI$ with $D>0$, let $r_a$ be the rows of $R$ and define

$$
 C^\top=\mathbf1^\top R,\quad F=C^\top v,\quad
 L=\|C\|_1,\quad
 \delta=\max_a\|C^\top-\lambda_a r_a\|_1
$$

for any fixed positive scalars $\lambda_a$. A point with $F<-\delta$ has $Rv<0$ componentwise. Assign it weight $D$ and the old basis weights $-Rv$. Normalization gives an exactly fair law through order $t$ with mass $D/(D-F)$ on the new point.

**Transfer criterion.** Suppose some index $J$ of $v$ has $M=|C_J|>\delta$. For every distribution $\mu$ uniform on every set of at most $t+|J|$ bits, its support contains a point with $F\le -M$. This point alone suffices, at new mass at most $D/(D+M)$. Moreover

$$
 \mu\{F<-\delta\}\ \ge\ \frac{M-\delta}{2(L-\delta)} .
$$

When the whole old set has $F>0$, as in our example, this point is necessarily outside it. No independence between the old and new sets is assumed.

**Proof.** Let $s$ be the sign of $C_J$ and $a=1-s\chi_J$. Then $0\le a\le2$, $\mathbb E_\mu a=1$ and

$$
 \mathbb E_\mu[aF]=-M.
$$

Indeed $\chi_J\chi_T=\chi_{J\triangle T}$, and only $T=J$ contributes a constant. Thus after weighting by $a$ the mean is $-M$, forcing a point at or below it. For the probability bound, $-a(F+\delta)$ is nonpositive outside the displayed event and at most $2(L-\delta)$ on it. Take expectations.

**Approximate version.** Suppose the absolute expectations of the nonconstant characters used in $a(F+\delta)$ are all at most $\epsilon$. Expanding the product gives constant $\delta-M$ and nonconstant coefficient norm at most $2L-M+\delta$ by the triangle inequality. Hence

$$
 \mu\{F<-\delta\}\ \ge\
 \frac{M-\delta-(2L-M+\delta)\epsilon}{2(L-\delta)}.
$$

Only a positive right hand side is informative. The resulting repaired law is still exact. The initial error concerns the distribution used to locate a point.

### Specialization to 24,866

Take the 78-column matrix from [the original note](facet.md), $t=2$, $J=\{1\}$ and $\lambda_a=L/\|r_a\|_1$. Exact arithmetic gives

$$
 L=30668294082744,\qquad
 M=776191542300,\qquad
 \delta=\frac{9390794004824910177}{24166861}<M.
$$

Thus every three-wise uniform law on the 12 bits, even with arbitrary allowed labels, supplies a single point of cost at most $431716/21561307891$. For this argument it suffices to have all first and second moments zero and just the 55 triples containing bit 1 zero. The probability bound for exact moments is over $0.0064$. With all relevant moment errors at most $0.006$ it remains strictly positive. This calculation uses only the old inverse. A direct scan finds 1,666 words with $F\le -M$, including 373 prime labels.

## 2. How much can one extra triple force?

For the remaining questions use the exact repair sets from [the classification](additions.md). In the prime experiment the allowed labels are all 1,027 odd primes below 8192 and the target set is $U$ of size 435. In the unrestricted experiment all 4,096 words are allowed and the target set is $S$ of size 1,967. Write $H$ for the appropriate target set. Minimize $\mu(H)$ over laws on the allowed labels. This is the chance that a point drawn from the second distribution is individually useful. It differs from the weight assigned to that point in a repaired law.

Requiring only first and second moments zero gives minimum **zero** in both experiments. For example, the old labels together with 5521 and 6329 admit such a law while avoiding the entire target set.

Now require **one** additional moment $\mathbb E_\mu\chi_T=0$ for a triple $T$. In the presence of the other equations this makes the eight patterns on $T$ equiprobable. Each choice of $T$ defines a separate minimization with its own law.

| Domain | Triples forcing positive mass | Unique strongest triple | Its sharp minimum |
|---|---:|---|---:|
| Primes | 195 of 220 | $(3,7,11)$ | $122011659786315/74164846549748384$ |
| All words | 88 of 220 | $(1,3,10)$ | $54525537430283/127669129145690704$ |

Bits are numbered from 0 at the low end of $(p-1)/2$. The strongest single tests force about 0.164514% and 0.042708% respectively. These conclusions use the full finite allowed sets. They improve the number of required triples for **existence** in this example.

## 3. All triples and the first possible escape

If one common law must satisfy all 220 triple equations as well, the smallest possible probability of drawing a useful point rises sharply. There is also a natural converse. On laws avoiding every useful point, how small can the largest absolute moment through order three be? Denote that minimum by $\eta$. The two columns below solve distinct optimization problems.

| Domain | Minimum $\mu(H)$ with exact moments | Minimum error $\eta$ when $\mu(H)=0$ |
|---|---:|---:|
| Primes | 0.15309774998677 | 0.03583702584445 |
| All words | 0.06263250696865 | 0.02200979041862 |

Numbers are rounded. The script prints exact fractions. At equality in the last column a distribution avoiding every single repair exists. With error strictly below the exact threshold it cannot exist. Error here is an absolute Walsh expectation, with no conversion to pattern probability or total variation.

## 4. Proof by matching integer certificates

Run **python -B check_probes.py** with Python 3.10+ and assertions enabled. Keep [check_probes.py](check_probes.py), [check_additions.py](check_additions.py), [check_facet.py](check_facet.py), [triples.json](triples.json), [order3.json](order3.json) and [robust3.json](robust3.json) together. The optional **--quick** verifies the inverse criterion and the two highlighted triples only. No optimization package is required. Numerical optimization was used to locate the bases. The following integer tests decide every claim.

**Exact moments.** Each candidate basis lists 80 labels for one extra triple, or 299 labels for all triples. In triples.json the lists follow lexicographic order of the 220 triples. Put the constant, the 78 old coordinates and the selected triples in a column $q(p)$. Form $Q$ with the basis columns and let $c$ indicate target membership there. Recover and check

$$
 Qw=D e_0,\quad w\ge0,\quad
 Q^\top y=E c,\quad
 q(p)^\top y\le E\mathbf1_H(p)
$$

with positive denominators $D,E$ and the last inequality over the entire allowed set. The primal law $w/D$ attains the lower bound $y_0/E$ obtained by averaging the inequality. This checks all 440 one-triple optima and both full optima, including feasibility.

**Error threshold.** The last table of certificates gives labels outside $H$ and signed indices of active moments. Index magnitudes run from 1 to 298 in order of degree and then lexicographically. With those signed moments as rows and those labels as columns, call the square matrix $A$. Recover $Aw=D\mathbf1$ and $A^\top y=E\mathbf1$ with nonnegative $w,y$. Check all 298 absolute unnormalized moments on $w$ are at most $D$. Check the signed combination with coefficients $y$ is at least $E$ on every allowed point outside $H$. Any law there has maximum absolute moment at least $E/\sum y$, and $w/\sum w$ attains the same value $D/\sum w$. This proves sharpness without relying on the tolerance of the numerical search.

# A complete 12-bit window

**Finite research note · v1.13 · 22 December 2026.** Human-directed work developed with OpenAI Codex. Unrefereed. [中文导读](zh-v113.md) · [The repair rule](additions.md) · [Earlier selected examples](radii.md)

For every even $n$ from 16384 through 32766 use the same 1,027 odd primes $p<8192$ and the twelve bits of $x=(p-1)/2$. Write $q=n-p$ and $A_n=\{p:q\text{ is prime}\}$ within this range. Fairness means all 12 single and 66 distinct pair-product sign moments vanish under **one** distribution. We report two experiments with different targets.

## 1. Supplying an extra point to the fixed row at 24,866

Keep the target $N=24866$ fixed. For every other center $m$ count how many of the 435 [individually useful prime labels](additions.md) occur in $A_m$.

* All 8,191 other centers supply at least 31 and at most 220 such labels. The minimum occurs exactly at 17012, 26966, 29156 and 29696.
* Counting each incident pair $(m,p)$ with $p\in A_m$ once gives $718414/1690776$, about 42.49%. This samples centers in proportion to row size. Repeated appearances of a first prime at different centers count separately.
* Exactly 692 centers supply at least one complete minimal pair in addition to single labels.

There is a sharp uniform bound on the cost. Sort the 435 singles by increasing optimal mass. **The first 52 suffice to meet every other row.** The worst row is uniquely $m=19256$. It supplies 5689 and needs

$$
 \frac{107929}{46658275710}\approx 2.3131802\cdot10^{-6}
$$

of total new mass, even if one may use its entire row. This statement concerns prefixes ordered by cost. We have not minimized the size of an arbitrary covering subset.

To prove this, the checker computes the best single in each row. Exactly 52 singles cost at most the displayed fraction. For a single in this prefix the original quadratic has $F(p)\le F(5689)=-6718776160464$, whereas every prime outside the 435 singles has $F(p)\ge-73202098752$. Thus a cheapest available single also minimizes $F$ throughout the supplying row. The lower bound by averaging $F$ proves that mixing labels cannot improve its cost. If the two rows overlap, the mass counted here is on $A_m\setminus A_N$.

In particular $A_{N-2}$ supplies 120 singles, $A_{N+2}$ supplies 64 and the intersection supplies 15. Of these, 12 have $2\le\Omega(N-p)\le4$, where $\Omega$ counts prime factors with multiplicity. The cheapest of the 12 is 3347. It has

$$
 N-p=21519=3^3\cdot797,\qquad
 21517,\ 21521\ \text{both prime},\qquad
 \alpha(p)=323787/134078465777 .
$$

## 2. Testing each center on its own

Return to variable $n$. For an even radius $r$ use the support

$$
 A_n\ \cup\
 \{p:2\le\Omega(q)\le4,\quad
       q-h,\ q+h\text{ both prime for some positive even }h\le r\}.
$$

This is the combined-support convention of [the earlier radius test](radii.md). The first prime and word length stay fixed across displacements. The extra lower bound on each prime factor from that note is automatic here since $n^{33/400}<3$ and $q$ is odd.

| Least radius admitting fairness | Number of centers |
|---:|---:|
| 0 | 5600 |
| 2 | 2175 |
| 4 | 407 |
| 6 | 10 |

The ten centers needing radius 6 are 26522, 27908, 28324, 29608, 29732, 30878, 31028, 31168, 31384 and 32192. Each fails already on the entire radius-4 support. A positive certificate at radius 6 and monotonicity then give its minimum.

Among 2,592 failures at radius zero, none is a multiple of 3 and eleven are multiples of 5. **Only 24,866 becomes feasible on dropping any one of the 66 pair-product tests.** Its 78 deletion laws were established [previously](facet.md). Every other failure here has a strict separator with a zero pair coefficient. Dropping that particular pair still leaves a contradiction. These are finite observations for this entire window.

The minimum radii at 24864, 24866 and 24868 are respectively 0, 2 and 2. Thus 24868 supplies many individual repairs to 24866 while failing its own original test. The two questions are logically distinct.

For a positive radius, after sampling a new $p$ one may use $q-h$ and $q+h$ with equal conditional probability. Each sample has prime summands and the **conditional mean** of their sum is $n$. Its actual sum is $n-h$ or $n+h$. Fairness of the first-prime bits survives this operation. This says nothing about converting those displaced pairs to genuine pairs at the center.

## 3. How to verify the whole enumeration

Run **python -B check_window12.py** with Python 3.10+, NumPy, assertions enabled and [check_window12.py](check_window12.py), [extra12.json](extra12.json), [check_additions.py](check_additions.py) and [check_facet.py](check_facet.py) together. The script sieves prime-factor counts directly. For each center it checks all radii up to and including the first success. It uses floating-point iterations to locate candidates and integer inequalities for the decisions. The 110 stored arrays provide candidates for the slow cases. An inconclusive search stops verification.

For failure it checks an integer linear combination of the nonconstant moments strictly positive on every allowed point. The special center uses the original exact inverse. For success, let $V$ be the 79 by $m$ sign matrix including the constant, $G=VV^\top$, $H=2^{32}$. With integer weights $W$ and an integer approximate inverse $T$ scaled by $H$, compute

$$
 r=VW-mH e_0,\quad R=GT-HI,\quad
 \rho=\|R\|_1,\quad K=\|T\|_1
$$

using maximum column sums for matrices. The checks are

$$
 \rho<H,\qquad \min_i W_i\,(H-\rho)>K\|r\|_1.
$$

Indeed $GT=HI+R$ is invertible and $\|G^{-1}\|_1\le K/(H-\rho)$ by the geometric series. Each coordinate of $V^\top G^{-1}r$ has absolute value at most $K\|r\|_1/(H-\rho)$ because each column of $V$ has entries of absolute value one. Consequently

$$
 \frac{W-V^\top G^{-1}r}{mH}
$$

is an exact positive rational probability vector with the desired moments. Integer product and sum bounds guard the fixed-width checks. The final inequality uses unbounded Python integers. There is no rounding tolerance in the conclusion. No assertion is made about all bit widths or an official problem at a different cutoff.

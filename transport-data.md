# Reproducing the three-factor transfers

[中文导读](zh-v19.md) · [Proofs for fixed masks and negative regions](transport.md) · [General research draft](permutations.md)

Use Python 3.10+ and NumPy, with assertions enabled. From the repository root run

    python -B check_bridges.py
    python -B check_holes.py
    python -B check_bridges.py 4194308 --draw 6 --seed 7

The last command verifies one instance and draws examples. No external solver is needed. Python integers handle the final probability equations. The sample frequencies are illustrative.

## 1. A single rule before and after the move

Use $x=(p-1)/2$ with $p$ odd prime below $2^{\lfloor\log_2 n\rfloor-1}$. Start with $n-p$ having exactly three prime factors, multiplicities included. Flip the indicated positions in $x$, numbering from the least significant bit at zero, and change $p$ to $p'=2x'+1$. Retain only moves with $p'$ and $n-p'$ both prime.

| $n$ | Positions | All such moves | Positive weights | Possible $p'-p$ on the law |
|---:|---|---:|---:|---|
| 2097156 | 0 | 552 | 552 | −2, 2 |
| 4194306 | 0 | 757 | 757 | −2, 2 |
| 2097152 | 5, 8, 17 | 438 | 392 | −262720, −261568, 261696, 262592 |
| 4194304 | 5, 6, 14 | 701 | 592 | −32960, −32576, 32704, 32832 |
| 4194308 | 0, 1, 2 | 634 | 490 | −10, −6, 2, 14 |
| 4194310 | 0, 1, 2 | 845 | 684 | −14, −2, 6, 10 |

In every row, one and the same probability vector makes any two bit positions fair both before and after the move. Each listed displacement receives equal **total** mass. Neither exceptional prime 3 in [the modular proof](transport.md) occurs among these overlaps. For the three-bit rows the discarded moves have the forbidden-for-fairness pattern $K=3$. They must get probability zero under **any** pairwise fair law on that overlap. All remaining words can be given positive probability together. Thus the fourth column is the exact maximum number of positive weights for that mask.

For example, one row at 4194308 uses
$$
 4194308=1319+3\cdot53\cdot26371=1321+4192987.
$$
Here $659$ becomes $660$ by flipping its last three bits. Of the 490 retained moves, 144, 96, 117 and 133 have displacements $-10,-6,2,14$, respectively. Each group has weight $1/4$. The $-6$ group is the only group with starting complement indivisible by 3.

[check_bridges.py](check_bridges.py) counts prime factors by adding one on every multiple of every prime power. It builds the matrix $V$ of Walsh rows through degree two, constant first. In the three-bit case the product of the three selected signs is fixed, so a selected pair row is a signed copy of a singleton row. Remove these three redundant rows to obtain $A$. For the one-bit cases use all rows.

A floating point proposal supplies a rounded positive integer vector $u$. With $G=AA^\top$, solve
$$
 G a=d(H e_0-Au),\qquad d=\det G,\qquad H=10^8\,\#\text{columns},
$$
by fraction-free elimination. Use $w=du+A^\top a$ and divide by the common gcd. Check positivity and rebuild **both full matrices** for the exact integer equations $Vw=(\sum w_i)e_0$. Thus the proposal cannot falsely certify a law. The function verify(n) returns the two prime lists and unnormalized integer weights in the same order. They can be used to sample with integer cumulative sums.

## 2. The separate layers can give opposite verdicts

The next table concerns the entire three-factor layer $T$ and the genuine layer $P$ separately. The indicated existing separators from [diagonal.json](diagonal.json) are positive on every member of $P$. Each row admits an order-$t$ law on $T$.

| $n$ | $t$ | Prime words | Three-factor words | Negative on the three-factor layer |
|---:|---:|---:|---:|---:|
| 24476 | 2 | 140 | 315 | 128 |
| 131072 | 3 | 749 | 1966 | 944 |
| 262144 | 3 | 1314 | 3723 | 1796 |
| 268904 | 3 | 1306 | 3727 | 1897 |

The counts in the last column depend on the displayed separator. The next result quantifies over every separator at 24476.

## 3. All two-word repairs at 24476

Allow the 140 genuine words and exactly two additional three-factor candidates. We check all $\binom{315}{2}=49455$ choices. Exactly **106** pairs admit a law. All 106 admit positive mass on every genuine word and both additions. No one addition suffices. For example, one successful pair of first primes is 29 and 467.

Only 61 of the 315 words occur in these successful pairs. The first prime 29 occurs in 51 of them. Every pair uses at least one of the seven first primes
$$
 29,\ 61,\ 2141,\ 4157,\ 4637,\ 4877,\ 6679 .
$$
Seven disjoint successful pairs show that the cover size seven is minimal. After removing those seven words, the additions with first primes 1117, 1801 and 7069 succeed together. The new minimum is therefore exactly three.

The [data](holes.json) index the three-factor candidates from zero in order of increasing first prime. The [checker](check_holes.py) combines 1472 new integer coefficient vectors with the [earlier 69](singletons.json). It verifies strict positivity on every genuine word for each vector. The coefficients are for the nonconstant degree-one then degree-two rows ordered lexicographically by increasing tuples of bit positions. For a pair to fail by one vector, **that same vector** must be strictly positive on both extra words. Every unsuccessful pair has such a witness. Each of the remaining 106 is verified by the [integer residual certificate](check_subsets.py) for a positive law. No failed search is counted as evidence.

Finally 24 mixed repairs use disjoint sets of additions, 129 three-factor words in all. Every strictly separating mean-zero quadratic must take negative values at **at least 24** distinct three-factor words, by [the mixed repair equivalence](transport.md). No claim of sharpness is made for 24.

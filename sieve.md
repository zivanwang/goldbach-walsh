# Exact bit independence for every large even target with a four-factor allowance

**Research note · v1.3 · 22 December 2026.** Human-directed work with OpenAI Codex. Unrefereed, with no claim of priority. [General transfer proof](transfer.md) · [Finite optima](repair.md) · [中文导读](zh-v13.md)

## 1. Statement

For even $n$ put $b=\lfloor\log_2 n\rfloor-2$, $N=2^b$, $M=2N$ and $z=n^{33/400}$. Let $B_n$ consist of the words $0\le x<N$ for which

* $p=2x+1$ is prime,
* $q=n-p$ has at most four prime factors counted with multiplicity, and
* every prime factor of $q$ is at least $z$.

We have $2M\le n<4M$ and $n/2<q<n$. The set contains every genuine prime pair in this first-summand range for large $n$.

**Theorem.** Fix $t\ge1$. For every sufficiently large even $n$, one can delete any fraction at most $10^{-4}9^{-t}$ of $B_n$ and assign strictly positive rational probabilities to all remaining words so that the largest probability is less than three times the smallest and every set of at most $t$ bits is jointly uniform.

The cutoff is ineffective. The theorem keeps one summand prime. It supplies no positive lower bound on the mass of pairs with **both** summands prime. The earlier [almost-all result](goldbach-pairs-v1.pdf) imposes both primality conditions and allows exceptional even targets. The present argument changes that tradeoff.

We also derive a necessary condition for failure on the genuine primes in Section 5. The proof uses a twisted prime distribution theorem with a maximum over residue classes. An estimate requiring the shift $n$ to be fixed independently of the scale would be insufficient.

## 2. Prime distribution with binary weights

Write $L=\log M$ and $D=n^{33/100}$. Let $U$ be uniform probability on the $b$-bit cube. For a set of indices $S$ write $\chi_S(x)$ for the product of the signs $(-1)^{\mathrm{bit}_i(x)}$ on $S$. For every fixed $r,B$ and $|S|\le r$ we claim

$$
 \sum_{\substack{d\le D\\d\ {\rm odd}}}
 \max_{(a,d)=1}\left|
 \sum_{\substack{3\le p<M,\ p\ {\rm prime}\\p\equiv a\bmod d}}
     (\log p)\chi_S((p-1)/2)
 -\mathbf1_{S=\varnothing}\frac M{\varphi(d)}
 \right|\ll_{r,B} M L^{-B}.
 \tag{1}
$$

For the constant this is classical Bombieri–Vinogradov. Below we also use the version with the maximum over real endpoints up to $M$ and moduli $\le D L^H$ for any fixed $H$. It follows, for example, from [Tao, Notes 3, Theorem 17](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/) and the prime number theorem. To get the endpoint maximum from fixed endpoints apply the estimate on a mesh of step $M L^{-J}$ with $J$ larger than the requested saving plus 3. Sum the bounds at the mesh points with a correspondingly stronger logarithmic saving. At positive mesh points the moduli still lie below the permitted level. Between mesh points use monotonicity of the prime sums and $\sum_{k\le u}1/\varphi(k)\ll\log(2u)$. The omission of prime powers and 2 costs at most $O(D L^H\sqrt M L^2)$, negligible here.

For nonempty $S$ expand on the cyclic group of size $N$, with $e(u)=\exp(2\pi i u)$,

$$
 \chi_S(x)=\sum_{h=0}^{N-1} c_h e(hx/N),\qquad
 c_h=\prod_{j=0}^{b-1}
 \frac{1+(-1)^{\mathbf1_{j\in S}}e(-2^jh/N)}2 .
$$

Then $c_0=0$ and $\sum_h|c_h|\ll_r L^r$. Indeed, each single-bit square wave has normalized Fourier coefficients bounded at nonzero frequencies on its period $P$ by $O(1/\min(h,P-h))$ by geometric summation, and multiplying the waves convolves their coefficients. The phase on primes is $e(\alpha(p-1))$ with $\alpha=h/M$.

**Minor arcs.** For any desired saving $L^{-B'}$ there is a fixed $H$ such that if $\alpha$ is farther than $L^H/M$ modulo one from all fractions of denominator at most $L^H$, the sum over moduli of the maximal absolute twisted prime sums is $\ll M L^{-B'}$.

Here we use [Shao and Teräväinen, Theorem 4.3 and Definition 4.1](https://arxiv.org/pdf/2006.05954#page=13), with degree 1, dimension bound 2 and $\varepsilon=1/600$. Indeed $D\le M^{1/3-1/600}$ eventually. Take $\eta=L^{-K}$ with $K$ large enough for $\eta^\kappa L^2\le L^{-B'}$ in that theorem. Use the circle orbit $m\alpha$ and the real and imaginary parts of a suitably constant-scaled mean-zero exponential, which have the required bounded complexity.

For completeness, the orbit on $1\le m\le10M$ is totally $\eta$-equidistributed there. A progression of length at least $10\eta M$ has step $u\le2/\eta$. For $1\le l\le\lceil\eta^{-4}\rceil$, one has $\|lu\alpha\|_{\mathbb R/\mathbb Z}> L^H/M$ for sufficiently large $H$ compared to $K$, since otherwise a forbidden rational has denominator at most $lu$. Geometric summation bounds each such frequency average by $O(1/(\eta L^H))$. A circle function of Lipschitz norm at most 1 has a Fejér approximation of degree $\lceil\eta^{-4}\rceil$ with uniform error $O(\eta^4\log(2/\eta))$ and coefficients bounded by 1. Summing the errors gives $o(\eta)$ when $H>7K+10$. This verifies the hypothesis. Remove the constant phase, 2 and higher prime powers as above.

**Major arcs with an odd factor in the denominator.** Suppose $\alpha$ lies within $L^H/M$ of a reduced $a_0/v$, $v\le L^H$, with $v$ not a power of two. Then $c_h\ll_{r,H} L^{O_{r,H}(1)}/M$. Indeed choose $m$ largest with $2^m\le M/(100 L^{2H})$. For $0\le j<m$, the rational $2^{j+1}a_0/v$ stays at least $1/(2v)$ away from half-integers of the form $k+1/2$ and at least $1/v$ away from integers. The perturbation to $2^jh/N$ is at most $1/(100v)$. In the first $m$ factors the unmodified cosine product thus has magnitude at most

$$
 \frac{1}{2^m|\sin(\pi h/N)|}\ll v/2^m.
$$

Each replacement of a cosine by a sine costs at most $O(v)$ and all remaining factors have modulus at most 1. There are only $O(L^{3H})$ major-arc indices in total. Their small coefficients absorb the trivial $O(M L^2)$ summed bound for the prime sums in this case.

**Dyadic major arcs.** If $v$ is a power of two, write $\alpha=a_0/v+j/M$ for an integer $|j|\le L^H$, absorbing any integer shift into $a_0/v$. This works since $v\mid M$ for large $M$. For each odd $d$, split odd primes into unit classes modulo $v$ and use the Chinese remainder theorem and partial summation with the maximal classical estimate at modulus $dv$. The total error for one frequency, summed over $d$ and maximized over the starting classes, is $O(v(1+|j|)M L^{-B''})$ for arbitrary fixed $B''$. Apart from a phase, the main term is

$$
 \frac{1}{\varphi(dv)}
 \sum_{\substack{u\bmod v\\(u,v)=1}} e(a_0u/v)
 \int_0^M e(jw/M)\,dw.
$$

For $v\ge4$ the unit sum vanishes by pairing residues a half-period apart. For $v=1,2$ the integral vanishes unless $j=0$, and the only such index in $0\le h<N$ is $h=0$, already absent. This proves (1) by choosing $B'>B+r+2$, then $H$, then $B''$ large enough. No growing complexity is put into the nilsequence test.

## 3. A weighted linear sieve

Take any fixed $r$ and real $g$ of degree at most $r$ with $U g^2=1$. On integers $q=n-p$ with $3\le p<M$ prime and $p\nmid n$, place the nonnegative weights

$$
 a_q=(\log p)g((p-1)/2)^2.
$$

Their distribution over squarefree divisors is

$$
 \sum_{d\mid q}a_q=M\beta(d)+R_d,\qquad
 \sum_{d\le D,\ d\ {\rm squarefree}} |R_d|\ll_{r,B} M L^{-B}.
 \tag{2}
$$

In the first sum $q$ varies over multiples of the fixed $d$. The multiplicative density on squarefree numbers is given by $\beta(\ell)=1/(\ell-1)$ for primes $\ell\nmid n$, and zero for $\ell\mid n$, including 2. Indeed, multiples of a prime dividing $n$ are absent. Otherwise use (1) on $p\equiv n\bmod d$. The Walsh coefficients of $g^2$ have sum of absolute values at most the squared coefficient sum of $g$, which is $O_r(L^r)$ by Cauchy–Schwarz and orthogonality. The constant coefficient is 1. Removing primes dividing $n$ costs only $O_r(D L^{r+2})$ over all moduli.

Put $V(u)=\prod_{\ell<u}(1-\beta(\ell))$, with products over primes. We have $V(z)\gg 1/L$ and, uniformly for $n^{0.01}\le w\le z$,

$$
 \frac{V(w)}{V(z)}\le (1+o(1))\frac{\log z}{\log w}.
 \tag{3}
$$

These follow from Mertens' product theorem, since $1/(\ell-1)=1/\ell+O(1/\ell^2)$ and omitting factors dividing $n$ only decreases the ratio.

We use [the linear sieve, Theorem 2 and formulas (8)–(11) in Tao's Supplement 5](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/). We spell out how to accommodate primes dividing $n$ in that formulation. For each such prime below the current sieve cutoff, split each item independently into a flagged fraction $1/\ell$ and its complement. Treat the flag as the sieving event for that prime. These fractions may be realized exactly by weights on labels. This gives densities $1/\ell+O(1/\ell^2)$ at all primes with an absolute constant, bounded above by $1/2$. For $d=he$, with $h$ made of flagged primes and $e$ coprime to $n$, the error becomes $R_e/h$. Divide the sieve bounds by the common surviving fraction $\prod_{\ell\mid n,\ \ell<{\rm cutoff}}(1-1/\ell)$. This cancels the artificial factors in the main term. The extra error factors $\sum_{h\mid\operatorname{rad}(n)}1/h$ and the reciprocal surviving fraction are at most $O(L)$ each and are absorbed by (2). The same argument applies with a fixed extra divisibility condition below. The constants in the linear sieve are used at fixed sieve parameters, with the error tolerance sent to zero after the limit in $n$.

Set $K=e^\gamma/2$ where $\gamma$ is Euler's constant. Write $S$ for the sum of $a_q$ over $q$ free of prime factors below $z$. At level $D=z^4$ the lower and upper sieve bounds give

$$
 (K\log 3-o(1))M V(z)\le S\le (F(4)+o(1))M V(z).
$$

Here $f(4)=K\log3$, $F(2)=2K$, and

$$
 F(4)/K=1+\int_2^3 \frac{\log(u-1)}{u}\,du
 \le 2-2\log(3/2)<6/5 .
$$

The inequality uses $\log(u-1)\le u-2$. All bounds are uniform over normalized $g$ of the given degree.

### Penalizing extra prime factors

Put $y=n^{3/10}$. On the sifted integers use the weight

$$
 W(q)=1-\frac35\sum_{\substack{z\le\ell<y\\\ell\mid q}}
                 \left(1-\frac{\log\ell}{\log y}\right).
$$

On squarefree $q$ with at least five prime factors the sum is at least $5-\log q/\log y>5/3$. Thus $W(q)\le0$ there, and $W(q)\le1$ everywhere. The positive contribution from all nonsquarefree sifted integers is at most $O_r(L^{r+1} n/z)$, using $\sup g^2\ll_r L^r$ and $\sum_{m\ge z}n/m^2\ll n/z$. This is negligible compared with $MV(z)$.

For $\ell\in[z,y)$ prime and coprime to $n$, let $S_\ell$ denote the portion of $S$ with $\ell\mid q$. Relax the sieve cutoff to

$$
 w_\ell=\sqrt{D/\ell},\qquad n^{0.015}\le w_\ell\le z.
$$

Apply the upper linear sieve at level $D/\ell=w_\ell^2$, now always at parameter 2, to the subsequence of multiples of $\ell$. Its main input mass is $M\beta(\ell)$, with errors $R_{\ell e}$ for squarefree $e$ composed of primes below $w_\ell$. Hence

$$
 S_\ell\le(2K+o(1))M\beta(\ell)V(w_\ell)+\text{remainder}.
$$

The absolute remainders summed over $\ell$ are $o(MV(z))$. In (2) a modulus $\ell e$ has at most one prime at least $z$ when $e$ is built from smaller primes. Even if extra moduli are included up to the level, the multiplicity is at most four since $D=z^4$. The flag factors above lose only logarithms.

Let $u=\log\ell/\log D$ and $\rho=\log y/\log D=10/11$. By (3), $2V(w_\ell)/V(z)\le(1+o(1))/(1-u)$. In the upper bounds we can majorize $\beta(\ell)$ by $1/(\ell-1)$ over all primes. Partial summation of Mertens' prime reciprocal estimate gives

$$
 \frac{\sum_{z\le\ell<y}(1-\log\ell/\log y)S_\ell}{K M V(z)}
 \le I+o(1),\qquad
 I=\int_{1/4}^{10/11}\frac{1-u/\rho}{u(1-u)}\,du
 =\log(40/11)+\frac1{10}\log(4/33).
$$

For primes dividing $n$ the corresponding $S_\ell$ is zero. We conclude

$$
 \left(\log3-\frac35 I-o(1)\right) K M V(z)
 \le\sum_{x\in B_n}(\log p)g(x)^2
 \le (6/5+o(1)) K M V(z).
 \tag{4}
$$

Primes dividing $n$ can be added back at negligible cost. The lower coefficient before the error is approximately $0.45063457>9/20$. The [rational margin check](check_margins.py) verifies all strict numerical inequalities used here without floating-point logarithms.

## 4. Passing to word counts

Give each point of $B_n$ mass $\log M/(K M V(z))$ and other words zero, obtaining a finite measure $\mu_n$. In (4), primes below $M/L^{r+5}$ cost at most $O_r(M/L^4)$ even with weight $\log M$ in place of $\log p$. On the remaining primes these logarithms agree to relative error $o_r(1)$. Therefore at each fixed degree,

$$
 (9/20-o(1))U g^2\le\mu_n g^2\le(6/5+o(1))U g^2.
$$

By homogeneity this holds for every $g$ of that degree. It also gives $|B_n|\gg n/\log^2 n$ by taking $g=1$. The [transfer proposition and its bounded-weight corollary](transfer.md) now prove the theorem, including arbitrary deletions. Importantly, (4) holds at **every fixed degree with the same limiting bounds**. Only checking moments up to $2t$ would not justify this step.

## 5. What a genuine failure would force

Suppose for a sufficiently large even $n$ the true prime-pair support admits no order-$t$ law. If nonempty, separation gives a real Walsh polynomial $f$ of degree at most $t$ with $U f=0$, $U f^2=1$ and $f>0$ on every true pair. If the support is empty take any normalized mean-zero such polynomial.

For **each** such witness, more than the fraction

$$
 \frac{1}{64\cdot9^t}
$$

of all $B_n$ must have $f(x)<-3^{-t}/6$. Every one of these words has $q$ composite with two to four prime factors, all at least $n^{33/400}$. Thus the witness must separate the genuine primes from a quantitatively large part of the almost-prime support, even if its margin on genuine primes is tiny.

Indeed put $\tau=3^{-t}/6$. Under $U$ the average of $(-f-\tau)_+$ is at least $3^{-t}/3$, since $U|f|\ge3^{-t}$ and $U f=0$. Use the transfer proposition with this Lipschitz function and the **strict** lower coefficient in (4). Cauchy–Schwarz bounds its integral under $\mu_n$ above by $\sqrt{\mu_n(f<-\tau)\mu_n f^2}$. Since $\mu_n(1)$ and $\mu_n f^2$ are each bounded above by $6/5+o(1)$, the limiting lower bound on the proportion is strictly larger than $( (9/20)/(3\cdot6/5))^2 9^{-t}=1/(64\cdot9^t)$. This proves the assertion for all sufficiently large $n$.

The result concerns one row. It gives neither a propagation theorem for nearby targets nor a method forcing a prime among these composites. The latter would require additional arithmetic information beyond the sieve comparison used here.

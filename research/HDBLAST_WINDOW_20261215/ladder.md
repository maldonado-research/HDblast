# When does the enhancement end?

[Study guide](README.md) · [Uniform estimates](window.md) · [Three-dimensional certificate](ladder.py) · [One-dimensional Fock check](fock.py)

**The smallest three-dimensional box distinguishes two end times.** In the flat resonant model with the narrow boson filter, the yield per mean initial donor first drops below the quadratic extrapolation at about $0.82917$. It still exceeds the exact isolated-donor probability until about $0.88535$. The second comparison matters because the isolated source also departs from its short-time approximation.

These statements concern $m=4$, $V=64$, $f=1/4$, and the filters of [the main calculation](window.md). Write $L(t)$ for the expected total pair count and $Y_{4,B}=L/16$. The intervals below use rational endpoints.

| Comparison curve | Crossing time lies in | Uniqueness interval |
|---|---|---|
| $t^2$ | $(0.8291704005,\,0.8291704007)$ | All $t>0$ |
| $\sin^2 t$ | $(0.8853452628,\,0.8853452630)$ | $0<t\le1$ |

In each interval of uniqueness the B yield is above the comparison before the crossing and below it afterwards. No claim is made about later crossings of the oscillatory isolated curve, larger boxes or a continuum limit.

## 1. Why one small box is solvable

At $m=4$ the narrow filter has only one nonzero grid point, the origin. Its three-dimensional weight is 64. The other two filters are unity on every initially occupied momentum, so each allowed initial matrix element has magnitude $\sqrt{64/V}=1$. In B the common boson has zero momentum. The donor at each $q$ exchanges with the daughter fermion at that same $q$. Their occupation sum at each $q$ is conserved, so a donor mode that starts empty stays empty.

Condition on $n$ initially occupied donors. All subsets of $j$ converted donors have the same amplitude in the basis formed by applying their conversion operators to the donor state. The distinct fermion bilinears commute, and the boson supplies the common square-root factor. On normalized uniform superpositions the Hamiltonian $H_n$ has zero diagonal and adjacent entries
$$
 \lambda_j=\sqrt{(n-j)(j+1)}\sqrt{j+1}=(j+1)\sqrt{n-j},
 \qquad 0\le j<n.
$$
The first factor counts the forward and reverse edges between subsets. The initial state is $e_0$ and the number operator is $J=\mathrm{diag}(0,\ldots,n)$. Average $L_n(t)=\langle J\rangle_t$ with weights $\binom{64}n3^{64-n}/4^{64}$. The first three raw moments of $n$ are $16,268,4678$.

Swapping the filters gives F. There is just one shared fermion at zero momentum, and each donor has its own boson at $q$. The sole accessible combination of one-pair states couples to the initial state with strength $\sqrt n$. Thus $Y_{4,F}=\mathbb E\sin^2(\sqrt n\,t)/16<t^2$ at every positive time. An isolated initially occupied donor in either model converts with probability $\sin^2t$.

## 2. A positive starting interval

Set $Z=L-16t^2$. For $n\ge1$ the first excited amplitude has modulus $|\langle e_0,H_n\sin(tH_n)e_0\rangle|/\sqrt n$. The inequality $x\sin x\ge x^2-x^4/6$ and $\langle H_n^4\rangle_0=n(5n-4)$ yield
$$
 \Pr_n(J=1)\ge nt^2-n(5n-4)t^4/3.
$$
Here and below, if an amplitude differs from a leading term $a\ge0$ by at most $b$, the probability is at least $a^2-2ab$. The same conclusion holds for a signed real amplitude bounded below by $a-b$.

The second excited amplitude has leading magnitude $\sqrt{n(n-1)}t^2$. The cosine remainder in vector norm is at most $t^4\|H_n^4e_0\|/24$. The only possible nonzero entries of $H_n^4e_0$ are at levels $0,2,4$, with magnitudes bounded by $5n^2,28n^2,24n^2$, respectively, by the displayed links. Thus the norm is at most $38n^2$. Keeping only the first two occupied levels gives
$$
 Z(t)\ge t^4\left[\frac{268-2\cdot16}{3}
                -\frac{38}{6}\,4678\,t^2\right]>0
 \qquad(0<t\le3/64).
$$

## 3. From a finite grid to the full time interval

The double commutator for $L_n''$ is diagonal, since the two-step terms cancel. With absent links zero the entry at $j$ is $2(\lambda_j^2-\lambda_{j-1}^2)=2[n+j(2n-1-3j)]$. Consequently
$$
 |Z''|\le 2\,\mathbb E[n(n+1)]=568 .
$$
Indeed the maximum absolute value of $j(2n-1-3j)$ on $[0,n]$ is at most $n(n+1)$.

Use steps $1/512$ through $1/8$, then $1/64$ through 1. For a segment of length $h$ the distance from the chord is at most $568h^2/8$. From $3/64$ to $3/4$ the smaller endpoint value exceeds this allowance, including arithmetic error, by more than $0.00010$ on every segment. From $3/4$ to 1 the derivative differs from the chord slope by at most $568h$. The resulting upper bound on $Z'$ is below $-26$. Also
$$
 (L-16\sin^2t)'=Z'+16(2t-\sin 2t)<0
 \qquad(3/4\le t\le1),
$$
since $\sin x\ge x-x^3/6\ge2/3$ for $3/2\le x\le2$. Earlier, $\sin^2t\le t^2$ suffices. The code checks opposite signs at each pair of rational endpoints in the table. For $t>1$, $L\le\mathbb E n=16$ completes the quadratic comparison.

### Arithmetic error control

Run **python3 -I -B ladder.py** with the Python standard library. The proof uses integer and rational comparisons. The printed decimal diagnostics are for readability.

Writing the state at level $j$ as $(-i)^j x_j$ gives the real evolution $x'_j=\lambda_{j-1}x_{j-1}-\lambda_j x_{j+1}$. Use units $1/S$, $S=2^{96}$. The script rounds the links down by integer square roots and preserves antisymmetry. The generator norm is at most 406 by row and column sums. The generator perturbation has operator norm at most $2/S$. Orthogonality and Duhamel's formula therefore bound the one-step state error due to link rounding by $4/S$ for input norm at most two and $h\le1$.

For each step let $R$ bound $406h$ and $p$ denote Taylor degree. Use $(R,p)=(1,22)$ on short steps and $(7,48)$ otherwise. The integral remainder is at most $2R^{p+1}/(p+1)!$ by orthogonality. Each Taylor vector is computed from its predecessor, flooring each coordinate once, with error below $9/S$ in Euclidean norm. Propagating any such error through later Taylor terms multiplies its contribution to the sum by at most $\sum R^j/j!\le3^R$. Thus the local error is at most
$$
 \epsilon=\frac4S+\frac{2R^{p+1}}{(p+1)!}+\frac{9p\,3^R}{S}.
$$
Exact evolution preserves distances, so the global state error over at most 121 steps is bounded by $121\max\epsilon<1$. This justifies the input norm bound inductively. Each number expectation has error at most $3\cdot64\cdot121\max\epsilon<10^{-15}$, and the weighted average inherits this bound. Extra endpoint evaluations branch from an earlier grid point. The isolated comparison uses $16\sin^2t=8(1-\cos 2t)$ with a degree-29 Taylor remainder below another $10^{-15}$.

## 4. A separate one-dimensional check with more than one narrow mode

Run **python3 -I -B fock.py**. Here use the one-dimensional factors alone, $V=m$, occupied donor band $[-1/2,1/2)$ and $Y_m=L/(mf)$. These checks use different fillings and a different dimension from the certificate above. At $m=8$ the narrow filter has three active modes. The calculation keeps all participating momenta with exact addition and no wrapping.

At $f=1/2$ the coefficients below are for $Y_m=t^2+c_4t^4+c_6t^6+\cdots$. The final column bounds the wave expansion truncation contribution to the normalized yield, excluding floating-point roundoff.

| $m$ | Case | $c_4$ | $c_6$ | $Y_m(0.05)$ | Truncation below |
|---:|---|---:|---:|---:|---:|
| 4 | B | 0.166667 | −0.555556 | 0.0025010326976 | $4.8\times10^{-9}$ |
| 4 | F | −0.833333 | 0.311111 | 0.0024947965255 | $4.7\times10^{-11}$ |
| 8 | B | 0.015625 | −0.379785 | 0.0025000907387 | $2.4\times10^{-8}$ |
| 8 | F | −0.682292 | 0.225076 | 0.0024957391024 | $2.7\times10^{-9}$ |

The script applies the Hamiltonian directly to occupation states with fermion parity signs, bosonic square roots and both directions of conversion. It checks the quadratic and quartic coefficients on every initial occupation pattern and then averages at $f=1/2,3/4$. A closed sixth-order path touches at most three donor labels, so the sixth-order average is a polynomial of degree at most three in $f$. The script recovers it again using only patterns of size at most three.

For a wave polynomial through degree $d-1$ the vector error is at most $e=|t|^d\|H^d\psi_0\|/d!$. If the calculated count is $y$ and the sector has $n$ donors, its expectation error is at most $2\sqrt{ny}\,e+ne^2$ by Cauchy–Schwarz. Here $d=6$ for the mixtures. Separately, for two donors at the ends of the prepared $m=8$ band, the mean number of donors **outside** that band at $t=0.5$ is approximately $0.000270$ in B and $0.000291$ in F. Those modes start empty and can be populated only by inverse reactions. This check uses $d=16$ and $24$. It illustrates why the one-mode reduction does not extend automatically to finer grids.

# Odd counts with four populated levels

[Study](README.md) · [Coherence diagnostic](high.md) · [Radial calculation](odd_source.py) · [Timing calculation](odd.py) · [Input overlaps](odd_gram.csv) · [Earlier vacuum test](../HDBLAST_FOURTH_LEVEL_20261229/odd.md)

The [preceding experiment](../HDBLAST_FOURTH_LEVEL_20261229/README.md) supplied the fourth multiplet in its free vacuum at the end of release. If the pump instead couples to it from the outset, the fourth multiplet can carry pairs and be entangled with the other levels. Its annihilation terms now matter.

## What the reading measures

Use a real scalar on the unit three-sphere with frequencies $n=1,2,3,4$, each of multiplicity $D_n=n^2$. The preparation is radial separately in each multiplet because the pump couples to each sum of squared coordinates. The joint state can be a superposition of radial products with a spectator pump. In particular $N_2,N_4$ start even. After a free delay $d$, apply a weak local quartic with vertex $V=\int{:}\phi^4{:}\,d\Omega/(2\pi^2)$ and profile $\theta g(x)/T$, $x=(t-d)/T$, $g(x)=(8/3)\sin^4(\pi x)$ on $[0,1]$. The nominal area is $\theta$. Inversion preserves the parity of $N_2+N_4$.

For $P$ projecting onto both counts odd, first-order perturbation theory gives

$$
 C_T(d)=\lim_{\theta\to0}\frac{\Pr(P)}{\theta^2}
 =\left\|P\int_0^1g(x)V_I(d+Tx)\,dx\ \psi\right\|^2 .
$$

Here $V_I$ is the freely evolved vertex. The zero-order output in $P$ vanishes. In the [spring experiment](../HDBLAST_FOURTH_LEVEL_20261229/filter.md), the order-$\theta$ correction to the free spring motion first changes the vertex coefficient at order $\theta^2$ and leaves this limit unchanged. This is a coefficient, with no finite-area error estimate. Neither an initial measurement of the energy nor a projection onto a particular pump state enters it.

## Angular factors

A quartic term can reach $P$ only with odd multiplicities of frequencies two and four. The candidate 1124 vanishes because the first harmonic is constant and frequencies two and four are orthogonal. Digits denote frequencies in a vertex, with either creation or annihilation at each position.

| Channel | Tensor ranks $(l_1,l_2,l_3,l_4)$ | Singlet multiplicity | Weight $B$ | Integrated response from free vacuum |
|---|---|---:|---:|---:|
| 1234 | (1,1,1,1) | 1 | 13824 | $36\lvert F_{10}\rvert^2$ |
| 2224 | (0,3,0,1) | 1 | 512 | $6\lvert F_{10}\rvert^2$ |
| 2334 | (0,1,2,1) | 2 | 20736 | $36\lvert F_{12}\rvert^2$ |
| 2444 | (0,1,0,3) | 2 | 4096 | $12\lvert F_{14}\rvert^2$ |

Take $F_w=\int_0^1 g(x)e^{iwTx}\,dx$. For four frequency labels $a,b,c,e$, the squared norm of the averaged harmonic tensor follows from the addition kernels $n\chi_n$ at two angular points, where $\chi_n(\gamma)=\sin(n\gamma)/\sin\gamma$. The angular mean of the product of four characters counts the intersection of the step-two lists from $|a-b|+1$ to $a+b-1$ and $|c-e|+1$ to $c+e-1$. Calling this number $m$, the squared norm including permutations is

$$
 B=\left(\frac{4!}{\prod_n l_n!}\right)^2 abce\,m.
$$

Tracing a repeated index in any listed channel leaves the harmonic overlap of two different frequencies. Hence the tensor is separately traceless and the Wick subtractions vanish here. Each channel maps a radial input to the specified harmonic ranks under separate rotations of the multiplets. Different rank tuples are orthogonal even though the full quartic need not respect these separate rotations.

## Four radial maps

Use the reference oscillator frequency $f_n$ of the launch basis. The coordinate at time $t$ is $u_n a+\bar u_n a^\dagger$ with

$$
 u_n(t)=\frac{\cos(nt)-i(f_n/n)\sin(nt)}{\sqrt{2f_n}} .
$$

For one multiplet of dimension $D$, let $S^\dagger=\sum_i(a_i^\dagger)^2$. The norm squared of $k$ radial pairs acting on a rank-$l$ traceless monomial in creators with unit-norm tensor is $4^k k!(D/2+l)_k\,l!$, with $(b)_k$ the rising factorial. This follows by commuting the pair annihilator through the creators. Applying $r$ annihilators to $k+r$ initial radial pairs leaves $k$ pairs and $r$ creators with coefficient $2^r(k+r)!/k!$. All derivative traces drop out. Normalizing the initial and final states and counting the choices of annihilators gives the factor

$$
 A_{lr}(k)=\binom lr \sqrt{l!\,\frac{(k+r)!}{k!}\,
                 \frac{(D/2+l)_k}{(D/2)_{k+r}}} .
$$

For each tuple $0\le r_n\le l_n$, shift the array of radial amplitudes from indices $k_n+r_n$ to $k_n$, multiply by $\prod_n A_{l_n r_n}(k_n)$ and call the result $v_r$. Sum inner products over the pump and all radial indices. The table stores the upper triangle of $G_{rs}=\langle v_r,v_s\rangle$, totaling 286 entries per preparation. The channel contributes

$$
 B\sum_{r,s}G_{rs}\,\bar b_r b_s,\qquad
 b_r=\int_0^1 g(x)\prod_{n=1}^4
 u_n(d+Tx)^{r_n}\bar u_n(d+Tx)^{l_n-r_n}\,dx .
$$

With $f_4=4$ and fourth level in vacuum, only $r_4=0$ contributes. Its factor is $\sqrt{l_4!}\,e^{4il_4t}/8^{l_4/2}$. Thus the previous weights are recovered by multiplying each $B$ by $l_4!/8^{l_4}$. This factor cannot be carried over to a populated fourth level.

## Independent checks

* **python3 -IB odd_source.py** tests the rank maps with a complex entangled array. For every preparation the same check compares equal-time contractions at $t=0,0.219$ with radial position moments. Put $R_n=\sum_i q_{ni}^2$. Averaging unit directions in $D_n$ dimensions pairs each of the $l_n$ indices with the conjugate tensor, giving $\prod_n l_n!/\prod_{j=0}^{l_n-1}(D_n+2j)$ times the expectation of $\prod_n R_n^{l_n}$. The independent calculation powers radial tridiagonal matrices with additional rows for paths crossing the top of the input grid.
* **python3 -IB odd.py** verifies channel weights, the free-vacuum formula and all twelve earlier responses at $T=0.20$ with the fourth level empty. The main calculation expands each coordinate in $e^{\pm int}$, applies $F_w$ at every signed frequency, and keeps their differences. For each new input and both durations, it checks the resulting series against direct 24-point Gauss–Legendre integration of the coordinate products at delays 0, 0.079 and 0.16.
* **curves(path)** returns signed coefficients $z_k$ giving $C_T(d)=\sum_{k=-28}^{28} z_k e^{ikd}$. Only even $k$ occur and $z_{-k}=\bar z_k$. The upper delay 0.16 tests the mathematical response over the enlarged clock window. Availability of that time in a particular shell continuation is a separate question.

These checks use the same Hamiltonian on four complete levels, with no new occupation restriction beyond the preparation. They do not control truncation during launch, additional angular levels, errors of the weak approximation at nonzero area, or the validity of the spring law.
